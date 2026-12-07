"""
Collimator Sector Width & Change-Frequency Optimization Study
=============================================================
Systematically compares 5 collimator update granularities across a 358 deg
TrueBeam full VMAT arc (181 -> 179 deg CW):
  - 10 deg sectors (36 nominal sub-arcs)
  - 20 deg sectors (18 nominal sub-arcs)
  - 30 deg sectors (12 nominal sub-arcs)
  - 45 deg sectors ( 8 nominal sub-arcs)
  - 60 deg sectors ( 6 nominal sub-arcs)
  + Fixed 30 deg baseline (1 arc, 358 deg)

All configurations share the EXACT same 36 gantry control points (10 deg grid)
so the sole variable is collimator update granularity. Reports:
  - Dosimetric quality (CI, HI, Normal Tissue Dmean, Rectum/Bladder/Cord/Parotid)
  - True collimator change frequency (number of transitions with |dTheta_c| >= 10 deg
    and merged-plateau field count)
  - TrueBeam 6 MV AFS delivery time (both unmerged nominal sub-arcs and merged plateaus)
  - Publication Pareto figure: fig5_sector_width_pareto.png
"""

import os
import time
from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from phantoms import build_all_cases, PatientCase
from mlc_physics import precompute_body_depths
from collimator_opt import (
    CANDIDATE_COLL_ANGLES,
    evaluate_bev_collimator_cost,
    map_to_truebeam_collimator_sequence,
    _slew_mod180,
)
from vmat_planner import optimize_vmat_plan, PlanResult
from delivery_model import (
    MAX_GANTRY_SPEED_DPS,
    MAX_COLL_SPEED_DPS,
    MAX_DOSE_RATE_MUPM,
    AFS_OVERHEAD_SEC,
    _tb_signed_angle,
)

BASE_DIR = Path(__file__).resolve().parent
SECTOR_WIDTHS = [10, 20, 30, 45, 60]
TEST_CASES = ["Prostate_Simple", "Prostate_SV", "HN_Oropharynx_Bilat", "HN_Nasopharynx"]


def make_fixed_36_gantries() -> List[float]:
    """36 equally spaced gantry control points across 181->179 deg CW (every ~9.94 deg)."""
    u = np.linspace(181.0 + 358.0 / 72.0, 181.0 + 358.0 - 358.0 / 72.0, 36)
    return [float(a % 360.0) for a in u]


def partition_36_cps_into_sectors(width_deg: int) -> List[Tuple[int, float, List[int]]]:
    """
    Partition the 36 control points (indices 0..35) into contiguous sectors of nominal
    width_deg (10, 20, 30, 45, 60 deg).
    Returns list of (sector_idx, span_deg, cp_indices).
    """
    n_sec = int(round(360.0 / width_deg))  # 36, 18, 12, 8, 6
    edges = np.linspace(0, 36, n_sec + 1)
    sectors = []
    for s in range(n_sec):
        i0 = int(round(edges[s]))
        i1 = int(round(edges[s + 1]))
        cp_ids = list(range(i0, i1))
        span = (358.0 * len(cp_ids)) / 36.0
        sectors.append((s, span, cp_ids))
    return sectors


def optimize_collimators_for_width(
    cp_cost_mat: np.ndarray, width_deg: int, slew_penalty: float = 0.04
) -> Tuple[List[float], List[float], List[float], int, float]:
    """
    Given precomputed per-CP BEV cost matrix (36, 36_angles), solve Viterbi DP
    for the given sector width_deg.
    Returns:
      cp_colls_36: collimator angle assigned to each of the 36 CPs
      sec_colls:   TrueBeam deliverable collimator angle per nominal sector
      sec_spans:   angular span (deg) per nominal sector
      n_eff_changes: count of transitions where |dTheta_c| >= 10 deg
      mean_bev_cost: mean BEV cost across all 36 CPs
    """
    sectors = partition_36_cps_into_sectors(width_deg)
    n_sec = len(sectors)
    n_ang = len(CANDIDATE_COLL_ANGLES)

    sec_cost = np.zeros((n_sec, n_ang), dtype=np.float64)
    for s_idx, _, cp_ids in sectors:
        sec_cost[s_idx] = np.mean(cp_cost_mat[cp_ids, :], axis=0)

    # Scale slew penalty proportionally to sector span so smoothness is comparable
    eff_slew = slew_penalty * (20.0 / width_deg) ** 0.25
    slew_mat = np.zeros((n_ang, n_ang), dtype=np.float64)
    for i in range(n_ang):
        for j in range(n_ang):
            slew_mat[i, j] = eff_slew * (_slew_mod180(CANDIDATE_COLL_ANGLES[i], CANDIDATE_COLL_ANGLES[j]) / 90.0)

    dp = np.zeros((n_sec, n_ang), dtype=np.float64)
    parent = np.zeros((n_sec, n_ang), dtype=np.int32)
    dp[0] = sec_cost[0]
    for s in range(1, n_sec):
        prev = dp[s - 1][:, None] + slew_mat
        bp = np.argmin(prev, axis=0)
        parent[s] = bp
        dp[s] = sec_cost[s] + prev[bp, np.arange(n_ang)]

    opt_idx = np.zeros(n_sec, dtype=np.int32)
    opt_idx[-1] = int(np.argmin(dp[-1]))
    for s in range(n_sec - 2, -1, -1):
        opt_idx[s] = parent[s + 1, opt_idx[s + 1]]

    ang_mod180 = [float(CANDIDATE_COLL_ANGLES[i]) for i in opt_idx]
    tb_colls = map_to_truebeam_collimator_sequence(ang_mod180)

    cp_colls_36 = [0.0] * 36
    sec_spans = []
    mean_costs = []
    for s_idx, span, cp_ids in sectors:
        sec_spans.append(span)
        for cid in cp_ids:
            cp_colls_36[cid] = tb_colls[s_idx]
            mean_costs.append(float(cp_cost_mat[cid, opt_idx[s_idx]]))

    # Count effective collimator changes (|delta| >= 10 deg)
    n_eff_changes = 0
    for i in range(1, n_sec):
        d_ang = abs(_tb_signed_angle(tb_colls[i]) - _tb_signed_angle(tb_colls[i - 1]))
        if d_ang >= 10.0:
            n_eff_changes += 1

    return cp_colls_36, tb_colls, sec_spans, n_eff_changes, float(np.mean(mean_costs))


def run_plan_with_custom_36_colls(
    case: PatientCase,
    gantries_36: List[float],
    cp_colls_36: List[float],
    sec_colls: List[float],
    sec_spans: List[float],
    body_depths: Dict[float, np.ndarray],
    label: str,
) -> Tuple[PlanResult, float, float, float]:
    """
    Run our exact sparse per-leaf-row sliding-window VMAT optimizer on the 36 CPs
    with custom per-CP collimator angles. Returns (PlanResult, afs_unmerged_s, afs_merged_s, total_slew_deg).
    """
    # Monkey-patch schedule cleanly by passing through a local helper using vmat_planner's exact math
    from collections import defaultdict
    from scipy.ndimage import distance_transform_edt
    from scipy.optimize import minimize
    from mlc_physics import build_control_point_sparse_columns, LeafSegmentMeta
    from vmat_planner import _assemble_csc, _output_factor_6mv

    x, y, z = case.coords_mm
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    body_flat = np.flatnonzero(case.body)
    body_pts = np.column_stack([X.ravel()[body_flat], Y.ravel()[body_flat], Z.ravel()[body_flat]])
    n_body = len(body_flat)
    ptv_xyz = np.column_stack([X[case.ptv], Y[case.ptv], Z[case.ptv]])

    dist_mm = distance_transform_edt(~case.ptv) * case.voxel_mm
    dist_body = dist_mm.ravel()[body_flat]
    ptv_b = case.ptv.ravel()[body_flat]
    oar_b = {name: mask.ravel()[body_flat] for name, mask in case.oars.items()}
    any_oar_b = np.zeros(n_body, dtype=bool)
    for m in oar_b.values():
        any_oar_b |= m

    ring_inner_b = (~ptv_b) & (~any_oar_b) & (dist_body >= 3.0) & (dist_body <= 18.0)
    ring_outer_b = (~ptv_b) & (~any_oar_b) & (dist_body > 18.0)
    rng = np.random.default_rng(42)
    outer_idx = np.flatnonzero(ring_outer_b)
    outer_keep = np.zeros(n_body, dtype=bool)
    if len(outer_idx) > 0:
        outer_keep[rng.choice(outer_idx, size=max(1, len(outer_idx) // 5), replace=False)] = True

    opt_idx = np.flatnonzero(ptv_b | any_oar_b | ring_inner_b | outer_keep)
    n_opt = len(opt_idx)
    ptv_loc = ptv_b[opt_idx]
    oar_loc = {name: m[opt_idx] for name, m in oar_b.items()}
    ring_in_loc = ring_inner_b[opt_idx]
    ring_out_loc = outer_keep[opt_idx]
    ring_cap = (0.85 * np.exp(-(dist_body[opt_idx] - 3.0) / 14.0)).astype(np.float64)

    all_col_rows, all_col_vals, all_metas = [], [], []
    cp_areas = {}
    for cp_i in range(36):
        g_deg = gantries_36[cp_i]
        c_deg = cp_colls_36[cp_i]
        c_rows, c_vals, metas, j_area, _ = build_control_point_sparse_columns(
            body_pts=body_pts, depth_body=body_depths[g_deg], ptv_xyz=ptv_xyz,
            gantry_deg=g_deg, coll_deg=c_deg, sector_idx=cp_i, seg_width_mm=12.0,
        )
        all_col_rows.extend(c_rows)
        all_col_vals.extend(c_vals)
        all_metas.extend(metas)
        cp_areas[cp_i] = j_area

    D_full = _assemble_csc(all_col_rows, all_col_vals, n_body)
    D_opt_csr = D_full[opt_idx, :].tocsr()
    D_opt_T = D_opt_csr.T.tocsr()
    n_seg = D_full.shape[1]

    n_ptv = max(int(np.sum(ptv_loc)), 1)
    n_rin = max(int(np.sum(ring_in_loc)), 1)
    n_rout = max(int(np.sum(ring_out_loc)), 1)
    oar_specs = [
        (name, m, int(np.sum(m)), float(case.oar_weights[name]), case.oar_types[name], float(case.oar_limits_gy[name]) / case.rx_gy)
        for name, m in oar_loc.items() if np.any(m)
    ]

    def loss_and_grad(w):
        d = D_opt_csr.dot(w)
        g_d = np.zeros(n_opt, dtype=np.float64)
        loss = 0.0
        d_ptv = d[ptv_loc]
        under = np.maximum(0.0, 1.015 - d_ptv)
        over = np.maximum(0.0, d_ptv - 1.045)
        c_u, c_o = 280.0 / n_ptv, 200.0 / n_ptv
        loss += c_u * float(np.sum(under * under)) + c_o * float(np.sum(over * over))
        g_d[ptv_loc] += -2.0 * c_u * under + 2.0 * c_o * over

        for _, m, cnt, ow, otype, lim_rel in oar_specs:
            d_o = d[m]
            if otype == "serial":
                exc = np.maximum(0.0, d_o - 0.18 * lim_rel)
                hot = np.maximum(0.0, d_o - 0.45 * lim_rel)
                cs, ch = (12.0 * ow) / cnt, (55.0 * ow) / cnt
                loss += cs * float(np.sum(exc * exc)) + ch * float(np.sum(hot * hot))
                g_d[m] += 2.0 * cs * exc + 2.0 * ch * hot
            else:
                sh = np.maximum(0.0, d_o - 0.38)
                cm, csh = (7.0 * ow) / cnt, (16.0 * ow) / cnt
                loss += cm * float(np.sum(d_o * d_o)) + csh * float(np.sum(sh * sh))
                g_d[m] += 2.0 * cm * d_o + 2.0 * csh * sh

        d_rin = d[ring_in_loc]
        exc_rin = np.maximum(0.0, d_rin - ring_cap[ring_in_loc])
        crin = 30.0 / n_rin
        loss += crin * float(np.sum(exc_rin * exc_rin))
        g_d[ring_in_loc] += 2.0 * crin * exc_rin

        d_rout = d[ring_out_loc]
        exc_rout = np.maximum(0.0, d_rout - 0.22)
        crout = 12.0 / n_rout
        loss += crout * float(np.sum(exc_rout * exc_rout))
        g_d[ring_out_loc] += 2.0 * crout * exc_rout

        reg_l2 = 0.002 / n_seg
        loss += reg_l2 * float(np.sum(w * w))
        return loss, D_opt_T.dot(g_d) + 2.0 * reg_l2 * w

    res = minimize(loss_and_grad, np.full(n_seg, 0.05), method="L-BFGS-B", jac=True,
                   bounds=[(0.0, None)] * n_seg, options={"maxiter": 150, "ftol": 1e-8})
    w_opt = np.maximum(res.x, 0.0)
    dose_body = D_full.dot(w_opt)
    d95_raw = float(np.percentile(dose_body[ptv_b], 5.0))
    scale = case.rx_gy / max(d95_raw, 1e-6)
    dose_gy = dose_body * scale
    w_gy = w_opt * scale

    # Bortfeld MU per CP
    cp_row_segs = defaultdict(lambda: defaultdict(list))
    for meta, wg in zip(all_metas, w_gy):
        cp_row_segs[meta.sector_idx][meta.row_idx].append((meta.x_left, meta.x_right, float(wg)))

    cp_mus = np.zeros(36, dtype=np.float64)
    for cp_i, rows_d in cp_row_segs.items():
        max_f = 0.0
        for segs in rows_d.values():
            segs.sort(key=lambda t: t[0])
            pf, pxr, tv = 0.0, None, 0.0
            for xl, xr, fv in segs:
                if pxr is not None and (xl - pxr) > 3.0:
                    pf = 0.0
                if fv > pf:
                    tv += fv - pf
                pf, pxr = fv, xr
            if tv > max_f:
                max_f = tv
        of = _output_factor_6mv(cp_areas.get(cp_i, 50.0))
        cp_mus[cp_i] = (max_f * (1.0 / case.fractions) * 100.0) / of

    total_mu = float(np.sum(cp_mus))
    beam_on_s = max(358.0 / MAX_GANTRY_SPEED_DPS, total_mu / (MAX_DOSE_RATE_MUPM / 60.0))

    # Collimator slew & AFS delivery times (both nominal unmerged and merged plateaus)
    n_sec = len(sec_colls)
    total_slew = 0.0
    n_merged_transitions = 0
    for i in range(1, n_sec):
        d = abs(_tb_signed_angle(sec_colls[i]) - _tb_signed_angle(sec_colls[i - 1]))
        total_slew += d
        if d >= 10.0:
            n_merged_transitions += 1
    slew_s = total_slew / MAX_COLL_SPEED_DPS
    afs_unmerged_s = beam_on_s + slew_s + AFS_OVERHEAD_SEC * max(n_sec - 1, 0)
    afs_merged_s = beam_on_s + slew_s + AFS_OVERHEAD_SEC * n_merged_transitions

    # Target & OAR metrics
    ptv_d = dose_gy[ptv_b]
    d98, d50, d2 = np.percentile(ptv_d, [2.0, 50.0, 98.0])
    hi = float((d2 - d98) / max(d50, 1e-6))
    tv = float(np.sum(ptv_b))
    piv = float(np.sum(dose_gy >= case.rx_gy))
    tv_piv = float(np.sum(ptv_b & (dose_gy >= case.rx_gy)))
    ci = (tv_piv * tv_piv) / max(tv * piv, 1e-6)
    nt_mean = float(np.mean(dose_gy[~ptv_b]))

    oar_out = {}
    n_003 = max(1, int(round(0.03 / case.voxel_vol_cc)))
    for oname, m in oar_b.items():
        do = dose_gy[m]
        ds = np.sort(do)[::-1]
        oar_out[oname] = {
            "Dmean_Gy": float(np.mean(do)),
            "Dmax_Gy": float(ds[min(n_003 - 1, len(ds) - 1)]),
            "V50Gy_pct": float(100.0 * np.mean(do >= 50.0)),
        }

    # Package minimal PlanResult
    from delivery_model import DeliveryMetrics
    dm = DeliveryMetrics(
        strategy=label, n_fields=n_sec, total_mu_per_fx=total_mu,
        mean_aperture_area_cm2=0.0, mean_leaf_span_mm=0.0,
        total_coll_slew_deg=total_slew, beam_on_sec=beam_on_s,
        coll_slew_sec=slew_s, afs_overhead_sec=AFS_OVERHEAD_SEC * max(n_sec - 1, 0),
        total_delivery_afs_sec=afs_unmerged_s, total_delivery_manual_sec=0.0,
    )
    pr = PlanResult(
        case_name=case.name, site=case.site, strategy=label, rx_gy=case.rx_gy,
        dose_3d_gy=np.zeros((1, 1, 1), dtype=np.float32),
        ptv_metrics={"CI_Paddick": ci, "HI": hi, "Body_NT_Dmean_Gy": nt_mean},
        oar_metrics=oar_out, delivery=dm, sector_coll_angles=sec_colls,
    )
    return pr, afs_unmerged_s, afs_merged_s, total_slew


def plot_pareto(df: pd.DataFrame):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.5,
        "axes.titlesize": 10.5, "axes.titleweight": "bold",
        "figure.dpi": 300, "savefig.dpi": 300,
        "axes.spines.top": False, "axes.spines.right": False,
    })

    widths_order = [10, 20, 30, 45, 60, 358]
    labels = ["10°\n(36 sec)", "20°\n(18 sec)", "30°\n(12 sec)", "45°\n(8 sec)", "60°\n(6 sec)", "Fixed 30°\n(1 arc)"]

    g = df.groupby("Sector_Width_deg").mean(numeric_only=True).reindex(widths_order)
    g_pro = df[df["Site"] == "Prostate"].groupby("Sector_Width_deg").mean(numeric_only=True).reindex(widths_order)
    g_hn = df[df["Site"] == "HN"].groupby("Sector_Width_deg").mean(numeric_only=True).reindex(widths_order)

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.0))
    x = np.arange(len(widths_order))

    # Panel A: Paddick CI vs Sector Width
    ax = axes[0, 0]
    ax.plot(x, g_pro["CI_Paddick"], "o-", color="#1f77b4", lw=2.0, ms=6, label="Prostate Mean (n=2)")
    ax.plot(x, g_hn["CI_Paddick"], "s-", color="#d62728", lw=2.0, ms=6, label="H&N Mean (n=2)")
    ax.plot(x, g["CI_Paddick"], "^--", color="#222222", lw=1.8, ms=6, label="All Cases Mean (n=4)")
    ax.axvspan(1.65, 2.35, color="#e6f4ea", alpha=0.7, label="Sweet Spot (20°–30°)")
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("Paddick Conformity Index (CI)")
    ax.set_title("A. Target Conformity vs. Collimator Sector Width")
    ax.legend(loc="lower left", fontsize=8.0)
    ax.grid(alpha=0.25)

    # Panel B: Critical OAR Sparing (Rectum Dmean & Spinal Cord Dmax)
    ax = axes[0, 1]
    ax2 = ax.twinx()
    l1 = ax.plot(x, g_pro["Primary_OAR_Gy"], "o-", color="#1f77b4", lw=2.0, ms=6, label="Prostate Rectum Dmean (Gy)")
    l2 = ax2.plot(x, g_hn["Primary_OAR_Gy"], "s-", color="#d62728", lw=2.0, ms=6, label="H&N Spinal Cord Dmax (Gy)")
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("Prostate Rectum Dmean (Gy)", color="#1f77b4")
    ax2.set_ylabel("H&N Spinal Cord Dmax (Gy)", color="#d62728")
    ax.set_title("B. Primary OAR Sparing vs. Sector Width (Lower = Better)")
    lns = l1 + l2
    ax.legend(lns, [l.get_label() for l in lns], loc="upper left", fontsize=8.0)
    ax.grid(alpha=0.25)

    # Panel C: True Collimator Change Frequency (Nominal Sectors vs Actual >=10 deg Changes)
    ax = axes[1, 0]
    w_bar = 0.35
    x5 = np.arange(5)
    g5 = g.iloc[:5]
    ax.bar(x5 - w_bar/2, g5["Nominal_Sectors"], width=w_bar, color="#adb5bd", label="Nominal Sub-Arcs")
    ax.bar(x5 + w_bar/2, g5["Merged_Fields"], width=w_bar, color="#2a9d8f", label="Actual Needed Fields (|Δθc| ≥ 10°)")
    for i in range(5):
        ax.text(i + w_bar/2, g5["Merged_Fields"].iloc[i] + 0.6, f"{g5['Merged_Fields'].iloc[i]:.1f}", ha="center", fontsize=8.5, fontweight="bold")
    ax.set_xticks(x5); ax.set_xticklabels(labels[:5])
    ax.set_ylabel("Number of Sub-Arcs / 358° Arc")
    ax.set_title("C. Nominal Sub-Arcs vs. True Collimator Change Frequency")
    ax.legend(loc="upper right", fontsize=8.0)
    ax.grid(axis="y", alpha=0.25)

    # Panel D: Pareto Frontier — Conformity Index vs TrueBeam AFS Delivery Time
    ax = axes[1, 1]
    colors_p = ["#9b5de5", "#d62728", "#2a9d8f", "#f4a261", "#457b9d", "#555555"]
    for i, wd in enumerate(widths_order):
        t_unm = g.loc[wd, "AFS_Unmerged_sec"]
        t_mrg = g.loc[wd, "AFS_Merged_sec"]
        ci_v = g.loc[wd, "CI_Paddick"]
        lbl = f"{wd}°" if wd < 358 else "Fixed 30°"
        ax.scatter(t_unm, ci_v, s=90, color=colors_p[i], marker="o", zorder=4)
        ax.annotate(f"{lbl} (unm)", (t_unm, ci_v), xytext=(5, 4), textcoords="offset points", fontsize=8.0, color=colors_p[i], fontweight="bold")
        if wd < 358:
            ax.scatter(t_mrg, ci_v, s=70, color=colors_p[i], marker="^", alpha=0.75, zorder=4)
            ax.plot([t_mrg, t_unm], [ci_v, ci_v], ls=":", color=colors_p[i], lw=1.0)
    ax.set_xlabel("TrueBeam AFS Delivery Time (s)  [● Unmerged | ▲ Merged Plateaus]")
    ax.set_ylabel("Cohort Mean Paddick CI")
    ax.set_title("D. Dosimetric Quality vs. TrueBeam Delivery Time Pareto Frontier")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    out_fig = BASE_DIR / "fig5_sector_width_pareto.png"
    plt.savefig(out_fig, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_fig}")


def main():
    t0 = time.time()
    all_cases = {c.name: c for c in build_all_cases(voxel_mm=3.0)}
    gantries_36 = make_fixed_36_gantries()
    rows = []

    for cname in TEST_CASES:
        case = all_cases[cname]
        print(f"\n=== Sector-Width Sweep: {cname} ({case.site}) ===")
        body_depths = precompute_body_depths(case, gantries_36)

        # Precompute 36 x 36 BEV anatomy cost matrix ONCE per case
        x, y, z = case.coords_mm
        X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
        ptv_xyz = np.column_stack([X[case.ptv], Y[case.ptv], Z[case.ptv]])
        if len(ptv_xyz) > 1200:
            ptv_xyz = ptv_xyz[::max(1, len(ptv_xyz) // 1200)]
        oar_xyz = {}
        for oname, mask in case.oars.items():
            pts = np.column_stack([X[mask], Y[mask], Z[mask]])
            if len(pts) > 1000:
                pts = pts[::max(1, len(pts) // 1000)]
            oar_xyz[oname] = pts

        cp_cost_mat = np.zeros((36, len(CANDIDATE_COLL_ANGLES)), dtype=np.float64)
        for ci, g in enumerate(gantries_36):
            for ai, c_deg in enumerate(CANDIDATE_COLL_ANGLES):
                tot, _, _, _, _ = evaluate_bev_collimator_cost(ptv_xyz, oar_xyz, case.oar_weights, g, float(c_deg))
                cp_cost_mat[ci, ai] = tot

        # Run 5 sector widths + Fixed 30 deg baseline on identical 36 CPs
        configs = [(wd, f"Seg{wd}") for wd in SECTOR_WIDTHS] + [(358, "Fixed30")]
        for wd, lbl in configs:
            if wd < 358:
                cp_c, sec_c, sec_sp, n_chg, bev_c = optimize_collimators_for_width(cp_cost_mat, wd)
            else:
                cp_c = [30.0] * 36
                sec_c = [30.0]
                sec_sp = [358.0]
                n_chg = 0
                bev_c = float(np.mean(cp_cost_mat[:, 6]))  # 30 deg index

            pr, afs_unm, afs_mrg, slew_deg = run_plan_with_custom_36_colls(
                case, gantries_36, cp_c, sec_c, sec_sp, body_depths, lbl
            )
            prim_oar = (
                pr.oar_metrics["Rectum"]["Dmean_Gy"]
                if case.site == "Prostate"
                else pr.oar_metrics["SpinalCord"]["Dmax_Gy"]
            )
            sec_oar = (
                pr.oar_metrics["Bladder"]["Dmean_Gy"]
                if case.site == "Prostate"
                else 0.5 * (pr.oar_metrics["Parotid_L"]["Dmean_Gy"] + pr.oar_metrics["Parotid_R"]["Dmean_Gy"])
            )
            print(
                f"  [{lbl:7s}] N_sec={len(sec_c):2d} | EffChg={n_chg:2d} (Merged={n_chg+1:2d}) | "
                f"BEV={bev_c:.2f} | CI={pr.ptv_metrics['CI_Paddick']:.3f} HI={pr.ptv_metrics['HI']:.3f} | "
                f"OAR1={prim_oar:.2f}Gy OAR2={sec_oar:.2f}Gy | MU={pr.delivery.total_mu_per_fx:.0f} | "
                f"T_unm={afs_unm:.0f}s T_mrg={afs_mrg:.0f}s"
            )
            rows.append({
                "Case": cname,
                "Site": case.site,
                "Sector_Width_deg": wd,
                "Label": lbl,
                "Nominal_Sectors": len(sec_c),
                "Eff_Coll_Changes": n_chg,
                "Merged_Fields": n_chg + 1,
                "BEV_Cost": bev_c,
                "CI_Paddick": pr.ptv_metrics["CI_Paddick"],
                "HI": pr.ptv_metrics["HI"],
                "Body_NT_Dmean_Gy": pr.ptv_metrics["Body_NT_Dmean_Gy"],
                "Primary_OAR_Gy": prim_oar,
                "Secondary_OAR_Gy": sec_oar,
                "MU_per_fx": pr.delivery.total_mu_per_fx,
                "Total_Slew_deg": slew_deg,
                "AFS_Unmerged_sec": afs_unm,
                "AFS_Merged_sec": afs_mrg,
            })

    df = pd.DataFrame(rows)
    out_csv = BASE_DIR / "sector_width_sweep.csv"
    df.to_csv(out_csv, index=False)
    print(f"\n=== SWEEP COMPLETE in {time.time() - t0:.1f} s -> {out_csv} ===")
    print("\n--- Overall Cohort Mean by Sector Width (n=4) ---")
    cols = ["Nominal_Sectors", "Eff_Coll_Changes", "Merged_Fields", "BEV_Cost", "CI_Paddick", "HI", "Body_NT_Dmean_Gy", "MU_per_fx", "AFS_Unmerged_sec", "AFS_Merged_sec"]
    print(df.groupby("Sector_Width_deg")[cols].mean().reindex([10, 20, 30, 45, 60, 358]).round(3).to_string())

    print("\n--- Site-Stratified Primary OAR & CI ---")
    print(df.groupby(["Site", "Sector_Width_deg"])[["Eff_Coll_Changes", "CI_Paddick", "HI", "Primary_OAR_Gy", "Secondary_OAR_Gy", "AFS_Unmerged_sec", "AFS_Merged_sec"]].mean().round(3).to_string())

    plot_pareto(df)


if __name__ == "__main__":
    main()
