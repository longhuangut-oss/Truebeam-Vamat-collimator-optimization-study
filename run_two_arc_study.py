"""
Two-Full-Arc Coplanar TrueBeam VMAT with 30-Degree Segmented Complementary Collimator Optimization
==================================================================================================
Evaluates three coplanar 2-full-arc VMAT strategies across all 8 clinical cases
(4 Prostate + 4 Head & Neck, 24 two-arc plans total):
  1. 2Arc_Fixed0        : Arc 1 CW (181->179, Coll 0 deg)  + Arc 2 CCW (179->181, Coll 0 deg)
  2. 2Arc_Fixed30_330   : Arc 1 CW (181->179, Coll 30 deg) + Arc 2 CCW (179->181, Coll 330 deg)
  3. 2Arc_Seg30_OptColl : Arc 1 CW (12 x 30 deg optimal)   + Arc 2 CCW (12 x 30 deg complementary
                          optimal with >= 25 deg angular separation from Arc 1 and >= 15 deg
                          oblique-angle floor to prevent coplanar interleaf-leakage stacking)

Outputs:
  - two_arc_summary_metrics.csv
  - two_arc_oar_metrics.csv
  - two_arc_collimator_trajectories.csv
  - fig6_two_arc_collimator_trajectories.png
  - fig7_two_arc_dosimetry_comparison.png
"""

import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import distance_transform_edt
from scipy.optimize import minimize
from scipy.stats import wilcoxon, ttest_rel

from phantoms import build_all_cases, PatientCase
from mlc_physics import (
    precompute_body_depths,
    build_control_point_sparse_columns,
)
from collimator_opt import (
    CANDIDATE_COLL_ANGLES,
    evaluate_bev_collimator_cost,
    map_to_truebeam_collimator_sequence,
    _slew_mod180,
)
from vmat_planner import _assemble_csc, _output_factor_6mv
from delivery_model import (
    MAX_GANTRY_SPEED_DPS,
    MAX_COLL_SPEED_DPS,
    MAX_DOSE_RATE_MUPM,
    AFS_OVERHEAD_SEC,
    _tb_signed_angle,
)

BASE_DIR = Path(__file__).resolve().parent
STRATEGIES = ["2Arc_Fixed0", "2Arc_Fixed30_330", "2Arc_Seg30_OptColl"]


def get_12_sectors_30deg() -> List[Tuple[int, float, float, List[float]]]:
    """
    Divide a 358 deg full arc (181 -> 179 deg CW) into 12 contiguous 30 deg sectors
    (11 x 30 deg + 1 x 28 deg), with 3 equally spaced control points per sector
    (36 CPs per arc, 72 CPs total for 2-arc plans).
    """
    sectors = []
    unwrapped = 181.0
    for s in range(12):
        span = 30.0 if s < 11 else 28.0
        u0 = unwrapped
        u1 = unwrapped + span
        cps_u = np.linspace(u0 + span / 6.0, u1 - span / 6.0, 3)
        cps_deg = [float(a % 360.0) for a in cps_u]
        sectors.append((s, float(u0 % 360.0), float(u1 % 360.0), cps_deg))
        unwrapped = u1
    return sectors


def _solve_dp_path(sec_cost: np.ndarray, slew_penalty: float = 0.04) -> np.ndarray:
    n_sec, n_ang = sec_cost.shape
    slew_mat = np.zeros((n_ang, n_ang), dtype=np.float64)
    for i in range(n_ang):
        for j in range(n_ang):
            slew_mat[i, j] = slew_penalty * (_slew_mod180(CANDIDATE_COLL_ANGLES[i], CANDIDATE_COLL_ANGLES[j]) / 90.0)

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
    return opt_idx


def optimize_two_arc_complementary_collimators(
    case: PatientCase,
    sectors_12: List[Tuple[int, float, float, List[float]]],
    min_oblique_deg: float = 15.0,
    min_arc_sep_deg: float = 25.0,
) -> Tuple[List[float], List[float], np.ndarray]:
    """
    Optimize 12 x 30 deg collimator angles for BOTH coplanar full arcs:
      - Arc 1 (CW, S1..S12): primary anatomy-optimal trajectory (with >= 15 deg oblique floor
        to eliminate coplanar 0-deg interleaf-leakage stacking).
      - Arc 2 (CCW, S12..S1): complementary anatomy-optimal trajectory constrained to maintain
        >= 25 deg angular separation (mod 180) from Arc 1 in every sector for orthogonal
        leaf-edge sampling and leakage decorrelation.

    Returns (arc1_tb_angles[12], arc2_tb_angles_by_sector_S1_to_S12[12], sec_cost_mat[12, 36]).
    """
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

    n_sec = len(sectors_12)
    n_ang = len(CANDIDATE_COLL_ANGLES)
    sec_cost = np.zeros((n_sec, n_ang), dtype=np.float64)

    for s_idx, _, _, cps in sectors_12:
        for a_idx, c_deg in enumerate(CANDIDATE_COLL_ANGLES):
            vals = [
                evaluate_bev_collimator_cost(ptv_xyz, oar_xyz, case.oar_weights, g, float(c_deg))[0]
                for g in cps
            ]
            sec_cost[s_idx, a_idx] = float(np.mean(vals))

    # Apply mild oblique-angle floor penalty (|angle mod 180| < 15 deg) to prevent 0-deg interleaf stacking
    oblique_pen = np.array([
        0.35 if _slew_mod180(float(a), 0.0) < min_oblique_deg else 0.0
        for a in CANDIDATE_COLL_ANGLES
    ])
    sec_cost_arc1 = sec_cost + oblique_pen[None, :]

    # Solve Arc 1 (CW: S1 -> S12)
    idx_arc1 = _solve_dp_path(sec_cost_arc1, slew_penalty=0.04)
    ang1_mod180 = [float(CANDIDATE_COLL_ANGLES[i]) for i in idx_arc1]
    tb_arc1 = map_to_truebeam_collimator_sequence(ang1_mod180)

    # Build complementary cost matrix for Arc 2 (CCW: S12 -> S1), enforcing >= min_arc_sep_deg from Arc 1
    sec_cost_arc2_cw = sec_cost + oblique_pen[None, :]
    for s in range(n_sec):
        a1 = ang1_mod180[s]
        for j, a2 in enumerate(CANDIDATE_COLL_ANGLES):
            if _slew_mod180(float(a2), a1) < min_arc_sep_deg:
                sec_cost_arc2_cw[s, j] += 5.0  # strong separation constraint

    # Solve DP in CCW delivery order (S12 -> S1) so collimator slewing is minimized in actual CCW order
    idx_arc2_ccw = _solve_dp_path(sec_cost_arc2_cw[::-1, :], slew_penalty=0.04)
    ang2_ccw_mod180 = [float(CANDIDATE_COLL_ANGLES[i]) for i in idx_arc2_ccw]
    tb_arc2_ccw = map_to_truebeam_collimator_sequence(ang2_ccw_mod180)
    # Re-index by S1..S12 for easy side-by-side table comparison with Arc 1
    tb_arc2_by_sec = list(reversed(tb_arc2_ccw))

    return tb_arc1, tb_arc2_by_sec, sec_cost


def optimize_two_arc_plan(
    case: PatientCase,
    strategy: str,
    sectors_12: List[Tuple[int, float, float, List[float]]],
    arc1_colls: List[float],
    arc2_colls: List[float],
    body_depths: Dict[float, np.ndarray],
) -> Tuple[Dict[str, float], Dict[str, Dict[str, float]], Dict[str, float]]:
    """
    Optimize a 2-full-arc coplanar VMAT plan (72 control points: 36 CW + 36 CCW)
    normalized identically to PTV D95% = 100% Rx.
    """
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

    # Build 72 control points: Arc 1 CW (0..35) + Arc 2 CCW (36..71)
    cp_schedule: List[Tuple[float, float, int]] = []
    if strategy == "2Arc_Fixed0":
        c1_list = [0.0] * 12
        c2_list = [0.0] * 12
    elif strategy == "2Arc_Fixed30_330":
        c1_list = [30.0] * 12
        c2_list = [330.0] * 12
    elif strategy == "2Arc_Seg30_OptColl":
        c1_list = list(arc1_colls)
        c2_list = list(arc2_colls)
    else:
        raise ValueError(strategy)

    cp_counter = 0
    for s_idx, _, _, cps in sectors_12:
        for g in cps:
            cp_schedule.append((g, c1_list[s_idx], cp_counter))
            cp_counter += 1
    for s_idx, _, _, cps in reversed(sectors_12):
        for g in reversed(cps):
            cp_schedule.append((g, c2_list[s_idx], cp_counter))
            cp_counter += 1

    all_col_rows, all_col_vals, all_metas = [], [], []
    cp_areas = {}
    for g_deg, c_deg, cp_id in cp_schedule:
        c_rows, c_vals, metas, j_area, _ = build_control_point_sparse_columns(
            body_pts=body_pts, depth_body=body_depths[g_deg], ptv_xyz=ptv_xyz,
            gantry_deg=g_deg, coll_deg=c_deg, sector_idx=cp_id, seg_width_mm=12.0,
        )
        all_col_rows.extend(c_rows)
        all_col_vals.extend(c_vals)
        all_metas.extend(metas)
        cp_areas[cp_id] = j_area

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

    res = minimize(loss_and_grad, np.full(n_seg, 0.03), method="L-BFGS-B", jac=True,
                   bounds=[(0.0, None)] * n_seg, options={"maxiter": 135, "ftol": 1e-8})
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

    cp_mus = np.zeros(72, dtype=np.float64)
    for cp_id, rows_d in cp_row_segs.items():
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
        of = _output_factor_6mv(cp_areas.get(cp_id, 50.0))
        cp_mus[cp_id] = (max_f * (1.0 / case.fractions) * 100.0) / of

    mu_arc1 = float(np.sum(cp_mus[:36]))
    mu_arc2 = float(np.sum(cp_mus[36:]))
    total_mu = mu_arc1 + mu_arc2

    # Delivery time (TrueBeam 6 MV, 600 MU/min, AFS)
    t_beam1 = max(358.0 / MAX_GANTRY_SPEED_DPS, mu_arc1 / (MAX_DOSE_RATE_MUPM / 60.0))
    t_beam2 = max(358.0 / MAX_GANTRY_SPEED_DPS, mu_arc2 / (MAX_DOSE_RATE_MUPM / 60.0))
    beam_on_s = t_beam1 + t_beam2

    if strategy == "2Arc_Seg30_OptColl":
        # Delivery order: Arc 1 CW (c1[0..11]) then Arc 2 CCW (c2[11..0])
        full_seq = c1_list + list(reversed(c2_list))
        n_fields = 24
        total_slew = 0.0
        n_eff_chg = 0
        for i in range(1, len(full_seq)):
            d = abs(_tb_signed_angle(full_seq[i]) - _tb_signed_angle(full_seq[i - 1]))
            total_slew += d
            if d >= 10.0:
                n_eff_chg += 1
        slew_s = total_slew / MAX_COLL_SPEED_DPS
        afs_unmerged = beam_on_s + slew_s + AFS_OVERHEAD_SEC * (n_fields - 1)
        afs_merged = beam_on_s + slew_s + AFS_OVERHEAD_SEC * (n_eff_chg + 1)
    else:
        n_fields = 2
        total_slew = abs(_tb_signed_angle(c2_list[0]) - _tb_signed_angle(c1_list[0]))
        slew_s = total_slew / MAX_COLL_SPEED_DPS
        afs_unmerged = beam_on_s + slew_s + AFS_OVERHEAD_SEC
        afs_merged = afs_unmerged
        n_eff_chg = 1 if total_slew >= 10.0 else 0

    # PTV & OAR metrics
    ptv_d = dose_gy[ptv_b]
    d98, d50, d2 = np.percentile(ptv_d, [2.0, 50.0, 98.0])
    hi = float((d2 - d98) / max(d50, 1e-6))
    tv = float(np.sum(ptv_b))
    piv = float(np.sum(dose_gy >= case.rx_gy))
    tv_piv = float(np.sum(ptv_b & (dose_gy >= case.rx_gy)))
    ci = (tv_piv * tv_piv) / max(tv * piv, 1e-6)
    v50 = float(np.sum(dose_gy >= 0.5 * case.rx_gy))
    gi = v50 / max(piv, 1e-6)
    nt_mean = float(np.mean(dose_gy[~ptv_b]))

    ptv_m = {
        "CI_Paddick": ci, "HI": hi, "GI": gi, "Body_NT_Dmean_Gy": nt_mean,
    }
    deliv_m = {
        "N_Fields": n_fields, "Eff_Changes": n_eff_chg, "MU_per_fx": total_mu,
        "Total_Slew_deg": total_slew, "AFS_Unmerged_sec": afs_unmerged, "AFS_Merged_sec": afs_merged,
    }

    oar_m = {}
    n_2cc = max(1, int(round(2.0 / case.voxel_vol_cc)))
    n_003 = max(1, int(round(0.03 / case.voxel_vol_cc)))
    for oname, m in oar_b.items():
        do = dose_gy[m]
        ds = np.sort(do)[::-1]
        oar_m[oname] = {
            "Dmean_Gy": float(np.mean(do)),
            "Dmax_Gy": float(ds[min(n_003 - 1, len(ds) - 1)]),
            "D2cc_Gy": float(ds[min(n_2cc - 1, len(ds) - 1)]),
            "V50Gy_pct": float(100.0 * np.mean(do >= 50.0)),
            "V26Gy_pct": float(100.0 * np.mean(do >= 26.0)),
        }

    return ptv_m, oar_m, deliv_m


def plot_two_arc_trajectories(df_coll: pd.DataFrame):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.8,
        "axes.titlesize": 9.8, "axes.titleweight": "bold",
        "figure.dpi": 300, "savefig.dpi": 300,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    cases_order = [
        "Prostate_Simple", "Prostate_SV", "Prostate_PelvicNodes", "Prostate_AsymSV",
        "HN_Oropharynx_Bilat", "HN_Nasopharynx", "HN_Larynx_BilatNeck", "HN_Unilateral_Tonsil",
    ]
    fig, axes = plt.subplots(2, 4, figsize=(14.8, 6.8), sharex=True, sharey=True)
    for idx, cname in enumerate(cases_order):
        ax = axes[idx // 4, idx % 4]
        sub = df_coll[df_coll["Case"] == cname].sort_values("Sector")
        sec = sub["Sector"].values
        # Plot mod 180 orientation so separation between Arc 1 and Arc 2 is immediately clear
        a1 = sub["Arc1_CW_Coll_deg"].values % 180.0
        a2 = sub["Arc2_CCW_Coll_deg"].values % 180.0
        ax.plot(sec, a1, "o-", color="#d62728", lw=1.8, ms=4.8, label="Arc 1 CW (Opt)")
        ax.plot(sec, a2, "s--", color="#1f77b4", lw=1.8, ms=4.5, label="Arc 2 CCW (Comp)")
        ax.axhline(30.0, color="#888888", ls=":", lw=0.9, label="Std 30° / 150°")
        ax.axhline(150.0, color="#888888", ls=":", lw=0.9)
        ax.set_title(cname.replace("_", " "))
        ax.set_xticks([1, 3, 6, 9, 12])
        ax.set_xticklabels(["S1", "S3", "S6", "S9", "S12"])
        ax.set_ylim(-5, 185)
        ax.grid(alpha=0.25)
        if idx % 4 == 0:
            ax.set_ylabel("Collimator Orientation (deg, mod 180°)")
        if idx // 4 == 1:
            ax.set_xlabel("30° Sector (S1: 181°–211° ... S12: 151°–179°)")
        if idx == 0:
            ax.legend(loc="upper right", fontsize=7.5, framealpha=0.92)

    fig.suptitle(
        "Two-Full-Arc Coplanar TrueBeam VMAT: Automated 30°-Sector Collimator Angles (Arc 1 CW & Complementary Arc 2 CCW)",
        fontsize=12.0, fontweight="bold", y=0.99,
    )
    plt.tight_layout()
    out_p = BASE_DIR / "fig6_two_arc_collimator_trajectories.png"
    plt.savefig(out_p, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


def plot_two_arc_dosimetry(df_sum: pd.DataFrame, df_oar: pd.DataFrame):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.2,
        "axes.titlesize": 10.2, "axes.titleweight": "bold",
        "figure.dpi": 300, "savefig.dpi": 300,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    cases_order = [
        "Prostate_Simple", "Prostate_SV", "Prostate_PelvicNodes", "Prostate_AsymSV",
        "HN_Oropharynx_Bilat", "HN_Nasopharynx", "HN_Larynx_BilatNeck", "HN_Unilateral_Tonsil",
    ]
    short_names = [
        "Pr-Simple", "Pr-SV", "Pr-Nodes", "Pr-AsymSV",
        "HN-Oroph", "HN-NPC", "HN-Larynx", "HN-Tonsil",
    ]
    colors = {"2Arc_Fixed0": "#8c564b", "2Arc_Fixed30_330": "#2ca02c", "2Arc_Seg30_OptColl": "#d62728"}
    labels = {"2Arc_Fixed0": "2-Arc Fixed (0°/0°)", "2Arc_Fixed30_330": "2-Arc Clinical (30°/330°)", "2Arc_Seg30_OptColl": "2-Arc Seg30 OptColl (12×30°)"}

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.0))
    x = np.arange(len(cases_order))
    w = 0.26

    # Panel A: Paddick CI across all 8 cases
    ax = axes[0, 0]
    for i, st in enumerate(STRATEGIES):
        vals = [df_sum[(df_sum["Case"] == c) & (df_sum["Strategy"] == st)]["CI_Paddick"].values[0] for c in cases_order]
        ax.bar(x + (i - 1) * w, vals, width=w, color=colors[st], label=labels[st])
    ax.set_xticks(x); ax.set_xticklabels(short_names, rotation=28, ha="right")
    ax.set_ylim(0.45, 0.96)
    ax.set_ylabel("Paddick Conformity Index (CI)")
    ax.set_title("A. Two-Arc Target Conformity Across All 8 Cases")
    ax.legend(loc="lower left", fontsize=7.8)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Cohort-Average OAR Sparing
    ax = axes[0, 1]
    oar_specs = [
        ("Prostate", "Rectum", "Dmean_Gy", "Prostate\nRectum\nDmean"),
        ("Prostate", "Bladder", "Dmean_Gy", "Prostate\nBladder\nDmean"),
        ("HN", "SpinalCord", "Dmax_Gy", "H&N\nCord\nDmax"),
        ("HN", "Brainstem", "Dmax_Gy", "H&N\nBrainstem\nDmax"),
        ("HN", "Parotid_L", "Dmean_Gy", "H&N\nParotid-L\nDmean"),
        ("HN", "Parotid_R", "Dmean_Gy", "H&N\nParotid-R\nDmean"),
    ]
    x2 = np.arange(len(oar_specs))
    for i, st in enumerate(STRATEGIES):
        vals = [
            float(df_oar[(df_oar["Site"] == s) & (df_oar["OAR"] == o) & (df_oar["Strategy"] == st)][col].mean())
            for s, o, col, _ in oar_specs
        ]
        ax.bar(x2 + (i - 1) * w, vals, width=w, color=colors[st], label=labels[st])
    ax.set_xticks(x2); ax.set_xticklabels([t[3] for t in oar_specs], fontsize=8.0)
    ax.set_ylabel("Cohort Mean Dose (Gy)")
    ax.set_title("B. Two-Arc Critical OAR Sparing (Prostate & H&N)")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Homogeneity Index (HI)
    ax = axes[1, 0]
    for i, st in enumerate(STRATEGIES):
        vals = [df_sum[(df_sum["Case"] == c) & (df_sum["Strategy"] == st)]["HI"].values[0] for c in cases_order]
        ax.bar(x + (i - 1) * w, vals, width=w, color=colors[st], label=labels[st])
    ax.set_xticks(x); ax.set_xticklabels(short_names, rotation=28, ha="right")
    ax.set_ylabel("Homogeneity Index (HI, Lower = Better)")
    ax.set_title("C. Target Homogeneity Index Across All 8 Cases")
    ax.grid(axis="y", alpha=0.25)

    # Panel D: MU & TrueBeam AFS Delivery Time (Cohort Mean)
    ax = axes[1, 1]
    g = df_sum.groupby("Strategy")[["MU_per_fx", "AFS_Unmerged_sec", "AFS_Merged_sec"]].mean().reindex(STRATEGIES)
    y_p = np.arange(len(STRATEGIES))
    ax.barh(y_p - 0.16, g["AFS_Unmerged_sec"], height=0.30, color=[colors[s] for s in STRATEGIES], alpha=0.90, label="AFS Time (Unmerged)")
    ax.barh(y_p + 0.16, g["AFS_Merged_sec"], height=0.30, color=[colors[s] for s in STRATEGIES], alpha=0.45, hatch="//", label="AFS Time (Plateau-Merged)")
    for idx_s, st in enumerate(STRATEGIES):
        tu = g.loc[st, "AFS_Unmerged_sec"]
        tm = g.loc[st, "AFS_Merged_sec"]
        mu = g.loc[st, "MU_per_fx"]
        ax.text(tu + 8, idx_s - 0.16, f"{tu:.0f}s (MU={mu:.0f})", va="center", fontsize=8.2, fontweight="bold")
        if st == "2Arc_Seg30_OptColl":
            ax.text(tm + 8, idx_s + 0.16, f"{tm:.0f}s (merged)", va="center", fontsize=8.0)
    ax.set_yticks(y_p); ax.set_yticklabels([labels[s] for s in STRATEGIES])
    ax.set_xlim(0, g["AFS_Unmerged_sec"].max() * 1.42)
    ax.set_ylim(-0.6, 2.95)
    ax.set_xlabel("Per-Fraction TrueBeam 6 MV AFS Delivery Time (s)")
    ax.set_title("D. Two-Arc Delivery Time & MU Comparison (Cohort Mean)")
    ax.legend(loc="upper center", ncol=2, fontsize=7.6, framealpha=0.92)
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    out_p = BASE_DIR / "fig7_two_arc_dosimetry_comparison.png"
    plt.savefig(out_p, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


def main():
    t0 = time.time()
    cases = build_all_cases(voxel_mm=3.0)
    sectors_12 = get_12_sectors_30deg()
    all_gantries = sorted({g for _, _, _, cps in sectors_12 for g in cps})

    sum_rows, oar_rows, coll_rows = [], [], []

    for case in cases:
        t_c = time.time()
        print(f"\n=== 2-Full-Arc Study: {case.name} ({case.site}, PTV={case.ptv_vol_cc():.1f} cc) ===")
        body_depths = precompute_body_depths(case, all_gantries)
        a1_colls, a2_colls, _ = optimize_two_arc_complementary_collimators(case, sectors_12)
        print("  Arc 1 CW  (12x30 deg):", [int(round(a)) for a in a1_colls])
        print("  Arc 2 CCW (12x30 deg):", [int(round(a)) for a in a2_colls])

        for s_idx, g0, g1, _ in sectors_12:
            sep = _slew_mod180(a1_colls[s_idx], a2_colls[s_idx])
            coll_rows.append({
                "Case": case.name, "Site": case.site, "Sector": s_idx + 1,
                "Gantry_Start_deg": g0, "Gantry_Stop_deg": g1,
                "Arc1_CW_Coll_deg": a1_colls[s_idx],
                "Arc2_CCW_Coll_deg": a2_colls[s_idx],
                "Arc1_Arc2_Sep_deg": sep,
            })

        for st in STRATEGIES:
            pm, om, dm = optimize_two_arc_plan(case, st, sectors_12, a1_colls, a2_colls, body_depths)
            if case.site == "Prostate":
                ob = f"Rectum={om['Rectum']['Dmean_Gy']:.2f}Gy V50={om['Rectum']['V50Gy_pct']:.1f}% | Bladder={om['Bladder']['Dmean_Gy']:.2f}Gy"
            else:
                ob = f"Cord={om['SpinalCord']['Dmax_Gy']:.2f}Gy | BS={om['Brainstem']['Dmax_Gy']:.2f}Gy | Parotid={om['Parotid_L']['Dmean_Gy']:.1f}/{om['Parotid_R']['Dmean_Gy']:.1f}Gy"
            print(
                f"  [{st:18s}] CI={pm['CI_Paddick']:.3f} HI={pm['HI']:.3f} NT={pm['Body_NT_Dmean_Gy']:.2f}Gy | "
                f"MU={dm['MU_per_fx']:.0f} T_AFS={dm['AFS_Unmerged_sec']:.0f}s (mrg {dm['AFS_Merged_sec']:.0f}s) | {ob}"
            )
            sum_rows.append({
                "Case": case.name, "Site": case.site, "PTV_cc": case.ptv_vol_cc(),
                "Strategy": st, **pm, **dm,
            })
            for oname, od in om.items():
                oar_rows.append({"Case": case.name, "Site": case.site, "Strategy": st, "OAR": oname, **od})
        print(f"  Elapsed: {time.time() - t_c:.1f} s")

    df_sum = pd.DataFrame(sum_rows)
    df_oar = pd.DataFrame(oar_rows)
    df_coll = pd.DataFrame(coll_rows)

    df_sum.to_csv(BASE_DIR / "two_arc_summary_metrics.csv", index=False)
    df_oar.to_csv(BASE_DIR / "two_arc_oar_metrics.csv", index=False)
    df_coll.to_csv(BASE_DIR / "two_arc_collimator_trajectories.csv", index=False)

    print(f"\n=== ALL 24 TWO-ARC PLANS COMPLETE in {time.time() - t0:.1f} s ===")
    print("\n--- Site-Stratified Two-Arc Target & Delivery Summary ---")
    print(df_sum.groupby(["Site", "Strategy"])[["CI_Paddick", "HI", "Body_NT_Dmean_Gy", "MU_per_fx", "AFS_Unmerged_sec", "AFS_Merged_sec"]].mean().round(3).to_string())

    print("\n--- Paired Statistical Comparison (All 8 Cases: 2Arc_Seg30_OptColl vs Baselines) ---")
    for base in ["2Arc_Fixed0", "2Arc_Fixed30_330"]:
        s_opt = df_sum[df_sum["Strategy"] == "2Arc_Seg30_OptColl"].set_index("Case")
        s_bas = df_sum[df_sum["Strategy"] == base].set_index("Case")
        for col in ["CI_Paddick", "HI", "Body_NT_Dmean_Gy", "MU_per_fx"]:
            diff = s_opt[col] - s_bas[col]
            _, pt = ttest_rel(s_opt[col], s_bas[col])
            _, pw = wilcoxon(s_opt[col], s_bas[col])
            print(f"  vs {base:16s} | {col:16s}: delta={diff.mean():+.4f} ({100*diff.mean()/s_bas[col].mean():+.1f}%) | p_t={pt:.4f}, p_w={pw:.4f}")

    plot_two_arc_trajectories(df_coll)
    plot_two_arc_dosimetry(df_sum, df_oar)


if __name__ == "__main__":
    main()
