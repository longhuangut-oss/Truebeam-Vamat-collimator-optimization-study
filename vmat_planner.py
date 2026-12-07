"""
Per-Leaf-Row Sliding-Window VMAT Inverse Planner & Clinical Evaluator
=====================================================================
Optimizes non-negative fluence weights over sparse Millennium 120 per-leaf-row
sliding-window segments across all gantry control points for four TrueBeam
VMAT strategies:
  1. 1Arc_Coll0       : Single 358 deg arc (181->179), fixed collimator 0 deg
  2. 1Arc_Coll30      : Single 358 deg arc (181->179), fixed clinical collimator 30 deg
  3. 2Arc_Coll30_330  : Two 358 deg arcs (CW 30 deg + CCW 330 deg), clinical standard
  4. Seg20_OptColl    : Single 358 deg arc split into 18 x 20 deg sub-arcs with
                        automatically optimized per-sector collimator angles

Computes exact sliding-window Monitor Units via the Bortfeld total-positive-variation
leaf-motion theorem (naturally capturing the ~2x MU penalty of island-blocked rows).
Every plan is normalized identically to PTV D95% = 100% Rx.
"""

from collections import defaultdict
from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np
from scipy import sparse
from scipy.ndimage import distance_transform_edt
from scipy.optimize import minimize

from phantoms import PatientCase
from mlc_physics import (
    LeafSegmentMeta,
    get_sector_definitions,
    build_control_point_sparse_columns,
)
from delivery_model import DeliveryMetrics, estimate_truebeam_delivery


@dataclass
class PlanResult:
    case_name: str
    site: str
    strategy: str
    rx_gy: float
    dose_3d_gy: np.ndarray
    ptv_metrics: Dict[str, float]
    oar_metrics: Dict[str, Dict[str, float]]
    delivery: DeliveryMetrics
    sector_coll_angles: List[float]


def _output_factor_6mv(area_cm2: float) -> float:
    """Empirical 6 MV TrueBeam total scatter/output factor S_cp(A_eq) normalized to 10x10 cm^2."""
    eq_sq = np.sqrt(max(area_cm2, 1.0))
    return float(np.clip(0.84 + 0.16 * (eq_sq / (eq_sq + 3.0)) / (10.0 / 13.0), 0.80, 1.08))


def build_control_point_schedule(
    strategy: str, opt_sector_colls: List[float]
) -> Tuple[List[Tuple[float, float, int]], List[float], List[float], bool]:
    """
    Build the list of (gantry_deg, coll_deg, sector_idx) control points for a strategy.
    Returns (cp_list, sector_coll_angles, sector_spans_deg, is_two_arc).
    """
    sectors = get_sector_definitions()
    cp_list: List[Tuple[float, float, int]] = []
    sector_spans = [20.0 if s < 17 else 18.0 for s in range(18)]

    if strategy == "1Arc_Coll0":
        colls = [0.0] * 18
        for s_idx, _, _, cps in sectors:
            for g in cps:
                cp_list.append((g, 0.0, s_idx))
        return cp_list, colls, sector_spans, False

    elif strategy == "1Arc_Coll30":
        colls = [30.0] * 18
        for s_idx, _, _, cps in sectors:
            for g in cps:
                cp_list.append((g, 30.0, s_idx))
        return cp_list, colls, sector_spans, False

    elif strategy == "2Arc_Coll30_330":
        colls = [30.0] * 18 + [330.0] * 18
        spans = sector_spans + sector_spans
        for s_idx, _, _, cps in sectors:
            for g in cps:
                cp_list.append((g, 30.0, s_idx))
        for s_idx, _, _, cps in reversed(sectors):
            for g in reversed(cps):
                cp_list.append((g, 330.0, 18 + (17 - s_idx)))
        return cp_list, colls, spans, True

    elif strategy == "Seg20_OptColl":
        colls = list(opt_sector_colls)
        for s_idx, _, _, cps in sectors:
            c = colls[s_idx]
            for g in cps:
                cp_list.append((g, c, s_idx))
        return cp_list, colls, sector_spans, False

    else:
        raise ValueError(f"Unknown strategy: {strategy}")


def _assemble_csc(col_rows: List[np.ndarray], col_vals: List[np.ndarray], n_rows: int) -> sparse.csc_matrix:
    """Fast assembly of sparse CSC matrix from lists of per-column row indices and values."""
    n_cols = len(col_rows)
    indptr = np.zeros(n_cols + 1, dtype=np.int64)
    for c in range(n_cols):
        indptr[c + 1] = indptr[c] + len(col_rows[c])
    indices = np.concatenate(col_rows) if n_cols > 0 else np.array([], dtype=np.int32)
    data = np.concatenate(col_vals) if n_cols > 0 else np.array([], dtype=np.float32)
    return sparse.csc_matrix((data, indices, indptr), shape=(n_rows, n_cols), dtype=np.float32)


def optimize_vmat_plan(
    case: PatientCase,
    strategy: str,
    opt_sector_colls: List[float],
    body_depths_cache: Dict[float, np.ndarray],
) -> PlanResult:
    """
    Build sparse Millennium 120 leaf-row dose influence matrix, optimize segment weights
    via bounded L-BFGS-B, normalize to PTV D95% = 100% Rx, and compute clinical DVH
    and TrueBeam delivery metrics.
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
    oar_b: Dict[str, np.ndarray] = {
        name: mask.ravel()[body_flat] for name, mask in case.oars.items()
    }
    any_oar_b = np.zeros(n_body, dtype=bool)
    for m in oar_b.values():
        any_oar_b |= m

    ring_inner_b = (~ptv_b) & (~any_oar_b) & (dist_body >= 3.0) & (dist_body <= 18.0)
    ring_outer_b = (~ptv_b) & (~any_oar_b) & (dist_body > 18.0)

    # Subsample distant normal tissue for optimization speed (100% of PTV, OARs, inner ring)
    rng = np.random.default_rng(42)
    outer_idx = np.flatnonzero(ring_outer_b)
    outer_keep = np.zeros(n_body, dtype=bool)
    if len(outer_idx) > 0:
        sub = rng.choice(outer_idx, size=max(1, len(outer_idx) // 5), replace=False)
        outer_keep[sub] = True

    opt_mask = ptv_b | any_oar_b | ring_inner_b | outer_keep
    opt_idx = np.flatnonzero(opt_mask)
    n_opt = len(opt_idx)

    ptv_loc = ptv_b[opt_idx]
    oar_loc = {name: m[opt_idx] for name, m in oar_b.items()}
    ring_in_loc = ring_inner_b[opt_idx]
    ring_out_loc = outer_keep[opt_idx]
    ring_cap = (0.85 * np.exp(-(dist_body[opt_idx] - 3.0) / 14.0)).astype(np.float64)

    cp_list, sector_colls, sector_spans, is_two_arc = build_control_point_schedule(
        strategy, opt_sector_colls
    )

    all_col_rows: List[np.ndarray] = []
    all_col_vals: List[np.ndarray] = []
    all_metas: List[LeafSegmentMeta] = []
    cp_areas: Dict[Tuple[float, float, int], float] = {}
    cp_spans: Dict[Tuple[float, float, int], float] = {}

    for g_deg, c_deg, sec_idx in cp_list:
        c_rows, c_vals, metas, j_area, m_span = build_control_point_sparse_columns(
            body_pts=body_pts,
            depth_body=body_depths_cache[g_deg],
            ptv_xyz=ptv_xyz,
            gantry_deg=g_deg,
            coll_deg=c_deg,
            sector_idx=sec_idx,
            seg_width_mm=12.0,
        )
        all_col_rows.extend(c_rows)
        all_col_vals.extend(c_vals)
        all_metas.extend(metas)
        cp_areas[(g_deg, c_deg, sec_idx)] = j_area
        cp_spans[(g_deg, c_deg, sec_idx)] = m_span

    D_full = _assemble_csc(all_col_rows, all_col_vals, n_body)
    D_opt_csr = D_full[opt_idx, :].tocsr()
    D_opt_T = D_opt_csr.T.tocsr()
    n_seg = D_full.shape[1]

    n_ptv = max(int(np.sum(ptv_loc)), 1)
    n_rin = max(int(np.sum(ring_in_loc)), 1)
    n_rout = max(int(np.sum(ring_out_loc)), 1)

    oar_specs = []
    for name, m in oar_loc.items():
        cnt = int(np.sum(m))
        if cnt == 0:
            continue
        ow = float(case.oar_weights[name])
        otype = case.oar_types[name]
        lim_rel = float(case.oar_limits_gy[name]) / case.rx_gy
        oar_specs.append((name, m, cnt, ow, otype, lim_rel))

    def loss_and_grad(w: np.ndarray) -> Tuple[float, np.ndarray]:
        d = D_opt_csr.dot(w)
        g_d = np.zeros(n_opt, dtype=np.float64)
        loss = 0.0

        # 1. PTV coverage (1.015) & homogeneity (1.045)
        d_ptv = d[ptv_loc]
        under = np.maximum(0.0, 1.015 - d_ptv)
        over = np.maximum(0.0, d_ptv - 1.045)
        c_under = 280.0 / n_ptv
        c_over = 200.0 / n_ptv
        loss += c_under * float(np.sum(under * under)) + c_over * float(np.sum(over * over))
        g_d[ptv_loc] += -2.0 * c_under * under + 2.0 * c_over * over

        # 2. OAR sparing (serial max + parallel mean/shoulder)
        for _, m, cnt, ow, otype, lim_rel in oar_specs:
            d_o = d[m]
            if otype == "serial":
                thresh = 0.18 * lim_rel
                exc = np.maximum(0.0, d_o - thresh)
                c_s = (12.0 * ow) / cnt
                hot = np.maximum(0.0, d_o - 0.45 * lim_rel)
                c_hot = (55.0 * ow) / cnt
                loss += c_s * float(np.sum(exc * exc)) + c_hot * float(np.sum(hot * hot))
                g_d[m] += 2.0 * c_s * exc + 2.0 * c_hot * hot
            else:
                c_m = (7.0 * ow) / cnt
                sh = np.maximum(0.0, d_o - 0.38)
                c_sh = (16.0 * ow) / cnt
                loss += c_m * float(np.sum(d_o * d_o)) + c_sh * float(np.sum(sh * sh))
                g_d[m] += 2.0 * c_m * d_o + 2.0 * c_sh * sh

        # 3. Inner conformity ring (3-18 mm outside PTV)
        d_rin = d[ring_in_loc]
        exc_rin = np.maximum(0.0, d_rin - ring_cap[ring_in_loc])
        c_rin = 30.0 / n_rin
        loss += c_rin * float(np.sum(exc_rin * exc_rin))
        g_d[ring_in_loc] += 2.0 * c_rin * exc_rin

        # 4. Outer normal tissue low-dose spill (>18 mm outside PTV)
        d_rout = d[ring_out_loc]
        exc_rout = np.maximum(0.0, d_rout - 0.22)
        c_rout = 12.0 / n_rout
        loss += c_rout * float(np.sum(exc_rout * exc_rout))
        g_d[ring_out_loc] += 2.0 * c_rout * exc_rout

        # 5. Mild fluence smoothness / MU regularization
        reg_l2 = 0.002 / n_seg
        loss += reg_l2 * float(np.sum(w * w))
        grad_w = D_opt_T.dot(g_d) + 2.0 * reg_l2 * w
        return loss, grad_w

    w0 = np.full(n_seg, 0.05, dtype=np.float64)
    res = minimize(
        loss_and_grad,
        w0,
        method="L-BFGS-B",
        jac=True,
        bounds=[(0.0, None)] * n_seg,
        options={"maxiter": 160, "ftol": 1e-8},
    )
    w_opt = np.maximum(res.x, 0.0)

    # Full 3D dose reconstruction on 100% of body voxels
    dose_body = D_full.dot(w_opt)

    # Clinical normalization: PTV D95% == 100% Rx
    ptv_doses_raw = dose_body[ptv_b]
    d95_raw = float(np.percentile(ptv_doses_raw, 5.0))
    scale = case.rx_gy / max(d95_raw, 1e-6)
    dose_body_gy = dose_body * scale
    w_gy = w_opt * scale

    dose_3d = np.zeros(case.grid_shape, dtype=np.float32)
    dose_3d.ravel()[body_flat] = dose_body_gy.astype(np.float32)

    # Compute physical per-sector Monitor Units via Bortfeld sliding-window positive-variation theorem
    # Group segments by (cp_key, row_idx) ordered by x_left
    cp_row_segs: Dict[Tuple[float, float, int], Dict[int, List[Tuple[float, float, float]]]] = defaultdict(lambda: defaultdict(list))
    for meta, wg in zip(all_metas, w_gy):
        cp_key = (meta.gantry_deg, meta.coll_deg, meta.sector_idx)
        cp_row_segs[cp_key][meta.row_idx].append((meta.x_left, meta.x_right, float(wg)))

    n_sec_total = len(sector_spans)
    sector_mus_per_fx = [0.0] * n_sec_total
    mu_total_acc = 0.0
    area_wsum = 0.0
    span_wsum = 0.0
    dose_per_fx_ratio = 1.0 / case.fractions

    for cp_key, rows_dict in cp_row_segs.items():
        g_deg, c_deg, sec_idx = cp_key
        max_row_fluence = 0.0
        for r_idx, seg_list in rows_dict.items():
            seg_list.sort(key=lambda t: t[0])
            # Total positive variation along leaf travel X (insert 0 for island-blocking gaps > 3 mm)
            prev_f = 0.0
            prev_xr = None
            row_tv = 0.0
            for xl, xr, f_val in seg_list:
                if prev_xr is not None and (xl - prev_xr) > 3.0:
                    # Disjoint island gap -> leaves close across OAR, fluence drops to 0
                    prev_f = 0.0
                if f_val > prev_f:
                    row_tv += (f_val - prev_f)
                prev_f = f_val
                prev_xr = xr
            if row_tv > max_row_fluence:
                max_row_fluence = row_tv

        area = cp_areas.get(cp_key, 50.0)
        span = cp_spans.get(cp_key, 60.0)
        of = _output_factor_6mv(area)
        # Convert max row fluence (Gy at dmax) to MU per fraction
        cp_mu_fx = (max_row_fluence * dose_per_fx_ratio * 100.0) / of
        sector_mus_per_fx[sec_idx] += cp_mu_fx
        mu_total_acc += cp_mu_fx
        area_wsum += cp_mu_fx * area
        span_wsum += cp_mu_fx * span

    mean_area = area_wsum / max(mu_total_acc, 1e-6)
    mean_span = span_wsum / max(mu_total_acc, 1e-6)

    delivery = estimate_truebeam_delivery(
        strategy=strategy,
        sector_coll_angles=sector_colls,
        sector_spans_deg=sector_spans,
        sector_mus_per_fx=sector_mus_per_fx,
        mean_aperture_area_cm2=mean_area,
        mean_leaf_span_mm=mean_span,
        is_two_arc=is_two_arc,
    )

    # Clinical PTV & OAR DVH metrics
    ptv_d = dose_body_gy[ptv_b]
    d98 = float(np.percentile(ptv_d, 2.0))
    d95 = float(np.percentile(ptv_d, 5.0))
    d50 = float(np.percentile(ptv_d, 50.0))
    d2 = float(np.percentile(ptv_d, 98.0))
    hi = (d2 - d98) / max(d50, 1e-6)

    tv = float(np.sum(ptv_b))
    piv = float(np.sum(dose_body_gy >= case.rx_gy))
    tv_piv = float(np.sum(ptv_b & (dose_body_gy >= case.rx_gy)))
    ci_paddick = (tv_piv * tv_piv) / max(tv * piv, 1e-6)
    v50 = float(np.sum(dose_body_gy >= 0.5 * case.rx_gy))
    gi = v50 / max(piv, 1e-6)
    nt_mean_gy = float(np.mean(dose_body_gy[~ptv_b]))

    ptv_metrics = {
        "D98_Gy": d98,
        "D95_Gy": d95,
        "D50_Gy": d50,
        "D2_Gy": d2,
        "HI": hi,
        "CI_Paddick": ci_paddick,
        "GI": gi,
        "Body_NT_Dmean_Gy": nt_mean_gy,
    }

    oar_metrics: Dict[str, Dict[str, float]] = {}
    vox_cc = case.voxel_vol_cc
    n_2cc = max(1, int(round(2.0 / vox_cc)))
    n_003cc = max(1, int(round(0.03 / vox_cc)))

    for name, m in oar_b.items():
        do = dose_body_gy[m]
        if len(do) == 0:
            continue
        do_sorted = np.sort(do)[::-1]
        dmax = float(do_sorted[min(n_003cc - 1, len(do_sorted) - 1)])
        d2cc = float(do_sorted[min(n_2cc - 1, len(do_sorted) - 1)])
        dmean = float(np.mean(do))
        entry = {
            "Dmean_Gy": dmean,
            "Dmax_Gy": dmax,
            "D2cc_Gy": d2cc,
        }
        if case.site == "Prostate":
            entry["V50Gy_pct"] = float(100.0 * np.mean(do >= 50.0))
            entry["V65Gy_pct"] = float(100.0 * np.mean(do >= 65.0))
            entry["V70Gy_pct"] = float(100.0 * np.mean(do >= 70.0))
        else:
            entry["V26Gy_pct"] = float(100.0 * np.mean(do >= 26.0))
            entry["V30Gy_pct"] = float(100.0 * np.mean(do >= 30.0))
        oar_metrics[name] = entry

    return PlanResult(
        case_name=case.name,
        site=case.site,
        strategy=strategy,
        rx_gy=case.rx_gy,
        dose_3d_gy=dose_3d,
        ptv_metrics=ptv_metrics,
        oar_metrics=oar_metrics,
        delivery=delivery,
        sector_coll_angles=sector_colls[:18],
    )
