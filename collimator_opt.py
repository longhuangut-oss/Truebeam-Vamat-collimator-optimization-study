"""
Automated Anatomy-Driven Collimator Angle Optimization for 20-Degree Segmented VMAT
===================================================================================
For a standard 358 deg TrueBeam full VMAT arc (181 deg -> 179 deg CW) divided into
18 contiguous sub-arcs (17 x 20 deg + 1 x 18 deg), evaluates candidate collimator
angles (0..175 deg in 5 deg steps) using the exact Millennium 120 MLC leaf-row
projection in Beam's-Eye View (BEV):
  1. Weighted OAR Island-Blocking Area (OAR trapped between disjoint PTV islands in a leaf row)
  2. Total Weighted OAR Exposure inside minimal conformal single-opening MLC aperture
  3. Non-PTV Island-Blocking Gap Area between disjoint PTV segments
  4. Normalized Jaw Bounding-Box Area (leaf travel & leakage compactness)

Globally solves the 18-sector collimator trajectory via Dynamic Programming (Viterbi)
with a small angular slew regularization, then maps to TrueBeam deliverable angles.
"""

from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np

from phantoms import PatientCase
from mlc_physics import (
    LEAF_EDGES_MM,
    LEAF_WIDTHS_MM,
    PTV_MARGIN_MM,
    get_sector_definitions,
    project_points_bev,
    _row_intervals_from_mask,
)

CANDIDATE_COLL_ANGLES = np.arange(0.0, 180.0, 5.0)  # 36 unique orientations (0..175 deg)


@dataclass
class SectorScore:
    sector_idx: int
    start_deg: float
    stop_deg: float
    coll_deg: float
    total_cost: float
    oar_ib_ratio: float
    oar_exp_ratio: float
    gap_ib_ratio: float
    jaw_ratio: float


def _interval_overlap_len(a1: float, b1: float, a2: float, b2: float) -> float:
    return max(0.0, min(b1, b2) - max(a1, a2))


def evaluate_bev_collimator_cost(
    ptv_xyz: np.ndarray,
    oar_xyz_dict: Dict[str, np.ndarray],
    oar_weights: Dict[str, float],
    gantry_deg: float,
    coll_deg: float,
) -> Tuple[float, float, float, float, float]:
    """
    Evaluate Millennium 120 BEV anatomy cost at a single (gantry_deg, coll_deg).
    Returns (total_cost, oar_ib_ratio, oar_exp_ratio, gap_ib_ratio, jaw_ratio).
    """
    x_ptv, y_ptv, _ = project_points_bev(ptv_xyz, gantry_deg, coll_deg)
    r_ptv = np.searchsorted(LEAF_EDGES_MM, y_ptv) - 1
    ptv_rows = _row_intervals_from_mask(x_ptv, r_ptv, gap_thresh_mm=5.5)

    # Pre-project OARs
    oar_rows_map: Dict[str, List[List[Tuple[float, float]]]] = {}
    for name, pts in oar_xyz_dict.items():
        if len(pts) == 0:
            continue
        xo, yo, _ = project_points_bev(pts, gantry_deg, coll_deg)
        ro = np.searchsorted(LEAF_EDGES_MM, yo) - 1
        oar_rows_map[name] = _row_intervals_from_mask(xo, ro, gap_thresh_mm=5.5)

    ptv_area = 0.0
    gap_ib_area = 0.0
    oar_ib_area = 0.0
    oar_exp_area = 0.0

    x_min_all, x_max_all = np.inf, -np.inf
    active_rows = []

    for j in range(60):
        psegs = ptv_rows[j]
        if not psegs:
            continue
        lw = float(LEAF_WIDTHS_MM[j])
        active_rows.append(j)
        pmin = psegs[0][0] - PTV_MARGIN_MM
        pmax = psegs[-1][1] + PTV_MARGIN_MM
        x_min_all = min(x_min_all, pmin)
        x_max_all = max(x_max_all, pmax)

        # True PTV projected length in this leaf row
        ptv_len = sum(b - a for a, b in psegs)
        ptv_area += ptv_len * lw

        # Disjoint PTV islands -> gaps between consecutive PTV segments
        gaps = []
        if len(psegs) > 1:
            for k in range(len(psegs) - 1):
                ga, gb = psegs[k][1], psegs[k + 1][0]
                if gb > ga:
                    gaps.append((ga, gb))
                    gap_ib_area += (gb - ga) * lw

        # OAR exposure inside conformal [pmin, pmax] and inside island-blocking gaps
        for name, orows in oar_rows_map.items():
            osegs = orows[j]
            if not osegs:
                continue
            w = float(oar_weights.get(name, 1.0))
            for oa, ob in osegs:
                ov_conf = _interval_overlap_len(pmin, pmax, oa, ob)
                if ov_conf > 0.0:
                    oar_exp_area += w * ov_conf * lw
                for ga, gb in gaps:
                    ov_gap = _interval_overlap_len(ga, gb, oa, ob)
                    if ov_gap > 0.0:
                        oar_ib_area += w * ov_gap * lw

    if ptv_area <= 1e-6 or not active_rows:
        return 0.0, 0.0, 0.0, 0.0, 1.0

    y_span = float(LEAF_EDGES_MM[active_rows[-1] + 1] - LEAF_EDGES_MM[active_rows[0]])
    x_span = max(float(x_max_all - x_min_all), 1.0)
    jaw_area = x_span * y_span

    oar_ib_ratio = oar_ib_area / ptv_area
    oar_exp_ratio = oar_exp_area / ptv_area
    gap_ib_ratio = gap_ib_area / ptv_area
    jaw_ratio = jaw_area / ptv_area

    total_cost = (
        3.5 * oar_ib_ratio
        + 1.4 * oar_exp_ratio
        + 1.2 * gap_ib_ratio
        + 0.15 * jaw_ratio
    )
    return total_cost, oar_ib_ratio, oar_exp_ratio, gap_ib_ratio, jaw_ratio


def _slew_mod180(a: float, b: float) -> float:
    """Shortest angular distance between collimator orientations a and b (mod 180 deg)."""
    diff = abs((a - b) % 180.0)
    return min(diff, 180.0 - diff)


def map_to_truebeam_collimator_sequence(angles_mod180: List[float]) -> List[float]:
    """
    Convert a sequence of orientations in [0, 180) to continuous TrueBeam IEC 61217
    deliverable collimator angles in [0, 175] U [185, 360) minimizing slew between
    consecutive 20-deg sectors (exploiting theta_c == theta_c + 180 deg MLC symmetry).
    """
    seq = []
    prev = angles_mod180[0] % 360.0
    seq.append(prev)
    for a in angles_mod180[1:]:
        # Two equivalent physical angles: a and (a + 180) % 360
        cands = [a % 360.0, (a + 180.0) % 360.0]
        # Filter out forbidden deadzone (175, 185) on Varian TrueBeam
        valid = [c for c in cands if not (175.0 < c < 185.0)]
        if not valid:
            valid = [a % 360.0]
        # Pick candidate closest to previous angle (avoiding crossing 180 deg deadzone)
        def _tb_dist(c1: float, c2: float) -> float:
            # Convert [0..175] -> [0..+175], [185..360) -> [-175..0)
            s1 = c1 if c1 <= 180.0 else c1 - 360.0
            s2 = c2 if c2 <= 180.0 else c2 - 360.0
            return abs(s1 - s2)
        best = min(valid, key=lambda c: _tb_dist(prev, c))
        seq.append(best)
        prev = best
    return seq


def optimize_sector_collimators(
    case: PatientCase,
    slew_penalty: float = 0.04,
) -> Tuple[List[float], List[SectorScore], np.ndarray]:
    """
    Optimize collimator angles across all 18 sectors (181->179 deg, 20 deg each)
    for a given PatientCase.

    Returns:
        tb_angles: List of 18 TrueBeam deliverable collimator angles (deg)
        sector_scores: List of 18 SectorScore diagnostics at optimal angles
        cost_matrix: (18, 36) matrix of anatomy costs over (sector, candidate_angle)
    """
    x, y, z = case.coords_mm
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    ptv_xyz = np.column_stack([X[case.ptv], Y[case.ptv], Z[case.ptv]])
    if len(ptv_xyz) > 1200:
        ptv_xyz = ptv_xyz[::max(1, len(ptv_xyz) // 1200)]
    oar_xyz_dict = {}
    for name, mask in case.oars.items():
        pts = np.column_stack([X[mask], Y[mask], Z[mask]])
        if len(pts) > 1000:
            pts = pts[::max(1, len(pts) // 1000)]
        oar_xyz_dict[name] = pts

    sectors = get_sector_definitions()
    n_sec = len(sectors)
    n_ang = len(CANDIDATE_COLL_ANGLES)

    cost_mat = np.zeros((n_sec, n_ang), dtype=np.float64)
    detail_mat = np.zeros((n_sec, n_ang, 4), dtype=np.float64)

    for s_idx, start_d, stop_d, cps in sectors:
        # Evaluate at all representative control points in this 20 deg sector
        rep_cps = cps
        for a_idx, c_deg in enumerate(CANDIDATE_COLL_ANGLES):
            tot_list, ib_list, exp_list, gap_list, jaw_list = [], [], [], [], []
            for g_deg in rep_cps:
                tot, oar_ib, oar_exp, gap_ib, jaw_r = evaluate_bev_collimator_cost(
                    ptv_xyz, oar_xyz_dict, case.oar_weights, g_deg, float(c_deg)
                )
                tot_list.append(tot)
                ib_list.append(oar_ib)
                exp_list.append(oar_exp)
                gap_list.append(gap_ib)
                jaw_list.append(jaw_r)
            cost_mat[s_idx, a_idx] = float(np.mean(tot_list))
            detail_mat[s_idx, a_idx] = [
                float(np.mean(ib_list)),
                float(np.mean(exp_list)),
                float(np.mean(gap_list)),
                float(np.mean(jaw_list)),
            ]

    # Dynamic Programming (Viterbi) across the 18 sectors
    dp = np.zeros((n_sec, n_ang), dtype=np.float64)
    parent = np.zeros((n_sec, n_ang), dtype=np.int32)
    dp[0] = cost_mat[0]

    slew_mat = np.zeros((n_ang, n_ang), dtype=np.float64)
    for i in range(n_ang):
        for j in range(n_ang):
            slew_mat[i, j] = slew_penalty * (_slew_mod180(CANDIDATE_COLL_ANGLES[i], CANDIDATE_COLL_ANGLES[j]) / 90.0)

    for s in range(1, n_sec):
        # prev_total[i, j] = dp[s-1, i] + slew_mat[i, j]
        prev_total = dp[s - 1][:, None] + slew_mat
        best_prev = np.argmin(prev_total, axis=0)
        parent[s] = best_prev
        dp[s] = cost_mat[s] + prev_total[best_prev, np.arange(n_ang)]

    # Backtrack optimal path
    opt_idx = np.zeros(n_sec, dtype=np.int32)
    opt_idx[-1] = int(np.argmin(dp[-1]))
    for s in range(n_sec - 2, -1, -1):
        opt_idx[s] = parent[s + 1, opt_idx[s + 1]]

    angles_mod180 = [float(CANDIDATE_COLL_ANGLES[i]) for i in opt_idx]
    tb_angles = map_to_truebeam_collimator_sequence(angles_mod180)

    sector_scores = []
    for s_idx, start_d, stop_d, _ in sectors:
        ai = int(opt_idx[s_idx])
        sector_scores.append(SectorScore(
            sector_idx=s_idx,
            start_deg=start_d,
            stop_deg=stop_d,
            coll_deg=tb_angles[s_idx],
            total_cost=float(cost_mat[s_idx, ai]),
            oar_ib_ratio=float(detail_mat[s_idx, ai, 0]),
            oar_exp_ratio=float(detail_mat[s_idx, ai, 1]),
            gap_ib_ratio=float(detail_mat[s_idx, ai, 2]),
            jaw_ratio=float(detail_mat[s_idx, ai, 3]),
        ))

    return tb_angles, sector_scores, cost_mat


def evaluate_fixed_collimator_scores(
    cost_mat: np.ndarray, fixed_coll_deg: float
) -> float:
    """Return mean anatomy cost across all 18 sectors for a fixed collimator angle."""
    a_mod = fixed_coll_deg % 180.0
    idx = int(np.argmin(np.abs(CANDIDATE_COLL_ANGLES - a_mod)))
    return float(np.mean(cost_mat[:, idx]))
