"""
Varian TrueBeam 6 MV Millennium 120 MLC Physics & Sparse 3D Dose Engine
=======================================================================
Models:
- TrueBeam Millennium 120 MLC at 1000 mm SAD:
    * 60 leaf pairs along BEV Y-axis (-200 mm to +200 mm)
    * Central 40 leaf pairs: 5.0 mm width (y in [-100, +100] mm)
    * Outer 20 leaf pairs: 10.0 mm width (y in [-200, -100] and [+100, +200] mm)
- IEC 61217 gantry (theta_g) and collimator (theta_c) beam geometry
- Per-leaf-row sliding-window VMAT segment model capturing:
    * Exact 5 mm / 10 mm leaf-width discretization along BEV Y (stair-stepping)
    * Continuous leaf-end positioning along BEV X (sub-mm OAR boundary conformity)
    * Exact island-blocking transit & dual-pass MLC leakage when a single leaf pair
      must sweep across an intervening OAR between disjoint PTV islands
    * 1.8% MLC + interleaf transmission inside tracked jaws, 6 MV PDD & inverse-square
"""

from dataclasses import dataclass
from typing import Dict, List, Tuple
import numpy as np
from scipy.special import erf
from scipy import sparse

from phantoms import PatientCase

SAD_MM = 1000.0
MU_ATTEN_6MV = 0.0052       # mm^-1 effective 6 MV linear attenuation
MLC_TRANS = 0.018           # 1.8% average MLC + interleaf transmission (6 MV Millennium 120)
IB_TRANSIT_LEAK = 0.065     # 6.5% dynamic leaf-gap + leaf-sweep transit dose across island-blocked OAR gap
SIGMA_X_MM = 2.4            # leaf-end penumbra sigma (~4.0 mm 80-20% penumbra)
SIGMA_Y_MM = 2.2            # leaf-side penumbra sigma (~3.7 mm 80-20% penumbra)
PTV_MARGIN_MM = 4.5         # clinical BEV aperture margin around PTV


def build_millennium120_edges() -> np.ndarray:
    """61 leaf-boundary Y positions (mm at SAD=1000 mm) for Millennium 120 MLC (60 leaf pairs)."""
    outer_neg = np.linspace(-200.0, -100.0, 11)   # 10 pairs x 10 mm
    central = np.linspace(-100.0, 100.0, 41)      # 40 pairs x 5 mm
    outer_pos = np.linspace(100.0, 200.0, 11)     # 10 pairs x 10 mm
    return np.concatenate([outer_neg[:-1], central[:-1], outer_pos])


LEAF_EDGES_MM = build_millennium120_edges()       # shape (61,)
LEAF_CENTERS_MM = 0.5 * (LEAF_EDGES_MM[:-1] + LEAF_EDGES_MM[1:])  # shape (60,)
LEAF_WIDTHS_MM = LEAF_EDGES_MM[1:] - LEAF_EDGES_MM[:-1]           # shape (60,)


def get_sector_definitions() -> List[Tuple[int, float, float, List[float]]]:
    """
    Splits a standard clinical TrueBeam 358 deg full VMAT arc (181 deg -> 179 deg CW)
    into 18 contiguous sub-arcs: 17 sectors of 20 deg + 1 final sector of 18 deg.

    Returns list of (sector_idx, start_deg, stop_deg, control_point_angles_deg).
    Uses 2 equally spaced control points per 20 deg sector (36 gantry angles total,
    10 deg spacing — standard fluence-map VMAT optimization grid).
    """
    sectors = []
    unwrapped = 181.0
    for s in range(18):
        span = 20.0 if s < 17 else 18.0
        u_start = unwrapped
        u_stop = unwrapped + span
        cps_unwrapped = np.linspace(u_start + span * 0.25, u_stop - span * 0.25, 2)
        cps_deg = [float(a % 360.0) for a in cps_unwrapped]
        sectors.append((s, float(u_start % 360.0), float(u_stop % 360.0), cps_deg))
        unwrapped = u_stop
    return sectors


def bev_basis(gantry_deg: float, coll_deg: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute IEC 61217 beam-eye-view orthonormal basis (u, v, b):
        b: unit vector from source toward isocenter
        u: MLC leaf-travel direction (BEV X)
        v: MLC leaf-stacking direction (BEV Y)
    """
    tg = np.deg2rad(gantry_deg)
    tc = np.deg2rad(coll_deg)
    b = np.array([-np.sin(tg), -np.cos(tg), 0.0], dtype=np.float64)
    u0 = np.array([np.cos(tg), -np.sin(tg), 0.0], dtype=np.float64)
    v0 = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    u = np.cos(tc) * u0 + np.sin(tc) * v0
    v = -np.sin(tc) * u0 + np.cos(tc) * v0
    return u, v, b


def project_points_bev(
    pts_xyz: np.ndarray, gantry_deg: float, coll_deg: float
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Project 3D points (N, 3) in mm onto BEV at isocenter plane (SAD = 1000 mm).
    Returns (x_bev, y_bev, s_along_beam).
    """
    u, v, b = bev_basis(gantry_deg, coll_deg)
    s = pts_xyz @ b
    mag = SAD_MM / np.maximum(SAD_MM + s, 200.0)
    x_bev = (pts_xyz @ u) * mag
    y_bev = (pts_xyz @ v) * mag
    return x_bev, y_bev, s


def precompute_body_depths(case: PatientCase, gantry_angles: List[float]) -> Dict[float, np.ndarray]:
    """
    Precompute 6 MV radiological depth attenuation * inverse-square factor
    for all body voxels at each unique gantry angle.
    """
    x, y, z = case.coords_mm
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    body_idx = np.flatnonzero(case.body)
    pts = np.column_stack([X.ravel()[body_idx], Y.ravel()[body_idx], Z.ravel()[body_idx]])

    depths: Dict[float, np.ndarray] = {}
    for g in gantry_angles:
        u0, v0, b = bev_basis(g, 0.0)
        s = pts @ b
        u_coord = pts @ u0
        v_coord = pts @ v0
        ub = np.round(u_coord / 4.0).astype(np.int32)
        vb = np.round(v_coord / 4.0).astype(np.int32)
        u_min, v_min = ub.min(), vb.min()
        nu = ub.max() - u_min + 1
        nv = vb.max() - v_min + 1
        ray_id = (ub - u_min) * nv + (vb - v_min)
        s_entry = np.full(nu * nv, np.inf, dtype=np.float64)
        np.minimum.at(s_entry, ray_id, s)
        d_mm = np.maximum(s - s_entry[ray_id], 0.0)

        buildup = 1.0 - 0.55 * np.exp(-d_mm / 5.0)
        atten = np.exp(-MU_ATTEN_6MV * np.maximum(d_mm - 15.0, 0.0))
        inv_sq = (SAD_MM / (SAD_MM + s)) ** 2
        depths[g] = (buildup * atten * inv_sq).astype(np.float32)

    return depths


def _row_intervals_from_mask(
    x_pts: np.ndarray, row_idx: np.ndarray, n_rows: int = 60, gap_thresh_mm: float = 5.5
) -> List[List[Tuple[float, float]]]:
    """
    For each MLC leaf row, compute contiguous occupied X-intervals from projected points.
    Points separated by > gap_thresh_mm are split into distinct islands.
    """
    intervals: List[List[Tuple[float, float]]] = [[] for _ in range(n_rows)]
    order = np.argsort(row_idx, kind="mergesort")
    r_sorted = row_idx[order]
    x_sorted = x_pts[order]
    unique_rows, starts, counts = np.unique(r_sorted, return_index=True, return_counts=True)
    for r, st, cnt in zip(unique_rows, starts, counts):
        if r < 0 or r >= n_rows:
            continue
        xs = np.sort(x_sorted[st:st + cnt])
        if len(xs) == 0:
            continue
        breaks = np.where(np.diff(xs) > gap_thresh_mm)[0]
        seg_starts = np.concatenate([[0], breaks + 1])
        seg_ends = np.concatenate([breaks, [len(xs) - 1]])
        row_segs = [(float(xs[a] - 1.5), float(xs[b] + 1.5)) for a, b in zip(seg_starts, seg_ends)]
        intervals[int(r)] = row_segs
    return intervals


@dataclass
class LeafSegmentMeta:
    gantry_deg: float
    coll_deg: float
    sector_idx: int
    row_idx: int
    x_left: float
    x_right: float
    is_island_blocked_row: bool
    ib_gap_left: float
    ib_gap_right: float
    leaf_width_mm: float


def build_control_point_sparse_columns(
    body_pts: np.ndarray,
    depth_body: np.ndarray,
    ptv_xyz: np.ndarray,
    gantry_deg: float,
    coll_deg: float,
    sector_idx: int,
    seg_width_mm: float = 12.0,
) -> Tuple[List[np.ndarray], List[np.ndarray], List[LeafSegmentMeta], float, float]:
    """
    Build sparse dose-influence columns for all deliverable Millennium 120 per-leaf-row
    sliding-window X-segments at (gantry_deg, coll_deg).

    Physics captured:
      - Exact 5.0 mm (central) / 10.0 mm (outer) leaf-width Y discretization
      - 12.0 mm leaf-travel X modulation resolution with realistic leaf-end & lateral penumbra
      - Exact island-blocking transit & dynamic leaf-gap leakage across any non-PTV gap
        between disjoint PTV islands in the same leaf row
      - 1.8% MLC transmission across the tracked jaw opening in that leaf row

    Returns (col_rows_list, col_vals_list, seg_meta_list, jaw_area_cm2, mean_leaf_span_mm).
    """
    x_ptv, y_ptv, _ = project_points_bev(ptv_xyz, gantry_deg, coll_deg)
    r_ptv = np.searchsorted(LEAF_EDGES_MM, y_ptv) - 1
    ptv_rows = _row_intervals_from_mask(x_ptv, r_ptv, gap_thresh_mm=6.0)

    # Project body voxels once for this (gantry, coll)
    xb, yb, _ = project_points_bev(body_pts, gantry_deg, coll_deg)
    inv_sx = 1.0 / (np.sqrt(2.0) * SIGMA_X_MM)
    inv_sy = 1.0 / (np.sqrt(2.0) * SIGMA_Y_MM)

    col_rows: List[np.ndarray] = []
    col_vals: List[np.ndarray] = []
    metas: List[LeafSegmentMeta] = []

    active_rows = [j for j in range(60) if len(ptv_rows[j]) > 0]
    if not active_rows:
        return col_rows, col_vals, metas, 0.0, 0.0

    # Overall tracked jaw envelope for this control point
    x_jaw_min = min(ptv_rows[j][0][0] for j in active_rows) - PTV_MARGIN_MM
    x_jaw_max = max(ptv_rows[j][-1][1] for j in active_rows) + PTV_MARGIN_MM
    y_jaw_min = float(LEAF_EDGES_MM[active_rows[0]])
    y_jaw_max = float(LEAF_EDGES_MM[active_rows[-1] + 1])
    jaw_area_cm2 = ((x_jaw_max - x_jaw_min) * (y_jaw_max - y_jaw_min)) / 100.0
    leaf_spans = [ptv_rows[j][-1][1] - ptv_rows[j][0][0] + 2.0 * PTV_MARGIN_MM for j in active_rows]
    mean_leaf_span = float(np.mean(leaf_spans))

    pad_y = 8.0
    pad_x = 10.0

    for j in active_rows:
        psegs = ptv_rows[j]
        y_lo = float(LEAF_EDGES_MM[j])
        y_hi = float(LEAF_EDGES_MM[j + 1])
        lw = float(LEAF_WIDTHS_MM[j])

        # Select body voxels within leaf row Y band + lateral penumbra pad, and within row X jaw
        row_x_min = psegs[0][0] - PTV_MARGIN_MM
        row_x_max = psegs[-1][1] + PTV_MARGIN_MM
        in_band = (
            (yb >= y_lo - pad_y) & (yb <= y_hi + pad_y)
            & (xb >= row_x_min - pad_x) & (xb <= row_x_max + pad_x)
        )
        idx_band = np.flatnonzero(in_band)
        if len(idx_band) == 0:
            continue

        xb_b = xb[idx_band]
        yb_b = yb[idx_band]
        dep_b = depth_body[idx_band]

        # Lateral leaf-row Y profile (exact Millennium 120 5 mm / 10 mm leaf width)
        py = 0.5 * (erf((yb_b - y_lo) * inv_sy) - erf((yb_b - y_hi) * inv_sy))
        py = np.clip(py, 0.0, 1.0)

        # Row-wide jaw transmission envelope (1.8% MLC leakage under closed leaves in this row)
        jaw_rx = 0.5 * (erf((xb_b - row_x_min) * inv_sx) - erf((xb_b - row_x_max) * inv_sx))
        jaw_rx = np.clip(jaw_rx, 0.0, 1.0)

        # Check if this leaf row has island blocking (2+ disjoint PTV segments)
        has_ib = len(psegs) > 1
        ib_gap_profile = np.zeros_like(xb_b)
        gap_l, gap_r = 0.0, 0.0
        if has_ib:
            gap_l = psegs[0][1]
            gap_r = psegs[-1][0]
            for k in range(len(psegs) - 1):
                ga, gb = psegs[k][1], psegs[k + 1][0]
                if gb > ga:
                    gp = 0.5 * (erf((xb_b - ga) * inv_sx) - erf((xb_b - gb) * inv_sx))
                    ib_gap_profile = np.maximum(ib_gap_profile, np.clip(gp, 0.0, 1.0))

        # Partition each PTV island in row j into deliverable leaf-travel sub-segments
        for island_idx, (ia, ib) in enumerate(psegs):
            xa = ia - (PTV_MARGIN_MM if island_idx == 0 else 1.5)
            xb_end = ib + (PTV_MARGIN_MM if island_idx == len(psegs) - 1 else 1.5)
            length = max(xb_end - xa, 1.0)
            n_sub = max(1, int(np.ceil(length / seg_width_mm)))
            edges = np.linspace(xa, xb_end, n_sub + 1)

            for s_i in range(n_sub):
                xl, xr = float(edges[s_i]), float(edges[s_i + 1])
                px = 0.5 * (erf((xb_b - xl) * inv_sx) - erf((xb_b - xr) * inv_sx))
                px = np.clip(px, 0.0, 1.0)

                # Open segment + MLC transmission under closed leaves in this row
                # + dynamic leaf-sweep transit leakage across island-blocking OAR gap
                fl = py * (
                    px
                    + MLC_TRANS * np.maximum(jaw_rx - px, 0.0)
                    + (IB_TRANSIT_LEAK * ib_gap_profile if has_ib else 0.0)
                )
                d_val = (fl * dep_b).astype(np.float32)
                keep = d_val > 1e-4
                if np.any(keep):
                    col_rows.append(idx_band[keep].astype(np.int32))
                    col_vals.append(d_val[keep])
                    metas.append(LeafSegmentMeta(
                        gantry_deg=gantry_deg,
                        coll_deg=coll_deg,
                        sector_idx=sector_idx,
                        row_idx=j,
                        x_left=xl,
                        x_right=xr,
                        is_island_blocked_row=has_ib,
                        ib_gap_left=gap_l,
                        ib_gap_right=gap_r,
                        leaf_width_mm=lw,
                    ))

    return col_rows, col_vals, metas, jaw_area_cm2, mean_leaf_span
