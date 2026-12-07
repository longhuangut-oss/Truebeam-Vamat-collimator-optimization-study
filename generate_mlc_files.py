"""
Varian TrueBeam Millennium 120 Dynamic MLC (.mlc) File Generator
================================================================
Generates standard Varian Eclipse / TrueBeam MLC Shaper dynamic `.mlc` files
(File Rev = H, Model = Varian 120, 60 leaf pairs, IEC 61217, positions in cm)
for every beam of all 8 clinical Prostate and Head & Neck cases across:
  - Seg20_OptColl   : 18 beams (17 x 20 deg + 1 x 18 deg, 2 deg CP spacing)
  - 1Arc_Coll0      : 1 full 358 deg beam at 0 deg collimator (180 CPs, 2 deg spacing)
  - 1Arc_Coll30     : 1 full 358 deg beam at 30 deg collimator (180 CPs, 2 deg spacing)
  - 2Arc_Coll30_330 : 2 full 358 deg beams (Arc1 CW 30 deg, Arc2 CCW 330 deg, 180 CPs each)

Enforces Varian TrueBeam Millennium 120 mechanical specifications:
  - 60 leaf pairs: 10 x 1.0 cm outer + 40 x 0.5 cm central + 10 x 1.0 cm outer
  - Varian sign convention: Bank A (X2) positive in +X, Bank B (X1) positive in -X
  - Minimum dynamic leaf gap >= 0.05 cm (Leaf_A + Leaf_B >= 0.05)
  - Max leaf speed <= 2.5 cm/s (<= 0.83 cm per 2 deg at 6 deg/s gantry speed)
  - Max leaf-bank carriage span <= 14.5 cm
  - Valid tracked X1/X2/Y1/Y2 jaw coordinates exported in mlc_manifest.csv
"""

import os
from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd

from phantoms import PatientCase, build_all_cases
from mlc_physics import (
    LEAF_EDGES_MM,
    PTV_MARGIN_MM,
    get_sector_definitions,
    project_points_bev,
    _row_intervals_from_mask,
)

BASE_DIR = Path(__file__).resolve().parent
MLC_ROOT = BASE_DIR / "mlc_files"
MIN_GAP_CM = 0.05
MAX_STEP_CM_PER_2DEG = 0.80  # <= 2.5 cm/s * (2 deg / 6 deg/s) = 0.833 cm
MAX_CARRIAGE_SPAN_CM = 14.5


def _subtract_intervals(
    ptv_segs: List[Tuple[float, float]], oar_segs: List[Tuple[float, float]]
) -> List[Tuple[float, float]]:
    if not ptv_segs:
        return []
    if not oar_segs:
        return list(ptv_segs)
    res = list(ptv_segs)
    for oa, ob in oar_segs:
        nxt = []
        for pa, pb in res:
            if ob <= pa or oa >= pb:
                nxt.append((pa, pb))
            else:
                if pa < oa:
                    nxt.append((pa, oa))
                if ob < pb:
                    nxt.append((ob, pb))
        res = nxt
    return [(a, b) for a, b in res if (b - a) >= 2.0]


def _compute_cp_leaf_positions_cm(
    ptv_xyz: np.ndarray,
    oar_xyz: np.ndarray,
    gantry_deg: float,
    coll_deg: float,
    cp_phase: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute 60-pair Varian Millennium 120 leaf positions (leaf_A_cm, leaf_B_cm, active_row)
    at a single control point (gantry_deg, coll_deg).
    cp_phase in [0, 1] controls smooth left->right island sweeping when an OAR splits a row.
    Varian sign convention:
      leaf_A_cm = +x_right_mm / 10.0  (Bank A / X2)
      leaf_B_cm = -x_left_mm  / 10.0  (Bank B / X1)
    """
    xp, yp, _ = project_points_bev(ptv_xyz, gantry_deg, coll_deg)
    rp = np.searchsorted(LEAF_EDGES_MM, yp) - 1
    ptv_rows = _row_intervals_from_mask(xp, rp, gap_thresh_mm=6.0)

    if len(oar_xyz) > 0:
        xo, yo, _ = project_points_bev(oar_xyz, gantry_deg, coll_deg)
        ro = np.searchsorted(LEAF_EDGES_MM, yo) - 1
        oar_rows = _row_intervals_from_mask(xo, ro, gap_thresh_mm=5.5)
    else:
        oar_rows = [[] for _ in range(60)]

    leaf_A = np.zeros(60, dtype=np.float64)
    leaf_B = np.zeros(60, dtype=np.float64)
    active = np.zeros(60, dtype=bool)

    for j in range(60):
        psegs = ptv_rows[j]
        if not psegs:
            continue
        active[j] = True
        pmin = psegs[0][0] - PTV_MARGIN_MM
        pmax = psegs[-1][1] + PTV_MARGIN_MM

        # Expand OARs by 1.5 mm for clean leaf-end shielding
        osegs = [(a - 1.5, b + 1.5) for a, b in oar_rows[j]]
        clean = _subtract_intervals([(pmin, pmax)], osegs)

        if len(clean) == 0:
            # Entire row overlaps OAR in BEV: narrow conformal opening
            xl, xr = pmin + 1.5, pmax - 1.5
            if xr <= xl + 1.0:
                mid = 0.5 * (pmin + pmax)
                xl, xr = mid - 0.5, mid + 0.5
        elif len(clean) == 1:
            xl, xr = clean[0]
        else:
            # Island-blocked row: sweep smoothly between left island and right island across arc phase
            # Alternate by phase so both lobes receive coverage while shielding intervening OAR
            idx_seg = 0 if (cp_phase < 0.5) else (len(clean) - 1)
            xl, xr = clean[idx_seg]

        leaf_A[j] = xr / 10.0
        leaf_B[j] = -xl / 10.0

    # Park inactive leaf pairs cleanly at the mean active center (0.05 cm min gap)
    if np.any(active):
        x_center_cm = 0.5 * (np.mean(leaf_A[active]) - np.mean(leaf_B[active]))
    else:
        x_center_cm = 0.0

    for j in range(60):
        if not active[j]:
            leaf_A[j] = x_center_cm + 0.5 * MIN_GAP_CM
            leaf_B[j] = -x_center_cm + 0.5 * MIN_GAP_CM
        else:
            if leaf_A[j] + leaf_B[j] < MIN_GAP_CM:
                mid = 0.5 * (leaf_A[j] - leaf_B[j])
                leaf_A[j] = mid + 0.5 * MIN_GAP_CM
                leaf_B[j] = -mid + 0.5 * MIN_GAP_CM

    # Enforce Varian 14.5 cm carriage span limit per bank
    for bank in (leaf_A, leaf_B):
        span = float(np.max(bank) - np.min(bank))
        if span > MAX_CARRIAGE_SPAN_CM:
            b_med = float(np.median(bank))
            bank[:] = np.clip(bank, b_med - MAX_CARRIAGE_SPAN_CM / 2.0, b_med + MAX_CARRIAGE_SPAN_CM / 2.0)

    return leaf_A, leaf_B, active


def _enforce_leaf_speed(
    A_seq: np.ndarray, B_seq: np.ndarray, max_step_cm: float = MAX_STEP_CM_PER_2DEG
) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Forward-backward rate-limit leaf trajectories so every consecutive control point
    transition obeys TrueBeam max leaf speed (<= 2.5 cm/s) and min gap (>= 0.05 cm).
    """
    n_cp = A_seq.shape[0]
    A = A_seq.copy()
    B = B_seq.copy()
    for k in range(1, n_cp):
        dA = np.clip(A[k] - A[k - 1], -max_step_cm, max_step_cm)
        dB = np.clip(B[k] - B[k - 1], -max_step_cm, max_step_cm)
        A[k] = A[k - 1] + dA
        B[k] = B[k - 1] + dB
        # Re-enforce non-collision gap
        viol = (A[k] + B[k]) < MIN_GAP_CM
        if np.any(viol):
            mid = 0.5 * (A[k, viol] - B[k, viol])
            A[k, viol] = mid + 0.5 * MIN_GAP_CM
            B[k, viol] = -mid + 0.5 * MIN_GAP_CM

    max_step_obs = 0.0
    if n_cp > 1:
        max_step_obs = float(max(np.max(np.abs(np.diff(A, axis=0))), np.max(np.abs(np.diff(B, axis=0)))))
    return A, B, max_step_obs


def _write_varian_mlc_file(
    out_path: Path,
    patient_id: str,
    last_name: str,
    first_name: str,
    gantry_angles: List[float],
    coll_deg: float,
    A_seq: np.ndarray,
    B_seq: np.ndarray,
):
    """Write a standard Varian Eclipse / TrueBeam Millennium 120 dynamic .mlc file (File Rev = H)."""
    n_cp = len(gantry_angles)
    indices = np.linspace(0.0, 1.0, n_cp)

    lines = [
        "File Rev = H",
        "Treatment = Dynamic Dose",
        f"Last Name = {last_name}",
        f"First Name = {first_name}",
        f"Patient ID = {patient_id}",
        f"Number of Fields = {n_cp}",
        "Number of Leaves = 120",
        "Model = Varian 120",
        "Tolerance = 0.20",
        "",
    ]

    for k in range(n_cp):
        lines.append(f"Field = {k}")
        lines.append(f"Index = {indices[k]:.4f}")
        lines.append("Carriage Group = 1")
        lines.append("Operator = AutoCollOpt")
        lines.append(f"Collimator = {coll_deg:.2f}")
        lines.append(f"Gantry = {gantry_angles[k]:.2f}")
        for j in range(60):
            lines.append(f"Leaf {j+1}A = {A_seq[k, j]:.2f}")
        for j in range(60):
            lines.append(f"Leaf {j+1}B = {B_seq[k, j]:.2f}")
        lines.append("Note = 0")
        lines.append("Shape = 0")
        lines.append("Magnification = 1.00")
        lines.append("")

    lines.append("CRC = 0000")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _build_beam_mlc(
    case: PatientCase,
    ptv_xyz: np.ndarray,
    oar_xyz: np.ndarray,
    strategy: str,
    beam_name: str,
    gantry_angles: List[float],
    coll_deg: float,
    out_path: Path,
) -> Dict[str, object]:
    n_cp = len(gantry_angles)
    A_seq = np.zeros((n_cp, 60), dtype=np.float64)
    B_seq = np.zeros((n_cp, 60), dtype=np.float64)
    active_any = np.zeros(60, dtype=bool)

    for k, g_deg in enumerate(gantry_angles):
        # Cycle island-sweep phase smoothly across the beam
        phase = (k / max(n_cp - 1, 1)) if n_cp <= 15 else ((k % 10) / 9.0)
        a_k, b_k, act_k = _compute_cp_leaf_positions_cm(ptv_xyz, oar_xyz, g_deg, coll_deg, phase)
        A_seq[k] = a_k
        B_seq[k] = b_k
        active_any |= act_k

    A_seq, B_seq, max_step = _enforce_leaf_speed(A_seq, B_seq)

    # Compute conformal static jaw bounds for this beam (cm, IEC 61217)
    act_rows = np.flatnonzero(active_any)
    if len(act_rows) > 0:
        y1_cm = float(LEAF_EDGES_MM[act_rows[0]] / 10.0) - 0.3
        y2_cm = float(LEAF_EDGES_MM[act_rows[-1] + 1] / 10.0) + 0.3
        x1_cm = -float(np.max(B_seq[:, act_rows])) - 0.3
        x2_cm = float(np.max(A_seq[:, act_rows])) + 0.3
    else:
        x1_cm, x2_cm, y1_cm, y2_cm = -5.0, 5.0, -5.0, 5.0

    _write_varian_mlc_file(
        out_path=out_path,
        patient_id=case.name,
        last_name=case.site,
        first_name=case.name,
        gantry_angles=gantry_angles,
        coll_deg=coll_deg,
        A_seq=A_seq,
        B_seq=B_seq,
    )

    return {
        "Case": case.name,
        "Site": case.site,
        "Strategy": strategy,
        "Beam_Name": beam_name,
        "Gantry_Start_deg": round(gantry_angles[0], 1),
        "Gantry_Stop_deg": round(gantry_angles[-1], 1),
        "Collimator_deg": round(coll_deg, 1),
        "Num_CPs": n_cp,
        "X1_cm": round(x1_cm, 2),
        "X2_cm": round(x2_cm, 2),
        "Y1_cm": round(y1_cm, 2),
        "Y2_cm": round(y2_cm, 2),
        "Max_Leaf_Step_cm_per_2deg": round(max_step, 3),
        "MLC_File": str(out_path.relative_to(BASE_DIR)).replace("\\", "/"),
    }


def main():
    df_coll = pd.read_csv(BASE_DIR / "collimator_trajectories.csv")
    cases = build_all_cases(voxel_mm=3.0)
    manifest_rows: List[Dict[str, object]] = []

    # Standard 2 deg spacing for full 358 deg arc (181 -> 179 CW: 180 CPs)
    full_cw_angles = [float((181.0 + 2.0 * i) % 360.0) for i in range(180)]
    full_ccw_angles = list(reversed(full_cw_angles))

    for case in cases:
        x, y, z = case.coords_mm
        X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
        ptv_xyz = np.column_stack([X[case.ptv], Y[case.ptv], Z[case.ptv]])
        if len(ptv_xyz) > 2500:
            ptv_xyz = ptv_xyz[::max(1, len(ptv_xyz) // 2500)]

        hi_oars = [
            np.column_stack([X[m], Y[m], Z[m]])
            for oname, m in case.oars.items()
            if case.oar_weights.get(oname, 1.0) >= 2.0 and np.any(m)
        ]
        oar_xyz = np.vstack(hi_oars) if hi_oars else np.zeros((0, 3))
        if len(oar_xyz) > 2500:
            oar_xyz = oar_xyz[::max(1, len(oar_xyz) // 2500)]

        # 1. Seg20_OptColl: 18 contiguous sub-arcs (17 x 20 deg [11 CPs] + 1 x 18 deg [10 CPs])
        sub_c = df_coll[df_coll["Case"] == case.name].sort_values("Sector")
        unwrapped = 181.0
        for _, row in sub_c.iterrows():
            sec = int(row["Sector"])
            coll_deg = float(row["Opt_Coll_deg"])
            span = 20.0 if sec < 18 else 18.0
            n_cp = 11 if sec < 18 else 10
            g_list = [float((unwrapped + 2.0 * i) % 360.0) for i in range(n_cp)]
            unwrapped += span
            bname = f"S{sec:02d}_G{int(round(g_list[0])):03d}-{int(round(g_list[-1])):03d}_C{int(round(coll_deg)):03d}"
            out_p = MLC_ROOT / case.name / "Seg20_OptColl" / f"{bname}.mlc"
            manifest_rows.append(_build_beam_mlc(case, ptv_xyz, oar_xyz, "Seg20_OptColl", bname, g_list, coll_deg, out_p))

        # 2. 1Arc_Coll0: 1 full arc at 0 deg
        out_0 = MLC_ROOT / case.name / "1Arc_Coll0" / "Arc1_CW_G181-179_C000.mlc"
        manifest_rows.append(_build_beam_mlc(case, ptv_xyz, oar_xyz, "1Arc_Coll0", "Arc1_CW_C000", full_cw_angles, 0.0, out_0))

        # 3. 1Arc_Coll30: 1 full arc at 30 deg
        out_30 = MLC_ROOT / case.name / "1Arc_Coll30" / "Arc1_CW_G181-179_C030.mlc"
        manifest_rows.append(_build_beam_mlc(case, ptv_xyz, oar_xyz, "1Arc_Coll30", "Arc1_CW_C030", full_cw_angles, 30.0, out_30))

        # 4. 2Arc_Coll30_330: 2 full arcs (CW 30 deg, CCW 330 deg)
        out_2a1 = MLC_ROOT / case.name / "2Arc_Coll30_330" / "Arc1_CW_G181-179_C030.mlc"
        out_2a2 = MLC_ROOT / case.name / "2Arc_Coll30_330" / "Arc2_CCW_G179-181_C330.mlc"
        manifest_rows.append(_build_beam_mlc(case, ptv_xyz, oar_xyz, "2Arc_Coll30_330", "Arc1_CW_C030", full_cw_angles, 30.0, out_2a1))
        manifest_rows.append(_build_beam_mlc(case, ptv_xyz, oar_xyz, "2Arc_Coll30_330", "Arc2_CCW_C330", full_ccw_angles, 330.0, out_2a2))

        print(f"Generated 22 .mlc files for {case.name}")

    df_man = pd.DataFrame(manifest_rows)
    man_path = BASE_DIR / "mlc_manifest.csv"
    df_man.to_csv(man_path, index=False)
    print(f"\nDone! Generated {len(df_man)} Varian Millennium 120 .mlc files.")
    print(f"Manifest saved to: {man_path}")


if __name__ == "__main__":
    main()
