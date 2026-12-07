"""
Side-by-Side TrueBeam Millennium 120 MLC Comparison Movie (.mov) Generator
==========================================================================
Generates synchronized side-by-side QuickTime (.mov) animations comparing:
  LEFT  : Regular VMAT with Fixed Collimator (0 deg)
  RIGHT : 20-deg Segmented Collimator-Optimized VMAT (18 x 20 deg sub-arcs)

Uses the exact exported Varian .mlc leaf positions (60 leaf pairs, Bank A & B)
overlaid in patient-upright BEV coordinates so the viewer directly sees the
Millennium 120 MLC leaf banks rotating every 20 deg on the right panel to
eliminate island blocking and shield critical OARs.

Outputs:
  - mlc_comparison_HN_Nasopharynx.mov
  - mlc_comparison_Prostate_SV.mov
"""

from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd
import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
from matplotlib.collections import PatchCollection

from phantoms import build_all_cases, PatientCase
from mlc_physics import LEAF_EDGES_MM, project_points_bev
from export_rtplan_and_xml import parse_varian_mlc

BASE_DIR = Path(__file__).resolve().parent


def _load_seg20_sequence(case_name: str, df_man: pd.DataFrame):
    """
    Concatenate the 18 sub-arc .mlc files for Seg20_OptColl into a 180-frame
    sequence matching 181->179 deg CW (2 deg spacing), deduplicating shared
    boundary angles cleanly.
    """
    sub = df_man[(df_man["Case"] == case_name) & (df_man["Strategy"] == "Seg20_OptColl")].copy()
    sub["sec_num"] = sub["Beam_Name"].str.extract(r"S(\d+)_").astype(int)
    sub = sub.sort_values("sec_num")

    frames = []
    for _, row in sub.iterrows():
        sec = int(row["sec_num"])
        mlc_path = BASE_DIR / str(row["MLC_File"])
        gantries, _, coll_deg, A_cm, B_cm = parse_varian_mlc(mlc_path)
        # Take first 10 CPs for sectors 1..17 (20 deg / 2 deg = 10 steps) and all 10 for sector 18 (18 deg)
        n_take = 10
        for k in range(min(n_take, len(gantries))):
            frames.append((sec, float(gantries[k]), float(coll_deg), A_cm[k], B_cm[k]))
    return frames


def _load_fixed_sequence(case_name: str, strategy: str, df_man: pd.DataFrame):
    row = df_man[(df_man["Case"] == case_name) & (df_man["Strategy"] == strategy)].iloc[0]
    mlc_path = BASE_DIR / str(row["MLC_File"])
    gantries, _, coll_deg, A_cm, B_cm = parse_varian_mlc(mlc_path)
    return [(0, float(gantries[k]), float(coll_deg), A_cm[k], B_cm[k]) for k in range(len(gantries))]


def _build_mlc_leaf_polygons_upright(
    A_cm: np.ndarray, B_cm: np.ndarray, coll_deg: float, fov_mm: float = 110.0
) -> Tuple[List[Polygon], List[Polygon]]:
    """
    Build 2D polygons for all 60 Bank-B (left) and Bank-A (right) Millennium 120
    MLC leaves rotated by -coll_deg into the patient-upright BEV frame (u0, v0).

    Recall:
      u_coll =  cos(tc) u0 + sin(tc) v0
      v_coll = -sin(tc) u0 + cos(tc) v0
    Therefore inverse transform from (x_c, y_c) to patient-upright (u0, v0) is:
      u0 = cos(tc) x_c - sin(tc) y_c
      v0 = sin(tc) x_c + cos(tc) y_c
    """
    tc = np.deg2rad(coll_deg)
    c, s = np.cos(tc), np.sin(tc)
    R = np.array([[c, -s], [s, c]], dtype=np.float64)

    polys_B: List[Polygon] = []
    polys_A: List[Polygon] = []
    outer_x = fov_mm * 1.45

    for j in range(60):
        y0 = float(LEAF_EDGES_MM[j])
        y1 = float(LEAF_EDGES_MM[j + 1])
        # Only draw leaves intersecting the visible FOV
        if y1 < -fov_mm * 1.35 or y0 > fov_mm * 1.35:
            continue
        x_left = -float(B_cm[j]) * 10.0
        x_right = float(A_cm[j]) * 10.0

        # Bank B leaf extends from -outer_x to x_left
        if x_left > -outer_x:
            pts_b = np.array([
                [-outer_x, y0], [x_left, y0], [x_left, y1], [-outer_x, y1]
            ]) @ R.T
            polys_B.append(Polygon(pts_b, closed=True))

        # Bank A leaf extends from x_right to +outer_x
        if x_right < outer_x:
            pts_a = np.array([
                [x_right, y0], [outer_x, y0], [outer_x, y1], [x_right, y1]
            ]) @ R.T
            polys_A.append(Polygon(pts_a, closed=True))

    return polys_B, polys_A


def render_case_movie(
    case: PatientCase,
    df_man: pd.DataFrame,
    df_sum: pd.DataFrame,
    df_oar: pd.DataFrame,
    out_mov: Path,
    fixed_strategy: str = "1Arc_Coll0",
    fps: int = 12,
):
    print(f"Rendering side-by-side .mov for {case.name} ({fixed_strategy} vs Seg20_OptColl)...")

    fixed_frames = _load_fixed_sequence(case.name, fixed_strategy, df_man)
    opt_frames = _load_seg20_sequence(case.name, df_man)
    n_frames = min(len(fixed_frames), len(opt_frames))

    # Extract subsampled 3D anatomy points for fast crisp BEV scatter rendering
    x, y, z = case.coords_mm
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    ptv_xyz = np.column_stack([X[case.ptv], Y[case.ptv], Z[case.ptv]])[::2]

    if case.site == "HN":
        oar_specs = [
            ("Parotid_L", "#2ca02c", "Parotids", 0.55),
            ("Parotid_R", "#2ca02c", None, 0.55),
            ("SpinalCord", "#ff2a2a", "Spinal Cord", 0.90),
            ("Brainstem", "#ff9900", "Brainstem", 0.85),
        ]
        fov_mm = 95.0
    else:
        oar_specs = [
            ("Bladder", "#e6c200", "Bladder", 0.55),
            ("Rectum", "#00bfff", "Rectum", 0.88),
        ]
        fov_mm = 95.0

    oar_pts = {}
    for oname, _, _, _ in oar_specs:
        if oname in case.oars:
            pts = np.column_stack([X[case.oars[oname]], Y[case.oars[oname]], Z[case.oars[oname]]])[::2]
            oar_pts[oname] = pts

    # Fetch summary metrics for HUD
    s_fix = df_sum[(df_sum["Case"] == case.name) & (df_sum["Strategy"] == fixed_strategy)].iloc[0]
    s_opt = df_sum[(df_sum["Case"] == case.name) & (df_sum["Strategy"] == "Seg20_OptColl")].iloc[0]

    if case.site == "HN":
        o_fix = df_oar[(df_oar["Case"] == case.name) & (df_oar["Strategy"] == fixed_strategy) & (df_oar["OAR"] == "SpinalCord")].iloc[0]
        o_opt = df_oar[(df_oar["Case"] == case.name) & (df_oar["Strategy"] == "Seg20_OptColl") & (df_oar["OAR"] == "SpinalCord")].iloc[0]
        hud_fix = f"CI={s_fix['CI_Paddick']:.3f} | HI={s_fix['HI']:.3f} | Cord Dmax={o_fix['Dmax_Gy']:.1f} Gy"
        hud_opt = f"CI={s_opt['CI_Paddick']:.3f} | HI={s_opt['HI']:.3f} | Cord Dmax={o_opt['Dmax_Gy']:.1f} Gy"
    else:
        o_fix = df_oar[(df_oar["Case"] == case.name) & (df_oar["Strategy"] == fixed_strategy) & (df_oar["OAR"] == "Rectum")].iloc[0]
        o_opt = df_oar[(df_oar["Case"] == case.name) & (df_oar["Strategy"] == "Seg20_OptColl") & (df_oar["OAR"] == "Rectum")].iloc[0]
        hud_fix = f"CI={s_fix['CI_Paddick']:.3f} | HI={s_fix['HI']:.3f} | Rectum Dmean={o_fix['Dmean_Gy']:.2f} Gy"
        hud_opt = f"CI={s_opt['CI_Paddick']:.3f} | HI={s_opt['HI']:.3f} | Rectum Dmean={o_opt['Dmean_Gy']:.2f} Gy"

    # Setup matplotlib figure (1280 x 680 px at 100 dpi -> 12.8 x 6.8 in)
    fig = plt.figure(figsize=(12.8, 6.8), dpi=100, facecolor="#10141c")
    ax_l = fig.add_axes([0.055, 0.14, 0.415, 0.72], facecolor="#171d29")
    ax_r = fig.add_axes([0.530, 0.14, 0.415, 0.72], facecolor="#171d29")
    ax_bar = fig.add_axes([0.08, 0.04, 0.84, 0.045], facecolor="#1b2230")

    writer = None
    fourcc = cv2.VideoWriter_fourcc(*"mp4v")

    for f_idx in range(n_frames):
        _, g_fix, c_fix, A_fix, B_fix = fixed_frames[f_idx]
        sec_opt, g_opt, c_opt, A_opt, B_opt = opt_frames[f_idx]

        # Project anatomy upright (coll = 0 deg) at synchronized gantry angle g_opt
        xp, yp, _ = project_points_bev(ptv_xyz, g_opt, 0.0)
        oar_proj = {}
        for oname, pts in oar_pts.items():
            xo, yo, _ = project_points_bev(pts, g_opt, 0.0)
            oar_proj[oname] = (xo, yo)

        for ax, c_deg, A_cm, B_cm, panel_title, hud_txt, accent in [
            (ax_l, c_fix, A_fix, B_fix, f"Regular VMAT — Fixed Collimator ({c_fix:.0f}°)", hud_txt := hud_fix, "#ff8c42"),
            (ax_r, c_opt, A_opt, B_opt, f"20°-Segmented OptColl — Sector S{sec_opt:02d} (Coll = {c_opt:.0f}°)", hud_opt, "#4cc9f0"),
        ]:
            ax.clear()
            ax.set_facecolor("#171d29")
            ax.set_xlim(-fov_mm, fov_mm)
            ax.set_ylim(-fov_mm, fov_mm)
            ax.set_aspect("equal")

            # Draw anatomy in upright BEV
            ax.scatter(xp, yp, s=11, c="#3a86ff", alpha=0.72, label="PTV", zorder=2, edgecolors="none")
            for oname, col, lbl, alp in oar_specs:
                if oname in oar_proj:
                    xo, yo = oar_proj[oname]
                    ax.scatter(xo, yo, s=12, c=col, alpha=alp, label=lbl, zorder=3, edgecolors="none")

            # Draw physical Millennium 120 MLC leaves rotated by collimator angle
            pB, pA = _build_mlc_leaf_polygons_upright(A_cm, B_cm, c_deg, fov_mm=fov_mm)
            colB = PatchCollection(pB, facecolor="#495057", edgecolor="#8d99ae", linewidth=0.55, alpha=0.68, zorder=4)
            colA = PatchCollection(pA, facecolor="#5c677d", edgecolor="#adb5bd", linewidth=0.55, alpha=0.68, zorder=4)
            ax.add_collection(colB)
            ax.add_collection(colA)

            # Collimator rotation ring & leaf-travel axis arrow
            ring = Circle((0, 0), fov_mm * 0.96, fill=False, edgecolor=accent, lw=1.6, ls="--", alpha=0.75, zorder=5)
            ax.add_patch(ring)
            tc = np.deg2rad(c_deg)
            ax.annotate(
                "", xy=(fov_mm * 0.88 * np.cos(tc), fov_mm * 0.88 * np.sin(tc)),
                xytext=(-fov_mm * 0.88 * np.cos(tc), -fov_mm * 0.88 * np.sin(tc)),
                arrowprops=dict(arrowstyle="<->", color=accent, lw=1.2, alpha=0.75),
                zorder=5,
            )

            # Crosshair
            ax.axhline(0, color="#ffffff", lw=0.4, alpha=0.25, zorder=1)
            ax.axvline(0, color="#ffffff", lw=0.4, alpha=0.25, zorder=1)

            ax.set_title(panel_title, color="white", fontsize=11.5, fontweight="bold", pad=8)
            ax.set_xlabel("Patient L–R in BEV (mm)", color="#ced4da", fontsize=9)
            if ax is ax_l:
                ax.set_ylabel("Patient Sup–Inf in BEV (mm)", color="#ced4da", fontsize=9)
                ax.legend(loc="upper right", facecolor="#10141c", edgecolor="#495057", labelcolor="white", fontsize=8, markerscale=1.4)
            ax.tick_params(colors="#adb5bd", labelsize=8)
            for sp in ax.spines.values():
                sp.set_color("#495057")

            # HUD badge at bottom inside panel
            ax.text(
                0.5, 0.03, hud_txt, transform=ax.transAxes, ha="center", va="bottom",
                color="white", fontsize=8.8, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.3", fc="#10141c", ec=accent, lw=1.1, alpha=0.90),
                zorder=6,
            )

        # Top suptitle
        fig.texts.clear()
        fig.text(
            0.5, 0.955,
            f"Varian TrueBeam Millennium 120 MLC Comparison — {case.name.replace('_', ' ')} ({case.site}, Rx = {case.rx_gy:.0f} Gy)",
            ha="center", va="center", color="white", fontsize=13.5, fontweight="bold",
        )
        fig.text(
            0.5, 0.918,
            f"Synchronized Gantry Angle: {g_opt:5.1f}° CW   |   20° Sector: S{sec_opt:02d}/18   |   Frame {f_idx+1}/{n_frames}",
            ha="center", va="center", color="#90e0ef", fontsize=10.5, fontweight="bold",
        )

        # Bottom 18-sector arc progress bar
        ax_bar.clear()
        ax_bar.set_facecolor("#1b2230")
        ax_bar.set_xlim(0, 180)
        ax_bar.set_ylim(0, 1)
        ax_bar.barh(0.5, f_idx + 1, height=0.75, color="#4cc9f0", alpha=0.85)
        for s_b in range(1, 18):
            ax_bar.axvline(s_b * 10, color="#adb5bd", lw=0.7, alpha=0.6)
        ax_bar.set_yticks([])
        ax_bar.set_xticks([0, 45, 90, 135, 179])
        ax_bar.set_xticklabels(["181° (PA)", "271° (Rt Lat)", "1° (AP)", "91° (Lt Lat)", "179° (PA)"], color="#ced4da", fontsize=8.5)
        for sp in ax_bar.spines.values():
            sp.set_color("#495057")

        # Render canvas to RGB -> BGR for OpenCV
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        frame_bgr = cv2.cvtColor(buf, cv2.COLOR_RGBA2BGR)

        if writer is None:
            h, w, _ = frame_bgr.shape
            writer = cv2.VideoWriter(str(out_mov), fourcc, float(fps), (w, h))

        writer.write(frame_bgr)
        # Brief 2-frame hold at the start of each new 20 deg sector so collimator transitions are easy to see
        if f_idx % 10 == 0:
            writer.write(frame_bgr)

    if writer is not None:
        writer.release()
    plt.close(fig)
    print(f"Saved: {out_mov} ({out_mov.stat().st_size / 1e6:.2f} MB)")


def main():
    df_man = pd.read_csv(BASE_DIR / "mlc_manifest.csv")
    df_sum = pd.read_csv(BASE_DIR / "summary_metrics.csv")
    df_oar = pd.read_csv(BASE_DIR / "oar_metrics.csv")
    cases_map = {c.name: c for c in build_all_cases(voxel_mm=3.0)}

    # Render flagship H&N and Prostate side-by-side comparison movies (Fixed 30 deg vs Seg20 OptColl)
    render_case_movie(
        cases_map["HN_Nasopharynx"], df_man, df_sum, df_oar,
        BASE_DIR / "mlc_comparison_HN_Nasopharynx_Coll30_vs_Seg20.mov",
        fixed_strategy="1Arc_Coll30", fps=12,
    )
    render_case_movie(
        cases_map["Prostate_SV"], df_man, df_sum, df_oar,
        BASE_DIR / "mlc_comparison_Prostate_SV_Coll30_vs_Seg20.mov",
        fixed_strategy="1Arc_Coll30", fps=12,
    )


if __name__ == "__main__":
    main()
