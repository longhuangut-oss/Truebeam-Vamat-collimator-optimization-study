"""
Statistical Analysis & Publication-Quality Figure Generation
============================================================
Reads summary_metrics.csv, oar_metrics.csv, collimator_trajectories.csv,
delivery_metrics.csv, and results_cache.npz to produce:
  - Console statistical tables (Prostate OARs, H&N OARs, Target & Delivery)
  - fig1_concept_trajectories.png : 20-deg segmented arc geometry, BEV island-blocking
                                    at 0 deg vs optimal coll, and 18-sector trajectories
  - fig2_isodose_comparison.png   : Axial isodose & dose-difference maps (Prostate_SV
                                    and HN_Nasopharynx across all 4 VMAT strategies)
  - fig3_dvh_comparison.png       : Clinical DVH curves (Prostate_SV & HN_Nasopharynx)
  - fig4_cohort_gains_delivery.png: Cohort-wide CI, HI, OAR sparing gains, MU & AFS time
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.stats import wilcoxon, ttest_rel

from phantoms import build_all_cases
from mlc_physics import project_points_bev, LEAF_EDGES_MM

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

STRAT_LABELS = {
    "1Arc_Coll0": "1-Arc (0°)",
    "1Arc_Coll30": "1-Arc (30°)",
    "2Arc_Coll30_330": "2-Arc (30°/330°)",
    "Seg20_OptColl": "Seg20 OptColl (18×20°)",
}
STRAT_COLORS = {
    "1Arc_Coll0": "#8c564b",
    "1Arc_Coll30": "#1f77b4",
    "2Arc_Coll30_330": "#2ca02c",
    "Seg20_OptColl": "#d62728",
}
STRAT_ORDER = ["1Arc_Coll0", "1Arc_Coll30", "2Arc_Coll30_330", "Seg20_OptColl"]


def print_detailed_tables(df_sum, df_oar, df_del, df_coll):
    print("\n================ PROSTATE OAR SUMMARY (Mean across 4 cases) ================")
    pro_oar = df_oar[df_oar["Site"] == "Prostate"]
    for oar in ["Rectum", "Bladder", "BowelBag", "FemoralHeads"]:
        sub = pro_oar[pro_oar["OAR"] == oar]
        if sub.empty:
            continue
        cols = ["Dmean_Gy", "D2cc_Gy", "Dmax_Gy", "V50Gy_pct", "V65Gy_pct", "V70Gy_pct"]
        g = sub.groupby("Strategy")[cols].mean().reindex(STRAT_ORDER)
        print(f"\n  OAR: {oar} (n={sub['Case'].nunique()})")
        print(g.round(2).to_string())

    print("\n================ HEAD & NECK OAR SUMMARY (Mean across 4 cases) ================")
    hn_oar = df_oar[df_oar["Site"] == "HN"]
    for oar in ["SpinalCord", "Brainstem", "Parotid_L", "Parotid_R", "OralCavity"]:
        sub = hn_oar[hn_oar["OAR"] == oar]
        if sub.empty:
            continue
        cols = ["Dmean_Gy", "Dmax_Gy", "D2cc_Gy", "V26Gy_pct", "V30Gy_pct"]
        g = sub.groupby("Strategy")[cols].mean().reindex(STRAT_ORDER)
        print(f"\n  OAR: {oar} (n={sub['Case'].nunique()})")
        print(g.round(2).to_string())

    print("\n================ DELIVERY METRICS SUMMARY (Mean across all 8 cases) ================")
    d_cols = [
        "N_Fields", "MU_per_fx", "Mean_Aperture_cm2", "Total_Coll_Slew_deg",
        "Beam_On_sec", "Coll_Slew_sec", "AFS_Overhead_sec", "Total_AFS_sec", "Total_Manual_sec"
    ]
    print(df_del.groupby("Strategy")[d_cols].mean().reindex(STRAT_ORDER).round(1).to_string())

    print("\n================ BEV ANATOMY COST REDUCTION BY CASE ================")
    bev = df_coll.groupby("Case")[["Fixed0_BEV_Cost", "Fixed30_BEV_Cost", "Opt_BEV_Cost"]].mean()
    bev["Red_vs_0_pct"] = 100.0 * (bev["Fixed0_BEV_Cost"] - bev["Opt_BEV_Cost"]) / bev["Fixed0_BEV_Cost"]
    bev["Red_vs_30_pct"] = 100.0 * (bev["Fixed30_BEV_Cost"] - bev["Opt_BEV_Cost"]) / bev["Fixed30_BEV_Cost"]
    print(bev.round(2).to_string())


def make_fig1_concept_and_trajectories(cases_map, df_coll):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

    # Panels A & B: BEV projection of HN_Nasopharynx at Gantry 0 deg (AP) with Coll=0 deg vs Optimal Coll=255 deg (75 deg)
    case = cases_map["HN_Nasopharynx"]
    x, y, z = case.coords_mm
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    ptv_xyz = np.column_stack([X[case.ptv], Y[case.ptv], Z[case.ptv]])[::2]
    cord_xyz = np.column_stack([X[case.oars["SpinalCord"]], Y[case.oars["SpinalCord"]], Z[case.oars["SpinalCord"]]])[::2]
    bs_xyz = np.column_stack([X[case.oars["Brainstem"]], Y[case.oars["Brainstem"]], Z[case.oars["Brainstem"]]])[::2]
    par_xyz = np.vstack([
        np.column_stack([X[case.oars["Parotid_L"]], Y[case.oars["Parotid_L"]], Z[case.oars["Parotid_L"]]])[::2],
        np.column_stack([X[case.oars["Parotid_R"]], Y[case.oars["Parotid_R"]], Z[case.oars["Parotid_R"]]])[::2],
    ])

    for ax, c_deg, title in [
        (axes[0, 0], 0.0, "A. BEV at Gantry 0°, Collimator 0° (Severe Island Blocking)"),
        (axes[0, 1], 75.0, "B. BEV at Gantry 0°, Optimal Collimator 255°/75° (OAR Aligned)"),
    ]:
        xp, yp, _ = project_points_bev(ptv_xyz, 0.0, c_deg)
        xc, yc, _ = project_points_bev(cord_xyz, 0.0, c_deg)
        xbs, ybs, _ = project_points_bev(bs_xyz, 0.0, c_deg)
        xpa, ypa, _ = project_points_bev(par_xyz, 0.0, c_deg)

        # Draw Millennium 120 5 mm leaf-row boundaries horizontally
        for edge in LEAF_EDGES_MM:
            if -95 <= edge <= 95:
                ax.axhline(edge, color="#cccccc", lw=0.45, zorder=0)

        ax.scatter(xpa, ypa, s=4, c="#2ca02c", alpha=0.35, label="Parotids", zorder=1)
        ax.scatter(xp, yp, s=5, c="#1f77b4", alpha=0.45, label="PTV (Nasopharynx)", zorder=2)
        ax.scatter(xc, yc, s=8, c="#d62728", alpha=0.75, label="Spinal Cord", zorder=3)
        ax.scatter(xbs, ybs, s=8, c="#ff7f0e", alpha=0.75, label="Brainstem", zorder=3)

        ax.set_xlim(-90, 90)
        ax.set_ylim(-90, 90)
        ax.set_aspect("equal")
        ax.set_xlabel("BEV X — MLC Leaf Travel Axis (mm)")
        ax.set_ylabel("BEV Y — 5 mm MLC Leaf Rows (mm)")
        ax.set_title(title)
        if c_deg == 0.0:
            ax.annotate(
                "Single leaf pair must\nbridge Cord/Brainstem",
                xy=(0, 5), xytext=(-82, -72),
                arrowprops=dict(arrowstyle="->", color="#b30000", lw=1.3),
                fontsize=8.2, fontweight="bold", color="#b30000",
                bbox=dict(boxstyle="round,pad=0.25", fc="#fff0f0", ec="#d62728", lw=0.8),
            )
            ax.legend(loc="upper right", markerscale=2.0, framealpha=0.9)
        else:
            ax.annotate(
                "Dedicated leaf pairs\nclose over Cord/BS",
                xy=(5, 0), xytext=(-82, -72),
                arrowprops=dict(arrowstyle="->", color="#006600", lw=1.3),
                fontsize=8.2, fontweight="bold", color="#006600",
                bbox=dict(boxstyle="round,pad=0.25", fc="#f0fff0", ec="#2ca02c", lw=0.8),
            )

    # Panel C: Optimal 18-sector collimator trajectories (Prostate cohort)
    ax_c = axes[1, 0]
    pro_cases = ["Prostate_Simple", "Prostate_SV", "Prostate_PelvicNodes", "Prostate_AsymSV"]
    markers = ["o", "s", "^", "D"]
    for cname, mk in zip(pro_cases, markers):
        sub = df_coll[df_coll["Case"] == cname].sort_values("Sector")
        # Plot mod-180 orientation [0, 180) so trajectories are easy to compare visually
        ang_mod = sub["Opt_Coll_deg"].values % 180.0
        ax_c.plot(sub["Sector"], ang_mod, marker=mk, lw=1.6, ms=4.5, label=cname.replace("_", " "))
    ax_c.axhline(30.0, color="#555555", ls="--", lw=1.0, label="Fixed Clinical 30°")
    ax_c.set_xticks(range(1, 19, 2))
    ax_c.set_xticklabels([f"S{s}" for s in range(1, 19, 2)])
    ax_c.set_ylim(-5, 185)
    ax_c.set_xlabel("20° Gantry Sector (S1: 181°–201° ... S18: 161°–179°)")
    ax_c.set_ylabel("Optimal Collimator Orientation (deg, mod 180°)")
    ax_c.set_title("C. Prostate Cohort: Automated 18-Sector Collimator Trajectories")
    ax_c.legend(loc="upper right", ncol=2, fontsize=7.5)
    ax_c.grid(alpha=0.25)

    # Panel D: Optimal 18-sector collimator trajectories (H&N cohort)
    ax_d = axes[1, 1]
    hn_cases = ["HN_Oropharynx_Bilat", "HN_Nasopharynx", "HN_Larynx_BilatNeck", "HN_Unilateral_Tonsil"]
    for cname, mk in zip(hn_cases, markers):
        sub = df_coll[df_coll["Case"] == cname].sort_values("Sector")
        ang_mod = sub["Opt_Coll_deg"].values % 180.0
        ax_d.plot(sub["Sector"], ang_mod, marker=mk, lw=1.6, ms=4.5, label=cname.replace("_", " "))
    ax_d.axhline(30.0, color="#555555", ls="--", lw=1.0, label="Fixed Clinical 30°")
    ax_d.set_xticks(range(1, 19, 2))
    ax_d.set_xticklabels([f"S{s}" for s in range(1, 19, 2)])
    ax_d.set_ylim(-5, 185)
    ax_d.set_xlabel("20° Gantry Sector (S1: 181°–201° ... S18: 161°–179°)")
    ax_d.set_ylabel("Optimal Collimator Orientation (deg, mod 180°)")
    ax_d.set_title("D. Head & Neck Cohort: Automated 18-Sector Collimator Trajectories")
    ax_d.legend(loc="upper right", ncol=2, fontsize=7.5)
    ax_d.grid(alpha=0.25)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "fig1_concept_trajectories.png")
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig2_isodose_comparison(cases_map, doses):
    fig, axes = plt.subplots(2, 5, figsize=(14.5, 6.2))
    rep_cases = [
        ("Prostate_SV", 34, 78.0, "Prostate + SV (z = +13.5 mm)"),
        ("HN_Nasopharynx", 36, 70.0, "H&N Nasopharynx (z = +13.5 mm)"),
    ]

    for row_i, (cname, z_idx, rx, row_label) in enumerate(rep_cases):
        case = cases_map[cname]
        x, y, z = case.coords_mm
        extent = [x[0], x[-1], y[0], y[-1]]

        # Plot 4 strategies + Dose Difference (Seg20_OptColl - 1Arc_Coll0)
        for col_i, strat in enumerate(STRAT_ORDER):
            ax = axes[row_i, col_i]
            d_slice = doses[f"{cname}__{strat}"][:, :, z_idx].T  # (ny, nx)
            body_s = case.body[:, :, z_idx].T
            ptv_s = case.ptv[:, :, z_idx].T

            d_masked = np.where(body_s, d_slice, np.nan)
            im = ax.imshow(
                d_masked, origin="lower", extent=extent, cmap="turbo",
                vmin=0.0, vmax=rx * 1.15, interpolation="bilinear"
            )
            ax.contour(x, y, body_s.astype(float), levels=[0.5], colors="black", linewidths=0.8)
            ax.contour(x, y, ptv_s.astype(float), levels=[0.5], colors="white", linewidths=1.5)
            # Key OAR contours
            oar_colors = {
                "Rectum": "#00ffff", "Bladder": "#ffff00",
                "SpinalCord": "#00ffff", "Brainstem": "#ff00ff",
                "Parotid_L": "#00ff00", "Parotid_R": "#00ff00",
            }
            for oname, ocol in oar_colors.items():
                if oname in case.oars:
                    om = case.oars[oname][:, :, z_idx].T
                    if np.any(om):
                        ax.contour(x, y, om.astype(float), levels=[0.5], colors=ocol, linewidths=1.1)

            if row_i == 0:
                ax.set_title(STRAT_LABELS[strat])
            if col_i == 0:
                ax.set_ylabel(f"{row_label}\nA–P (mm)")
            else:
                ax.set_yticklabels([])
            ax.set_xlabel("L–R (mm)" if row_i == 1 else "")
            if row_i == 0:
                ax.set_xlim(-90, 90)
                ax.set_ylim(-80, 80)
            else:
                ax.set_xlim(-80, 80)
                ax.set_ylim(-80, 80)

        # Column 5: Dose difference (Seg20_OptColl - 1Arc_Coll0)
        ax_diff = axes[row_i, 4]
        d_opt = doses[f"{cname}__Seg20_OptColl"][:, :, z_idx].T
        d_c0 = doses[f"{cname}__1Arc_Coll0"][:, :, z_idx].T
        body_s = case.body[:, :, z_idx].T
        ptv_s = case.ptv[:, :, z_idx].T
        diff = np.where(body_s, d_opt - d_c0, np.nan)
        im_d = ax_diff.imshow(
            diff, origin="lower", extent=extent, cmap="RdBu_r",
            vmin=-15.0, vmax=15.0, interpolation="bilinear"
        )
        ax_diff.contour(x, y, body_s.astype(float), levels=[0.5], colors="black", linewidths=0.8)
        ax_diff.contour(x, y, ptv_s.astype(float), levels=[0.5], colors="black", linewidths=1.3, linestyles="--")
        for oname in ["Rectum", "Bladder", "SpinalCord", "Brainstem", "Parotid_L", "Parotid_R"]:
            if oname in case.oars:
                om = case.oars[oname][:, :, z_idx].T
                if np.any(om):
                    ax_diff.contour(x, y, om.astype(float), levels=[0.5], colors="#006400", linewidths=1.0)
        if row_i == 0:
            ax_diff.set_title("ΔDose (Seg20 − 0°)")
            ax_diff.set_xlim(-90, 90)
            ax_diff.set_ylim(-80, 80)
        else:
            ax_diff.set_xlim(-80, 80)
            ax_diff.set_ylim(-80, 80)
        ax_diff.set_yticklabels([])
        ax_diff.set_xlabel("L–R (mm)" if row_i == 1 else "")

        # Colorbars per row
        cbar1 = fig.colorbar(im, ax=axes[row_i, :4], fraction=0.014, pad=0.012)
        cbar1.set_label("Dose (Gy)", fontsize=8.5)
        cbar2 = fig.colorbar(im_d, ax=ax_diff, fraction=0.046, pad=0.04)
        cbar2.set_label("ΔDose (Gy)", fontsize=8.5)

    plt.subplots_adjust(wspace=0.22, hspace=0.24)
    out_path = os.path.join(OUT_DIR, "fig2_isodose_comparison.png")
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig3_dvh_comparison(cases_map, doses):
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    panels = [
        ("Prostate_SV", ["PTV", "Rectum", "Bladder"], 100.0, "A. Prostate + Seminal Vesicles (Rx = 78 Gy)"),
        ("HN_Nasopharynx", ["PTV", "SpinalCord", "Brainstem", "Parotid_L"], 95.0, "B. Head & Neck Nasopharynx (Rx = 70 Gy)"),
    ]
    struct_styles = {
        "PTV": "-",
        "Rectum": "--",
        "Bladder": ":",
        "SpinalCord": "--",
        "Brainstem": "-.",
        "Parotid_L": ":",
    }

    for ax, (cname, structs, xmax, title) in zip(axes, panels):
        case = cases_map[cname]
        grid_d = np.linspace(0.0, xmax, 250)

        for strat in STRAT_ORDER:
            d3d = doses[f"{cname}__{strat}"]
            col = STRAT_COLORS[strat]
            lw = 2.0 if strat == "Seg20_OptColl" else 1.25
            alpha = 1.0 if strat == "Seg20_OptColl" else 0.80

            for st in structs:
                mask = case.ptv if st == "PTV" else case.oars[st]
                vals = d3d[mask]
                vol_pct = [100.0 * np.mean(vals >= dg) for dg in grid_d]
                lbl = f"{STRAT_LABELS[strat]}" if st == "PTV" else None
                ax.plot(grid_d, vol_pct, color=col, ls=struct_styles[st], lw=lw, alpha=alpha, label=lbl)

        # Add structure linestyle legend annotations
        st_text = "Line styles: " + ", ".join(
            f"{st} ({struct_styles[st]})" for st in structs
        )
        ax.text(0.02, 0.04, st_text, transform=ax.transAxes, fontsize=8.0,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.9))
        ax.axvline(case.rx_gy, color="#666666", ls=":", lw=0.9)
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 103)
        ax.set_xlabel("Dose (Gy)")
        ax.set_ylabel("Volume (%)")
        ax.set_title(title)
        ax.grid(alpha=0.25)
        ax.legend(loc="upper right", framealpha=0.92)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "fig3_dvh_comparison.png")
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def make_fig4_cohort_gains_and_delivery(df_sum, df_oar, df_del):
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2))

    # Panel A: Paddick Conformity Index across all 8 cases
    ax = axes[0, 0]
    cases_order = [
        "Prostate_Simple", "Prostate_SV", "Prostate_PelvicNodes", "Prostate_AsymSV",
        "HN_Oropharynx_Bilat", "HN_Nasopharynx", "HN_Larynx_BilatNeck", "HN_Unilateral_Tonsil",
    ]
    short_names = [
        "Pr-Simple", "Pr-SV", "Pr-Nodes", "Pr-AsymSV",
        "HN-Oroph", "HN-NPC", "HN-Larynx", "HN-Tonsil",
    ]
    x_pos = np.arange(len(cases_order))
    w = 0.20
    for i, strat in enumerate(STRAT_ORDER):
        vals = [df_sum[(df_sum["Case"] == c) & (df_sum["Strategy"] == strat)]["CI_Paddick"].values[0] for c in cases_order]
        ax.bar(x_pos + (i - 1.5) * w, vals, width=w, color=STRAT_COLORS[strat], label=STRAT_LABELS[strat])
    ax.set_xticks(x_pos)
    ax.set_xticklabels(short_names, rotation=28, ha="right")
    ax.set_ylabel("Paddick Conformity Index (CI)")
    ax.set_ylim(0.4, 0.98)
    ax.set_title("A. Target Conformity Index Across All 8 Clinical Cases")
    ax.legend(loc="lower left", ncol=2, fontsize=7.8)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Key OAR Sparing (Mean Dose / Max Dose by Site)
    ax = axes[0, 1]
    oar_metrics_plot = [
        ("Prostate", "Rectum", "Dmean_Gy", "Prostate\nRectum\nDmean"),
        ("Prostate", "Bladder", "Dmean_Gy", "Prostate\nBladder\nDmean"),
        ("HN", "SpinalCord", "Dmax_Gy", "H&N\nCord\nDmax"),
        ("HN", "Brainstem", "Dmax_Gy", "H&N\nBrainstem\nDmax"),
        ("HN", "Parotid_L", "Dmean_Gy", "H&N\nParotid-L\nDmean"),
        ("HN", "Parotid_R", "Dmean_Gy", "H&N\nParotid-R\nDmean"),
    ]
    xp2 = np.arange(len(oar_metrics_plot))
    for i, strat in enumerate(STRAT_ORDER):
        vals = []
        for site, oname, col, _ in oar_metrics_plot:
            sub = df_oar[(df_oar["Site"] == site) & (df_oar["OAR"] == oname) & (df_oar["Strategy"] == strat)]
            vals.append(float(sub[col].mean()))
        ax.bar(xp2 + (i - 1.5) * w, vals, width=w, color=STRAT_COLORS[strat], label=STRAT_LABELS[strat])
    ax.set_xticks(xp2)
    ax.set_xticklabels([t[3] for t in oar_metrics_plot], fontsize=8.0)
    ax.set_ylabel("Cohort Mean Dose Metric (Gy)")
    ax.set_title("B. Cohort-Average Critical OAR Sparing")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Per-Fraction Monitor Units (MU/fx)
    ax = axes[1, 0]
    for i, strat in enumerate(STRAT_ORDER):
        vals = [df_del[(df_del["Case"] == c) & (df_del["Strategy"] == strat)]["MU_per_fx"].values[0] for c in cases_order]
        ax.bar(x_pos + (i - 1.5) * w, vals, width=w, color=STRAT_COLORS[strat], label=STRAT_LABELS[strat])
    ax.set_xticks(x_pos)
    ax.set_xticklabels(short_names, rotation=28, ha="right")
    ax.set_ylabel("Sliding-Window MU Index / Fraction")
    ax.set_title("C. Modulation Efficiency (Bortfeld Sliding-Window MU)")
    ax.grid(axis="y", alpha=0.25)

    # Panel D: Stacked TrueBeam Delivery Time Breakdown (Cohort Mean)
    ax = axes[1, 1]
    dm_mean = df_del.groupby("Strategy")[["Beam_On_sec", "Coll_Slew_sec", "AFS_Overhead_sec"]].mean().reindex(STRAT_ORDER)
    y_pos = np.arange(len(STRAT_ORDER))
    b1 = dm_mean["Beam_On_sec"].values
    b2 = dm_mean["Coll_Slew_sec"].values
    b3 = dm_mean["AFS_Overhead_sec"].values
    ax.barh(y_pos, b1, color="#4c72b0", label="Beam-On & Gantry Sweep")
    ax.barh(y_pos, b2, left=b1, color="#dd8452", label="Collimator Slew (15°/s)")
    ax.barh(y_pos, b3, left=b1 + b2, color="#c44e52", label="TrueBeam AFS Mode-Up (2.5 s/field)")
    for idx, tot in enumerate(b1 + b2 + b3):
        ax.text(tot + 6, idx, f"{tot:.0f} s ({tot/60:.1f} min)", va="center", fontsize=8.5, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([STRAT_LABELS[s] for s in STRAT_ORDER])
    ax.set_xlim(0, max(b1 + b2 + b3) * 1.32)
    ax.set_ylim(-0.6, 4.35)
    ax.set_xlabel("Per-Fraction Delivery Time on TrueBeam (seconds)")
    ax.set_title("D. TrueBeam 6 MV Delivery Time Breakdown (Cohort Mean)")
    ax.legend(loc="upper center", ncol=2, fontsize=7.6, framealpha=0.92)
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, "fig4_cohort_gains_delivery.png")
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def main():
    df_sum = pd.read_csv(os.path.join(OUT_DIR, "summary_metrics.csv"))
    df_oar = pd.read_csv(os.path.join(OUT_DIR, "oar_metrics.csv"))
    df_coll = pd.read_csv(os.path.join(OUT_DIR, "collimator_trajectories.csv"))
    df_del = pd.read_csv(os.path.join(OUT_DIR, "delivery_metrics.csv"))
    doses = np.load(os.path.join(OUT_DIR, "results_cache.npz"))

    print_detailed_tables(df_sum, df_oar, df_del, df_coll)

    cases = build_all_cases(voxel_mm=3.0)
    cases_map = {c.name: c for c in cases}

    make_fig1_concept_and_trajectories(cases_map, df_coll)
    make_fig2_isodose_comparison(cases_map, doses)
    make_fig3_dvh_comparison(cases_map, doses)
    make_fig4_cohort_gains_and_delivery(df_sum, df_oar, df_del)


if __name__ == "__main__":
    main()
