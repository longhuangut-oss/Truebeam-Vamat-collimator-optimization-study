"""
Full TrueBeam VMAT 20-Degree Segmented Collimator Optimization Benchmark
========================================================================
Runs all 8 clinical synthetic cases (4 Prostate + 4 Head & Neck) across 4 VMAT
strategies (32 plans total):
  1. 1Arc_Coll0       (fixed 0 deg collimator, no rotation)
  2. 1Arc_Coll30      (standard clinical 1-arc 30 deg collimator)
  3. 2Arc_Coll30_330  (standard clinical 2-arc 30 deg / 330 deg)
  4. Seg20_OptColl    (proposed 18 x 20 deg segmented arc with anatomy-optimized collimators)

Exports:
  - summary_metrics.csv
  - oar_metrics.csv
  - collimator_trajectories.csv
  - delivery_metrics.csv
  - results_cache.npz (3D doses for figure generation)
"""

import os
import time
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, ttest_rel

from phantoms import build_all_cases
from mlc_physics import get_sector_definitions, precompute_body_depths
from collimator_opt import optimize_sector_collimators, evaluate_fixed_collimator_scores
from vmat_planner import optimize_vmat_plan

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
STRATEGIES = ["1Arc_Coll0", "1Arc_Coll30", "2Arc_Coll30_330", "Seg20_OptColl"]


def main():
    t0_all = time.time()
    cases = build_all_cases(voxel_mm=3.0)
    sectors = get_sector_definitions()
    all_gantries = sorted({g for _, _, _, cps in sectors for g in cps})

    summary_rows = []
    oar_rows = []
    coll_rows = []
    deliv_rows = []
    dose_cache = {}

    for case in cases:
        t_case = time.time()
        print(f"\n=== Case: {case.name} ({case.site}, PTV={case.ptv_vol_cc():.1f} cc, Rx={case.rx_gy:.0f} Gy) ===")

        # 1. Precompute 6 MV radiological depths
        body_depths = precompute_body_depths(case, all_gantries)

        # 2. Optimize 18-sector collimator angles via BEV anatomy scoring + DP
        tb_angles, sec_scores, cost_mat = optimize_sector_collimators(case, slew_penalty=0.04)
        c0_cost = evaluate_fixed_collimator_scores(cost_mat, 0.0)
        c30_cost = evaluate_fixed_collimator_scores(cost_mat, 30.0)
        opt_cost = float(np.mean([s.total_cost for s in sec_scores]))
        ib_red_vs_0 = 100.0 * (c0_cost - opt_cost) / max(c0_cost, 1e-6)
        ib_red_vs_30 = 100.0 * (c30_cost - opt_cost) / max(c30_cost, 1e-6)
        print(
            f"  BEV Cost: Coll0={c0_cost:.3f}, Coll30={c30_cost:.3f}, Seg20_Opt={opt_cost:.3f} "
            f"(Reduction: {ib_red_vs_0:+.1f}% vs 0 deg, {ib_red_vs_30:+.1f}% vs 30 deg)"
        )
        print("  Optimal 18-sector collimators (deg):", [int(round(a)) for a in tb_angles])

        for sc in sec_scores:
            coll_rows.append({
                "Case": case.name,
                "Site": case.site,
                "Sector": sc.sector_idx + 1,
                "Gantry_Start_deg": sc.start_deg,
                "Gantry_Stop_deg": sc.stop_deg,
                "Opt_Coll_deg": sc.coll_deg,
                "Opt_BEV_Cost": sc.total_cost,
                "OAR_IB_Ratio": sc.oar_ib_ratio,
                "OAR_Exp_Ratio": sc.oar_exp_ratio,
                "Gap_IB_Ratio": sc.gap_ib_ratio,
                "Jaw_Ratio": sc.jaw_ratio,
                "Fixed0_BEV_Cost": float(cost_mat[sc.sector_idx, 0]),
                "Fixed30_BEV_Cost": float(cost_mat[sc.sector_idx, 6]),
            })

        # 3. Optimize all 4 VMAT strategies
        for strat in STRATEGIES:
            plan = optimize_vmat_plan(case, strat, tb_angles, body_depths)
            pm = plan.ptv_metrics
            dm = plan.delivery

            # Primary OAR summary for quick console readout
            if case.site == "Prostate":
                rec = plan.oar_metrics["Rectum"]
                bla = plan.oar_metrics["Bladder"]
                oar_brief = (
                    f"Rectum Dmean={rec['Dmean_Gy']:.2f}Gy V50={rec['V50Gy_pct']:.1f}% | "
                    f"Bladder Dmean={bla['Dmean_Gy']:.2f}Gy"
                )
            else:
                cord = plan.oar_metrics["SpinalCord"]
                bs = plan.oar_metrics["Brainstem"]
                pl = plan.oar_metrics["Parotid_L"]
                pr = plan.oar_metrics["Parotid_R"]
                oar_brief = (
                    f"Cord Dmax={cord['Dmax_Gy']:.2f}Gy | BS Dmax={bs['Dmax_Gy']:.2f}Gy | "
                    f"Parotid(L/R)={pl['Dmean_Gy']:.2f}/{pr['Dmean_Gy']:.2f}Gy"
                )

            print(
                f"  [{strat:15s}] CI={pm['CI_Paddick']:.3f} HI={pm['HI']:.3f} GI={pm['GI']:.2f} | "
                f"MU={dm.total_mu_per_fx:.0f} T_AFS={dm.total_delivery_afs_sec:.0f}s | {oar_brief}"
            )

            summary_rows.append({
                "Case": case.name,
                "Site": case.site,
                "PTV_cc": case.ptv_vol_cc(),
                "Rx_Gy": case.rx_gy,
                "Strategy": strat,
                "BEV_Cost_Mean": opt_cost if strat == "Seg20_OptColl" else (c0_cost if strat == "1Arc_Coll0" else c30_cost),
                "D98_Gy": pm["D98_Gy"],
                "D95_Gy": pm["D95_Gy"],
                "D50_Gy": pm["D50_Gy"],
                "D2_Gy": pm["D2_Gy"],
                "HI": pm["HI"],
                "CI_Paddick": pm["CI_Paddick"],
                "GI": pm["GI"],
                "Body_NT_Dmean_Gy": pm["Body_NT_Dmean_Gy"],
                "MU_per_fx": dm.total_mu_per_fx,
                "Delivery_AFS_sec": dm.total_delivery_afs_sec,
                "Delivery_Manual_sec": dm.total_delivery_manual_sec,
            })

            for oname, odict in plan.oar_metrics.items():
                row = {"Case": case.name, "Site": case.site, "Strategy": strat, "OAR": oname}
                row.update(odict)
                oar_rows.append(row)

            deliv_rows.append({
                "Case": case.name,
                "Site": case.site,
                "Strategy": strat,
                "N_Fields": dm.n_fields,
                "MU_per_fx": dm.total_mu_per_fx,
                "Mean_Aperture_cm2": dm.mean_aperture_area_cm2,
                "Mean_Leaf_Span_mm": dm.mean_leaf_span_mm,
                "Total_Coll_Slew_deg": dm.total_coll_slew_deg,
                "Beam_On_sec": dm.beam_on_sec,
                "Coll_Slew_sec": dm.coll_slew_sec,
                "AFS_Overhead_sec": dm.afs_overhead_sec,
                "Total_AFS_sec": dm.total_delivery_afs_sec,
                "Total_Manual_sec": dm.total_delivery_manual_sec,
            })

            # Cache doses for key representative cases + all cases for DVH plotting
            dose_cache[f"{case.name}__{strat}"] = plan.dose_3d_gy

        print(f"  Case elapsed: {time.time() - t_case:.1f} s")

    df_sum = pd.DataFrame(summary_rows)
    df_oar = pd.DataFrame(oar_rows)
    df_coll = pd.DataFrame(coll_rows)
    df_del = pd.DataFrame(deliv_rows)

    df_sum.to_csv(os.path.join(OUT_DIR, "summary_metrics.csv"), index=False)
    df_oar.to_csv(os.path.join(OUT_DIR, "oar_metrics.csv"), index=False)
    df_coll.to_csv(os.path.join(OUT_DIR, "collimator_trajectories.csv"), index=False)
    df_del.to_csv(os.path.join(OUT_DIR, "delivery_metrics.csv"), index=False)
    np.savez_compressed(os.path.join(OUT_DIR, "results_cache.npz"), **dose_cache)

    print(f"\n=== ALL 32 PLANS COMPLETED in {time.time() - t0_all:.1f} s ===")
    print("\n--- Cohort Mean Target & Delivery Summary ---")
    piv = df_sum.groupby(["Site", "Strategy"])[
        ["CI_Paddick", "HI", "GI", "Body_NT_Dmean_Gy", "MU_per_fx", "Delivery_AFS_sec"]
    ].mean()
    print(piv.round(3).to_string())

    # Paired statistical tests across all 8 cases: Seg20_OptColl vs baselines
    print("\n--- Paired Statistical Comparison (All 8 Cases: Seg20_OptColl vs Baselines) ---")
    for base in ["1Arc_Coll0", "1Arc_Coll30", "2Arc_Coll30_330"]:
        s_opt = df_sum[df_sum["Strategy"] == "Seg20_OptColl"].set_index("Case")
        s_bas = df_sum[df_sum["Strategy"] == base].set_index("Case")
        for col in ["CI_Paddick", "HI", "GI", "Body_NT_Dmean_Gy", "MU_per_fx"]:
            diff = s_opt[col] - s_bas[col]
            _, p_t = ttest_rel(s_opt[col], s_bas[col])
            try:
                _, p_w = wilcoxon(s_opt[col], s_bas[col])
            except ValueError:
                p_w = np.nan
            print(
                f"  vs {base:15s} | {col:16s}: delta={diff.mean():+.4f} "
                f"({100*diff.mean()/s_bas[col].mean():+.1f}%) | p_t={p_t:.4f}, p_w={p_w:.4f}"
            )


if __name__ == "__main__":
    main()
