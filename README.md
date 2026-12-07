# Automated 20°-Segmented Collimator Angle Optimization for Clinical TrueBeam VMAT

In-silico medical physics simulation and manuscript package evaluating 20°-segmented per-sector collimator angle optimization (18 contiguous sub-arcs across a 358° `181°–179°` TrueBeam full arc) versus fixed-collimator VMAT (`1Arc_Coll0`, `1Arc_Coll30`, and clinical `2Arc_Coll30_330`) across Prostate and Head-and-Neck cohorts.

## Project Structure
- `phantoms.py` — 8 voxelized 3D clinical phantoms (3.0 mm isotropic): 4 Prostate (78 Gy/39 fx) and 4 Head & Neck (70 Gy/35 fx).
- `mlc_physics.py` — Varian TrueBeam 6 MV Millennium 120 MLC geometry (5 mm central / 10 mm outer leaf rows), IEC 61217 BEV projection, 6 MV PDD & inverse-square attenuation, 1.8% MLC transmission, and 6.5% island-blocking dynamic transit leakage.
- `collimator_opt.py` — Automated 20°-sector BEV anatomy cost scoring across 36 collimator orientations (`0°–175°` in `5°` steps) + dynamic programming (Viterbi) trajectory optimization mapped to TrueBeam deliverable angles.
- `vmat_planner.py` — Sparse per-leaf-row sliding-window `L-BFGS-B` VMAT inverse planner with Bortfeld positive-variation MU calculation and PTV `D95% = 100% Rx` normalization.
- `delivery_model.py` — TrueBeam 6 MV (600 MU/min, 6°/s gantry, 15°/s collimator) Auto-Field Sequencing (AFS) and manual delivery time model.
- `run_benchmark.py` — Runs all 32 plans (8 cases × 4 VMAT strategies) and exports `summary_metrics.csv`, `oar_metrics.csv`, `collimator_trajectories.csv`, `delivery_metrics.csv`, and `results_cache.npz`.
- `analyze_and_plot.py` — Prints statistical tables and generates 300 DPI publication figures (`fig1`–`fig4`).
- `paper_draft.md` & `paper_draft.docx` (`md_to_docx.py`) — Complete publication-ready manuscript with embedded figures, Tables 1–4, References, and Appendix A.

## Quick Start
```bash
python run_benchmark.py
python analyze_and_plot.py
python md_to_docx.py
```
