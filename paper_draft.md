# Automated Segmented Collimator Angle Optimization for Clinical TrueBeam VMAT in Prostate and Head-and-Neck Radiotherapy: Dosimetric Gains, Optimal Sector Granularity, and Delivery Trade-Offs

## Abstract

**Purpose:** Continuous dynamic collimator rotation during volumetric modulated arc therapy (VMAT) reduces multileaf collimator (MLC) island blocking and improves organ-at-risk (OAR) sparing, but is not available in standard clinical mode on current Varian TrueBeam linear accelerators. We evaluate a clinically deliverable workaround that splits a single 358° full VMAT arc (181°–179°) into eighteen 20° contiguous sub-arcs with automatically optimized per-sector static collimator angles (`Seg20_OptColl`), and quantify its dosimetric gain and delivery trade-offs against fixed-collimator VMAT (`1Arc_Coll0`, `1Arc_Coll30`, and clinical two-arc `2Arc_Coll30_330`).

**Methods:** Eight voxelized 3D clinical phantoms (3.0 mm isotropic grid) were constructed across two anatomical sites: four prostate cases (78 Gy/39 fx: prostate-only control, prostate + seminal vesicles [SV], prostate + SV + bilateral pelvic lymph nodes, and asymmetric SV) and four head-and-neck (H&N) cases (70 Gy/35 fx: bilateral oropharynx, nasopharynx, larynx + bilateral neck, and unilateral tonsil). A 6 MV Varian TrueBeam Millennium 120 MLC (5 mm central / 10 mm outer leaves, 1.8% MLC transmission, 6.5% island-blocking dynamic transit leakage) was modeled in IEC 61217 coordinates. For `Seg20_OptColl`, each 20° sector (17 × 20° + 1 × 18°) was scored across 36 candidate collimator orientations (0°–175° in 5° steps) using a beam's-eye-view (BEV) anatomy cost combining OAR island-blocking area, OAR exposure, non-PTV gap area, and jaw compactness; the globally optimal 18-sector trajectory was solved via dynamic programming and mapped to TrueBeam deliverable angles. All 32 plans (8 cases × 4 strategies) were inversely optimized with identical per-leaf-row sliding-window L-BFGS-B objectives, normalized to PTV $D_{95\%} = 100\%\,D_{\text{Rx}}$, and evaluated for target conformity (Paddick CI), homogeneity (HI), OAR sparing, Bortfeld sliding-window monitor units (MU), and TrueBeam Auto-Field Sequencing (AFS) delivery time. To determine the optimal sector granularity and true collimator change frequency, an additional controlled sweep compared `10°` (36 sectors), `20°` (18 sectors), `30°` (12 sectors), `45°` (8 sectors), `60°` (6 sectors), and fixed `30°` on identical 36-control-point grids across four representative prostate and H&N cases. Finally, matching routine clinical two-arc practice, a dedicated **two-full-arc coplanar study** (24 plans across all 8 cases) evaluated `2Arc_Seg30_OptColl` (Arc 1 CW `12 × 30°` primary optimal + Arc 2 CCW `12 × 30°` complementary optimal enforcing $\ge 25^\circ$ Arc 1–Arc 2 separation and a $\ge 15^\circ$ oblique-angle floor) against `2Arc_Fixed0` and clinical `2Arc_Fixed30_330`.

**Results:** Automated 20°-sector collimator selection reduced mean BEV anatomy cost by 2.0%–27.8% vs. 0° and 6.2%–27.1% vs. 30°, with the largest reductions in concave bilateral H&N and prostate + SV geometries. Compared with fixed 0° single-arc VMAT (`1Arc_Coll0`), `Seg20_OptColl` yielded highly significant cohort-wide gains: Paddick CI increased by +18.3% (0.615 to 0.728, $p = 0.0001$), HI improved by -16.5% (0.405 to 0.338, $p = 0.015$), normal-tissue mean dose fell by -8.8% ($p = 0.008$), and sliding-window MUs dropped by -19.3% ($p = 0.0002$). Across prostate cases, rectal $D_{\text{mean}}$ fell by -16.8% (11.01 to 9.16 Gy), rectal $V_{50\text{Gy}}$ by -43.0% (4.07% to 2.32%), and bladder $D_{\text{mean}}$ by -13.1% (15.66 to 13.61 Gy). Across H&N cases, spinal cord $D_{\max}$ fell by -25.8% (25.87 to 19.20 Gy; up to -41.4% in nasopharynx), spinal cord $D_{\text{mean}}$ by -36.1%, and contralateral parotid $D_{\text{mean}}$ by -20.1%. Compared with clinical fixed 30° single-arc VMAT (`1Arc_Coll30`), `Seg20_OptColl` achieved modest cohort-mean improvements (+2.2% CI, -4.9% HI, -3.2% normal-tissue dose, -5.3% rectal $D_{\text{mean}}$, -14.0% cord $D_{\text{mean}}$), with pronounced gains in complex concave cases (`HN_Nasopharynx`: cord $D_{\max}$ -26.6%, parotids -16.6%; `Prostate_SV`: rectum $D_{\text{mean}}$ -13.5%). Critically, `Seg20_OptColl` matched standard clinical two-arc VMAT (`2Arc_Coll30_330`) in plan quality (CI 0.728 vs. 0.736, HI 0.338 vs. 0.347, all $p > 0.40$) while cutting MUs by -28.9% ($p = 0.0001$) and reducing TrueBeam AFS delivery time by -12.1% (381 s vs. 433 s). In the sector-width sweep (`10°–60°`), `20°` achieved peak absolute quality (CI 0.745, H&N cord $D_{\max}$ 19.26 Gy), `30°` formed the overall Pareto knee (CI 0.742, 332 s AFS), `45°` was optimal for prostate (rectum $D_{\text{mean}}$ 5.82 Gy, 285 s AFS), `10°` offered no dosimetric gain over `20°` while adding +56 s overhead, and `60°` suffered a sharp drop in H&N quality (CI 0.555, cord $D_{\max}$ 22.28 Gy). Plateau-merging analysis revealed that only **5–7 actual collimator changes** ($|\Delta\theta_c| \ge 10^\circ$, 6–8 merged sub-arcs) per 358° arc are required to capture virtually all dosimetric gains. In the **two-full-arc coplanar study**, `2Arc_Seg30_OptColl` significantly outperformed standard clinical `2Arc_Fixed30_330` across all 8 cases: Paddick CI increased by **+4.3%** (0.733 to 0.765, $p_t = 0.031$, $p_w = 0.039$), normal-tissue $D_{\text{mean}}$ decreased by **-3.7%** ($p_w = 0.039$), HI improved by -8.7%, MUs dropped by -2.1%, prostate rectal $D_{\text{mean}}$ fell in 4/4 cases (-10.7% mean: 9.24 to 8.25 Gy), and `HN_Nasopharynx` cord $D_{\max}$ fell by -25.8% (20.70 to 15.36 Gy) with +13.5% higher CI, at an AFS delivery overhead of +83 s (merged) over `2Arc_Fixed30_330`.

**Conclusion:** Splitting a full 358° TrueBeam VMAT arc into anatomy-optimized sub-arcs delivers substantial, statistically significant dosimetric and MU gains over non-rotated 0° VMAT and achieves two-arc-equivalent plan quality in a single arc with lower MU and shorter AFS delivery time. While `20°` maximizes complex H&N OAR sparing, **`30°` sectors (12 sub-arcs; 5–7 effective collimator changes after plateau merging)** represent the optimal clinical Pareto balance—and `45°` (8 sub-arcs; 5–6 changes) suffices for prostate—avoiding both the AFS time penalty of `10°` and the H&N quality cliff at `60°`. Extending `30°`-segmented complementary collimator optimization to **two coplanar full arcs** (`2Arc_Seg30_OptColl`) yields statistically significant conformity and normal-tissue sparing gains even over standard clinical two-arc (`30°/330°`) VMAT.

---

## 1. Introduction

Volumetric modulated arc therapy (VMAT) has become the standard of care for prostate and head-and-neck (H&N) radiotherapy due to its rapid delivery, high target conformity, and superior organ-at-risk (OAR) sparing compared with fixed-gantry intensity-modulated radiation therapy (IMRT) [1, 2]. In conventional clinical VMAT (e.g., Varian RapidArc), the multileaf collimator (MLC) leaves, gantry speed, and dose rate vary continuously during arc delivery, while the collimator angle remains fixed throughout each arc—typically set to 0°, or manually offset to $\pm 15^\circ\text{–}45^\circ$ (commonly 30° and 330° for dual-arc plans) to mitigate interleaf tongue-and-groove leakage stacking [1, 3].

A fundamental geometric limitation of fixed-collimator VMAT is the **island-blocking problem** [4–6]. When a concave, horseshoe-shaped, or bifurcated planning target volume (PTV)—such as a bilateral H&N target wrapping around the spinal cord and brainstem, or a prostate + seminal vesicles (SV) / pelvic nodal target wrapping around the rectum and bowel—is viewed in the beam's-eye view (BEV), two disconnected target lobes frequently project onto the same MLC leaf row with a critical OAR situated between them. Because each Millennium 120 MLC leaf pair can form only a single contiguous opening per control point, the leaves must either bridge across the intervening OAR (delivering unwanted transit dose) or sweep sequentially across each lobe (roughly doubling monitor units, increasing closed-leaf MLC transmission leakage across the OAR, and elevating modulation complexity) [4, 7]. Furthermore, the finite 5.0 mm leaf width of a standard Millennium 120 MLC imposes coarse stair-stepping perpendicular to the leaf-travel direction, whereas leaf ends provide continuous sub-millimeter conformity parallel to leaf travel [5, 8].

Several groups have investigated **dynamic collimator trajectory VMAT** (also termed collimator-rotated VMAT or CT-VMAT), demonstrating meaningful reductions in island blocking, OAR dose, and MUs in brain, H&N, and pelvic sites [5–11]. However, on **current clinical Varian TrueBeam linear accelerators** operating in standard clinical mode (outside Research/Developer Mode XML scripting), continuous dynamic collimator rotation during VMAT beam-on is not supported by commercial treatment planning and delivery workflows.

A practical, immediately deliverable alternative on any current clinical TrueBeam is **segmented collimator-rotated VMAT**: dividing a standard 358° full arc (`181° → 179°` clockwise) into **18 contiguous 20° sub-arcs** (17 sectors of 20° plus 1 final sector of 18°), automatically selecting the anatomy-optimal static collimator angle for each 20° sector, and delivering the sequence via Varian Auto-Field Sequencing (AFS) [12, 13]. Despite the intuitive appeal of this approach, two key clinical questions remain:

1. **How much dosimetric gain** does 20°-segmented per-sector collimator optimization actually provide over regular fixed-collimator delivery—both against a non-rotated 0° baseline (`1Arc_Coll0`) and against standard clinical fixed 30° single-arc (`1Arc_Coll30`) and 30°/330° two-arc (`2Arc_Coll30_330`) VMAT?
2. **Which patient anatomies benefit most**, and what is the **operational delivery time and MU trade-off** of 18 sub-arc transitions on a standard TrueBeam?

In this study, we build a first-principles 3D Varian TrueBeam 6 MV Millennium 120 MLC simulation and inverse planning framework to systematically benchmark 20°-segmented collimator-optimized VMAT across a diverse cohort of prostate and H&N anatomies.

---

## 2. Materials and Methods

### 2.1 Synthetic Clinical Prostate and Head-and-Neck Phantom Cohort
Eight 3D anatomical phantoms were generated on an isotropic 3.0 mm voxel grid in IEC 61217 patient coordinates ($x$: Left/Right, $y$: Anterior/Posterior, $z$: Superior/Inferior, isocenter at origin), representing clinical target and OAR volumes across two primary VMAT disease sites (Table 1):

- **Prostate Cohort (4 cases, $D_{\text{Rx}} = 78\text{ Gy}$ in 39 fractions, 2.0 Gy/fx; grid $88 \times 72 \times 60$):**
  1. `Prostate_Simple` (PTV = 57.3 cm³): Convex prostate-only low-risk control abutting anterior bladder (114.5 cm³), posterior rectum (86.0 cm³), and bilateral femoral heads (191.3 cm³).
  2. `Prostate_SV` (PTV = 93.4 cm³): Prostate plus bilateral seminal vesicles forming a posterior concavity around the anterior rectal wall.
  3. `Prostate_PelvicNodes` (PTV = 242.4 cm³): High-risk prostate + SV + bilateral pelvic lymph node chains and presacral nodes forming a bifurcated U-shaped volume enclosing rectum, bladder, and bowel bag (72.4 cm³).
  4. `Prostate_AsymSV` (PTV = 100.3 cm³): Prostate with asymmetric extended seminal vesicles closely abutting rectum and superior bowel bag.
- **Head-and-Neck Cohort (4 cases, $D_{\text{Rx}} = 70\text{ Gy}$ in 35 fractions, 2.0 Gy/fx; grid $68 \times 68 \times 64$):**
  5. `HN_Oropharynx_Bilat` (PTV = 231.3 cm³): Classic bilateral horseshoe target wrapping around spinal cord (31.6 cm³) and brainstem (19.3 cm³), flanked by left/right parotid glands (21.3 cm³ each) and oral cavity (38.9 cm³).
  6. `HN_Nasopharynx` (PTV = 174.9 cm³): Superiorly shifted concave PTV tightly abutting brainstem, spinal cord, and bilateral parotids.
  7. `HN_Larynx_BilatNeck` (PTV = 189.4 cm³): Inferiorly shifted larynx + bilateral neck horseshoe around the spinal cord.
  8. `HN_Unilateral_Tonsil` (PTV = 116.1 cm³): Asymmetric unilateral tonsillar and ipsilateral neck PTV abutting ipsilateral parotid, oral cavity, and spinal cord.

### 2.2 Varian TrueBeam 6 MV Millennium 120 MLC Physics Model
All plans were modeled for a standard **Varian TrueBeam 6 MV flattened beam** (maximum dose rate 600 MU/min, maximum gantry speed $6.0^\circ/\text{s}$, maximum collimator speed $15.0^\circ/\text{s}$) equipped with a **Millennium 120 MLC** at $\text{SAD} = 1000\text{ mm}$:
- **Exact leaf geometry:** 60 leaf pairs spanning 400 mm along the BEV $Y$-axis, comprising 40 central leaf pairs of **5.0 mm width** ($y \in [-100, +100]\text{ mm}$) and 20 outer leaf pairs of **10.0 mm width** ($y \in [-200, -100]$ and $[+100, +200]\text{ mm}$).
- **IEC 61217 BEV projection:** For gantry angle $\theta_g$ and collimator angle $\theta_c$, the beam central axis is $\hat{\mathbf{b}} = (-\sin\theta_g, -\cos\theta_g, 0)$, the leaf-travel axis is $\hat{\mathbf{u}} = \cos\theta_c\,\hat{\mathbf{u}}_0 + \sin\theta_c\,\hat{\mathbf{v}}_0$, and the leaf-stacking axis is $\hat{\mathbf{v}} = -\sin\theta_c\,\hat{\mathbf{u}}_0 + \cos\theta_c\,\hat{\mathbf{v}}_0$, where $\hat{\mathbf{u}}_0 = (\cos\theta_g, -\sin\theta_g, 0)$ and $\hat{\mathbf{v}}_0 = (0, 0, 1)$.
- **Radiological depth and 6 MV PDD:** For every body voxel at each gantry angle, physical radiological depth $d(\mathbf{r})$ from the body entry surface was computed via 4 mm ray-casting. Depth attenuation combined 6 MV buildup ($d_{\max} = 15\text{ mm}$), exponential attenuation ($\mu_{6\text{MV}} = 0.0052\text{ mm}^{-1}$), and inverse-square scaling $(1000 / (1000 + s))^2$.
- **Per-leaf-row sliding-window fluence & island-blocking physics:** To model clinical VMAT modulation faithfully while preserving exact Millennium 120 geometric constraints, each active leaf row $j$ was discretized along BEV $Y$ to its physical 5.0 mm / 10.0 mm leaf edges ($\sigma_y = 2.2\text{ mm}$ lateral penumbra) and partitioned along leaf-travel axis $X$ into 12.0 mm deliverable sliding-window segments ($\sigma_x = 2.4\text{ mm}$ leaf-end penumbra, 4.5 mm PTV BEV margin). Inside the tracked jaw opening of each active row, closed leaves transmitted $\tau_{\text{MLC}} = 1.8\%$ average direct + interleaf leakage. Critically, whenever a leaf row $j$ contained two or more disjoint PTV islands separated by $>6.0\text{ mm}$ (island blocking), dynamic leaf sweeping across the intervening gap incurred an additional $\tau_{\text{IB}} = 6.5\%$ dynamic leaf-gap and transit leakage across the gap.

### 2.3 Automated 20°-Sector Collimator Angle Optimization
A standard 358° full TrueBeam VMAT arc (`181° → 179°` CW) was divided into **18 contiguous sub-arcs** ($s = 1, \dots, 18$): 17 sectors of 20° (`181°–201°`, `201°–221°`, ..., `141°–161°`) plus 1 final sector of 18° (`161°–179°`). For each sector $s$ and each of 36 candidate collimator orientations $\theta_c \in \{0^\circ, 5^\circ, \dots, 175^\circ\}$ (spanning all unique orientations by $180^\circ$ MLC symmetry), the Millennium 120 BEV anatomy cost $C_s(\theta_c)$ was averaged over two interior control points:

$$C_s(\theta_c) = 3.5\,\frac{A_{\text{OAR,IB}}}{A_{\text{PTV}}} + 1.4\,\frac{A_{\text{OAR,exp}}}{A_{\text{PTV}}} + 1.2\,\frac{A_{\text{gap,IB}}}{A_{\text{PTV}}} + 0.15\,\frac{A_{\text{jaw}}}{A_{\text{PTV}}}$$

where $A_{\text{PTV}}$ is the projected PTV area, $A_{\text{OAR,IB}}$ is the clinical-priority-weighted OAR area trapped strictly between disjoint PTV islands in the same leaf row, $A_{\text{OAR,exp}}$ is the total weighted OAR area exposed within the minimal conformal single-opening MLC aperture, $A_{\text{gap,IB}}$ is the non-PTV island-blocking gap area, and $A_{\text{jaw}}$ is the tracked jaw bounding-box area.

To balance per-sector anatomical optimality against collimator slewing time between consecutive 20° sub-arcs, the 18-sector collimator sequence $\{\theta_{c,1}^*, \dots, \theta_{c,18}^*\}$ was solved globally via **dynamic programming (Viterbi algorithm)**:

$$\min_{\{\theta_{c,s}\}} \left[\sum_{s=1}^{18} C_s(\theta_{c,s}) + \lambda_{\text{slew}} \sum_{s=1}^{17} \frac{\Delta_{\bmod 180}(\theta_{c,s+1}, \theta_{c,s})}{90^\circ}\right]$$

with $\lambda_{\text{slew}} = 0.04$. Each optimal orientation was then mapped to its equivalent TrueBeam IEC 61217 deliverable collimator angle in $[0^\circ, 175^\circ] \cup [185^\circ, 360^\circ)$ (avoiding the TrueBeam $175^\circ\text{–}185^\circ$ mechanical overtravel deadzone) minimizing mechanical rotation between consecutive sectors.

### 2.4 Competing VMAT Strategies and Inverse Optimization
Four TrueBeam VMAT strategies were planned identically on all 8 cases (32 plans total):
1. **`1Arc_Coll0`**: Single 358° arc (`181° → 179°`), fixed collimator $\theta_c = 0^\circ$ (no collimator rotation reference).
2. **`1Arc_Coll30`**: Single 358° arc (`181° → 179°`), fixed clinical collimator $\theta_c = 30^\circ$.
3. **`2Arc_Coll30_330`**: Standard clinical two-arc VMAT (`181° → 179°` CW at $30^\circ$ plus `179° → 181°` CCW at $330^\circ$).
4. **`Seg20_OptColl`**: Proposed 358° arc split into 18 contiguous 20° sub-arcs with automatically optimized per-sector collimator angles $\{\theta_{c,s}^*\}$.

Each 20° sector was sampled at two control points (36 gantry angles for single-arc and `Seg20_OptColl` plans; 72 gantry angles for `2Arc_Coll30_330`). Non-negative segment weights $\mathbf{w} \ge 0$ were optimized via bounded `L-BFGS-B` using an identical clinical asymmetric quadratic objective across all strategies: high-priority PTV coverage ($1.015\,D_{\text{Rx}}$) and homogeneity ($1.045\,D_{\text{Rx}}$), serial OAR maximum-dose penalties (spinal cord, brainstem, femoral heads), parallel OAR mean and high-dose shoulder penalties (rectum, bladder, bowel bag, parotids, oral cavity), a decaying 3–18 mm normal-tissue conformity ring, outer low-dose spill control ($>18\text{ mm}$), and mild L2 fluence regularization. Full 3D doses were reconstructed on 100% of body voxels and normalized identically to **PTV $D_{95\%} = 100\%\,D_{\text{Rx}}$**.

### 2.5 Monitor Units, Delivery Time, and Statistical Analysis
Per-fraction Monitor Units were computed directly from the optimized leaf-row fluence profiles via the **Bortfeld sliding-window total-positive-variation theorem** [14]: for each control point and active leaf row $j$, the minimum deliverable MU equals the sum of rising fluence edges across leaf-travel $X$ (dropping to zero across island-blocking gaps $>3\text{ mm}$, thereby naturally capturing the $\sim 2\times$ MU penalty of island-blocked rows), scaled by the empirical 6 MV aperture output factor $S_{cp}(A_{\text{eq}})$. TrueBeam delivery time per fraction was modeled as the sum of:
- **Beam-on & gantry sweep:** $\sum_f \max(\Delta\theta_{g,f} / 6.0^\circ/\text{s},\; \text{MU}_f / 10.0\text{ MU/s})$
- **Collimator slew:** $\sum_{f=2}^{N_f} |\Delta\theta_{c,f}| / 15.0^\circ/\text{s}$
- **Inter-field mode-up:** 2.5 s per sub-arc transition under Varian Auto-Field Sequencing (AFS), with manual sequencing (8.0 s/transition) also computed for reference.

Plan quality was evaluated via Paddick Conformity Index $\text{CI}_{\text{Paddick}} = TV_{\text{PIV}}^2 / (TV \cdot PIV)$ [15], Homogeneity Index $\text{HI} = (D_{2\%} - D_{98\%}) / D_{50\%}$ [16], Gradient Index $\text{GI} = V_{50\%}/V_{100\%}$, body normal-tissue $D_{\text{mean}}$, and site-specific QUANTEC OAR metrics [17]. Paired two-tailed $t$-tests and Wilcoxon signed-rank tests compared `Seg20_OptColl` against each baseline across all 8 cases ($\alpha = 0.05$).

### 2.6 Sector-Width Granularity and Collimator Change-Frequency Sweep
To determine the optimal sector angular width and minimum required collimator update frequency across a 358° arc, a controlled parametric sweep was conducted across five sector widths—**`10°` (36 nominal sub-arcs), `20°` (18 sub-arcs), `30°` (12 sub-arcs), `45°` (8 sub-arcs), and `60°` (6 sub-arcs)**—plus the `Fixed 30°` (1 arc) baseline on four representative cases (`Prostate_Simple`, `Prostate_SV`, `HN_Oropharynx_Bilat`, and `HN_Nasopharynx`). All six configurations shared the **exact same 36 gantry control points** (uniform ~10° spacing across `181° → 179°` CW) and identical L-BFGS-B optimization objectives so that collimator update granularity was the sole independent variable. For each sector width, we recorded both nominal sub-arc count and **effective collimator change frequency**—defined as the number of sector transitions where $|\Delta\theta_c| \ge 10^\circ$, yielding the corresponding **merged-plateau field count** and TrueBeam AFS delivery time if adjacent sectors sharing the same collimator orientation are merged into a single sub-arc.

### 2.7 Two-Full-Arc Coplanar Complementary 30°-Sector Optimization
Because most clinical TrueBeam prostate and H&N VMAT plans are delivered using **two coplanar full arcs** (`Arc 1: 181° → 179°` CW and `Arc 2: 179° → 181°` CCW), we extended our Pareto-optimal `30°` segmentation (`11 × 30° + 1 × 28° = 12` sectors per arc, 36 control points per arc, 72 control points total) to a dedicated two-arc comparison across all 8 cases (24 two-arc plans):
1. **`2Arc_Fixed0`**: Arc 1 CW at `0°` + Arc 2 CCW at `0°`.
2. **`2Arc_Fixed30_330`**: Standard clinical dual-arc VMAT (Arc 1 CW at `30°` + Arc 2 CCW at `330°`).
3. **`2Arc_Seg30_OptColl`**: Arc 1 CW assigned the primary `12 × 30°` anatomy-optimal trajectory (incorporating a $\ge 15^\circ$ oblique-angle penalty to suppress coplanar `0°` interleaf-leakage stacking), and Arc 2 CCW solved via Viterbi DP in reverse (CCW) delivery order subject to a **complementary separation constraint** $\Delta_{\bmod 180}(\theta_{c,s}^{(2)}, \theta_{c,s}^{(1)}) \ge 25^\circ$ in every sector $s$. This guarantees orthogonal leaf-edge sampling and leakage decorrelation between the two arcs while adapting both arcs to patient anatomy.

---

## 3. Results

### 3.1 BEV Island-Blocking Reduction and Automated Collimator Trajectories
Figure 1 illustrates the geometric mechanism of island-blocking elimination in `HN_Nasopharynx` at gantry $0^\circ$ (AP) and displays the automated 18-sector collimator trajectories for all 8 cases. At $\theta_c = 0^\circ$ (Fig. 1A), horizontal 5 mm Millennium 120 leaf rows span simultaneously across the left and right neck PTV lobes with the spinal cord and brainstem trapped directly between them. Rotating to the optimizer-selected orientation ($255^\circ / 75^\circ$, Fig. 1B) aligns the leaf-travel axis nearly parallel to the cord/brainstem interface, allowing dedicated leaf pairs to close over the spinal cord while adjacent leaf pairs conform cleanly to both PTV lobes.

Across the 8-case cohort, `Seg20_OptColl` reduced the 18-sector mean BEV anatomy cost by **2.0%–27.8%** relative to fixed $0^\circ$ and **6.2%–27.1%** relative to fixed $30^\circ$ (Table 1). Consistent with anatomical geometry, the largest BEV cost reductions occurred in concave bilateral H&N targets (`HN_Larynx_BilatNeck`: -27.8% vs. 0°; `HN_Nasopharynx`: -19.9% vs. 0° and -21.9% vs. 30°; `HN_Oropharynx_Bilat`: -27.1% vs. 30°) and concave prostate + SV geometries (`Prostate_AsymSV`: -14.8% vs. 0°; `Prostate_SV`: -13.9% vs. 0°), whereas the convex `Prostate_Simple` control (-4.4% vs. 0°) and asymmetric `HN_Unilateral_Tonsil` (-2.0% vs. 0°) showed minimal geometric island blocking.

![Figure 1: BEV Island-Blocking Geometry and Automated 18-Sector Collimator Trajectories](fig1_concept_trajectories.png)
*Figure 1. (A) Beam's-eye-view projection of `HN_Nasopharynx` at gantry $0^\circ$ with fixed collimator $0^\circ$, showing horizontal 5 mm Millennium 120 leaf rows forced to bridge across the spinal cord and brainstem. (B) Optimal collimator orientation ($255^\circ/75^\circ$) aligning leaf rows so dedicated leaf pairs shield the spinal cord/brainstem. (C, D) Automated 18-sector collimator trajectories (plotted modulo $180^\circ$) across the 4 prostate and 4 H&N cases relative to the fixed $30^\circ$ clinical baseline.*

**Table 1. Cohort Anatomical Characteristics and 18-Sector Mean BEV Anatomy Cost Reduction**

| Case | Site | PTV (cm³) | Rx (Gy) | BEV Cost (0°) | BEV Cost (30°) | BEV Cost (Seg20) | Reduction vs. 0° | Reduction vs. 30° |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Prostate_Simple` | Prostate | 57.3 | 78 | 3.23 | 3.29 | 3.09 | -4.4% | -6.2% |
| `Prostate_SV` | Prostate | 93.4 | 78 | 4.44 | 4.14 | 3.82 | -13.9% | -7.7% |
| `Prostate_PelvicNodes` | Prostate | 242.4 | 78 | 5.90 | 6.91 | 5.56 | -5.9% | -19.6% |
| `Prostate_AsymSV` | Prostate | 100.3 | 78 | 4.85 | 4.66 | 4.14 | -14.8% | -11.3% |
| `HN_Oropharynx_Bilat` | H&N | 231.3 | 70 | 6.39 | 7.64 | 5.57 | -12.8% | -27.1% |
| `HN_Nasopharynx` | H&N | 174.9 | 70 | 7.40 | 7.59 | 5.93 | -19.9% | -21.9% |
| `HN_Larynx_BilatNeck` | H&N | 189.4 | 70 | 3.79 | 3.39 | 2.74 | -27.8% | -19.1% |
| `HN_Unilateral_Tonsil` | H&N | 116.1 | 70 | 3.78 | 3.95 | 3.71 | -2.0% | -6.2% |

---

### 3.2 Target Conformity, Homogeneity, and Normal-Tissue Dose
Cohort-averaged target dosimetry and paired statistical comparisons across all 8 cases are summarized in Table 2 and Figure 4A.

- **Versus `1Arc_Coll0` (no collimator rotation):** `Seg20_OptColl` produced large, statistically significant improvements in every target and integral-dose metric across **8 of 8 cases**:
  - **Paddick CI** improved by **+18.3%** overall (Prostate: $0.652 \to 0.768$; H&N: $0.578 \to 0.688$; $p_t = 0.0001$, $p_w = 0.0078$).
  - **Homogeneity Index (HI)** improved by **-16.5%** overall (Prostate: $0.336 \to 0.283$; H&N: $0.473 \to 0.392$; $p_t = 0.0148$, $p_w = 0.0156$).
  - **Normal-tissue mean dose** decreased by **-1.02 Gy (-8.8%)** overall (Prostate: $9.11 \to 8.64\text{ Gy}$; H&N: $13.96 \to 12.40\text{ Gy}$; $p_t = 0.0198$, $p_w = 0.0078$).
- **Versus `1Arc_Coll30` (standard clinical 1-arc):** `Seg20_OptColl` achieved modest mean improvements across the full cohort (+2.2% CI, -4.9% HI, -3.2% normal-tissue $D_{\text{mean}}$; $p > 0.14$), outperforming `1Arc_Coll30` in **5 of 8 cases** (`Prostate_Simple`, `Prostate_SV`, `Prostate_AsymSV`, `HN_Oropharynx_Bilat`, `HN_Nasopharynx`, and `HN_Larynx_BilatNeck` on CI/cord). In `HN_Nasopharynx`, `Seg20_OptColl` raised CI from 0.522 to 0.582 (+11.5%) and reduced HI from 0.552 to 0.417 (-24.5%). Conversely, in `Prostate_PelvicNodes` and `HN_Unilateral_Tonsil`, `1Arc_Coll30` slightly outperformed `Seg20_OptColl` (CI 0.644 vs. 0.590 and 0.730 vs. 0.674) because the unconstrained BEV optimizer chose near-0° angles for multiple lateral sectors along vertical nodal chains (see Discussion).
- **Versus `2Arc_Coll30_330` (standard clinical 2-arc):** `Seg20_OptColl` achieved **statistically indistinguishable target quality** in a single arc (CI: $0.728$ vs. $0.736$, $p = 0.67$; HI: $0.338$ vs. $0.347$, $p = 0.66$; normal-tissue $D_{\text{mean}}$: $10.52$ vs. $10.62\text{ Gy}$, $p = 0.62$).

**Table 2. Cohort-Mean Target Quality, Normal-Tissue Dose, and Delivery Metrics (All 8 Cases)**

| Site | Strategy | Paddick CI | HI | GI | Body NT $D_{\text{mean}}$ (Gy) | MU Index / fx | AFS Time (s) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Prostate (n=4)** | `1Arc_Coll0` | 0.652 | 0.336 | 4.26 | 9.11 | 4027 | 403 |
| | `1Arc_Coll30` | 0.751 | 0.300 | 4.37 | 8.75 | 3300 | 330 |
| | `2Arc_Coll30_330` | 0.777 | 0.294 | 4.47 | 8.63 | 4578 | 464 |
| | `Seg20_OptColl` | **0.768** | **0.283** | 4.41 | **8.64** | **3199** | **391** |
| **H&N (n=4)** | `1Arc_Coll0` | 0.578 | 0.473 | 2.63 | 13.96 | 3501 | 350 |
| | `1Arc_Coll30` | 0.673 | 0.410 | 2.79 | 12.97 | 2867 | 287 |
| | `2Arc_Coll30_330` | 0.694 | 0.399 | 2.76 | 12.60 | 3961 | 403 |
| | `Seg20_OptColl` | **0.688** | **0.392** | 2.70 | **12.40** | **2873** | **371** |
| **Paired $p$ (n=8)** | `Seg20` vs. `0°` | **0.0001** (+18.3%) | **0.015** (-16.5%) | 0.020 | **0.020** (-8.8%) | **0.0002** (-19.3%) | 0.79 (+1.2%) |
| | `Seg20` vs. `30°` | 0.356 (+2.2%) | 0.405 (-4.9%) | 0.745 | 0.171 (-3.2%) | 0.385 (-1.5%) | **<0.001** (+23.6%) |
| | `Seg20` vs. `2-Arc` | 0.672 (-1.1%) | 0.658 (-2.6%) | 0.408 | 0.616 (-0.9%) | **0.0001** (-28.9%) | **0.004** (-12.1%) |

---

### 3.3 Prostate and Head-and-Neck OAR Sparing
Axial isodose distributions and dose-difference maps (`Seg20_OptColl − 1Arc_Coll0`) for representative `Prostate_SV` and `HN_Nasopharynx` cases are shown in Figure 2, with corresponding DVH curves in Figure 3 and full cohort-averaged OAR metrics in Table 3.

In the **Prostate cohort** (n = 4), `Seg20_OptColl` achieved the lowest cohort-mean **Rectum $D_{\text{mean}}$ (9.16 Gy)**, **Rectum $D_{2\text{cc}}$ (46.38 Gy)**, **Rectum $V_{50\text{Gy}}$ (2.32%)**, **Bladder $D_{2\text{cc}}$ (51.31 Gy)**, **Bladder $V_{65\text{Gy}}$ (0.21%)**, and **Femoral Heads $D_{\text{mean}}$ (8.55 Gy)** of all four strategies—including matching or slightly outperforming `2Arc_Coll30_330` on rectal sparing. Relative to `1Arc_Coll0`, `Seg20_OptColl` reduced rectal $D_{\text{mean}}$ by -16.8%, rectal $V_{50\text{Gy}}$ by -43.0%, and bladder $D_{\text{mean}}$ by -13.1%. In `Prostate_SV` specifically, rectal $D_{\text{mean}}$ dropped from 11.54 Gy (`1Arc_Coll0`) and 9.70 Gy (`1Arc_Coll30`) to **8.39 Gy** (-27.3% vs. 0°, -13.5% vs. 30°), while rectal $V_{50\text{Gy}}$ dropped from 5.1% to **2.1%**.

In the **Head-and-Neck cohort** (n = 4), `Seg20_OptColl` achieved the lowest cohort-mean **Spinal Cord $D_{\text{mean}}$ (6.40 Gy)**, **Spinal Cord $D_{2\text{cc}}$ (12.92 Gy)**, **Brainstem $D_{\text{mean}}$ (3.03 Gy)**, **Parotid-R $V_{26\text{Gy}}$ (12.90%)**, and **Oral Cavity $D_{\max}$ (49.06 Gy)** of all four strategies. Relative to `1Arc_Coll0`, spinal cord $D_{\max}$ fell by -25.8% (25.87 to 19.20 Gy), spinal cord $D_{\text{mean}}$ by -36.1%, and parotid $D_{\text{mean}}$ by -16.2% (left) and -20.1% (right). The single largest clinical gain occurred in `HN_Nasopharynx`, where `Seg20_OptColl` reduced spinal cord $D_{\max}$ from 29.58 Gy (`1Arc_Coll0`), 23.63 Gy (`1Arc_Coll30`), and 20.62 Gy (`2Arc_Coll30_330`) down to **17.34 Gy** (-41.4% vs. 0°, -26.6% vs. 30°, -15.9% vs. 2-Arc), while simultaneously reducing mean bilateral parotid dose from 25.46 Gy (`0°`) and 21.14 Gy (`30°`) to **17.63 Gy** (-30.8% vs. 0°, -16.6% vs. 30°).

![Figure 2: Axial Isodose and Dose-Difference Maps for Prostate + SV and H&N Nasopharynx](fig2_isodose_comparison.png)
*Figure 2. Axial dose distributions across all four TrueBeam VMAT strategies and dose-difference map (`Seg20_OptColl − 1Arc_Coll0`, blue = dose reduction) for `Prostate_SV` (top, $z = +13.5\text{ mm}$) and `HN_Nasopharynx` (bottom, $z = +13.5\text{ mm}$). White: PTV; cyan: rectum / spinal cord; yellow: bladder; green: parotids. Deep blue sparing pockets appear directly inside the rectal concavity and spinal cord/parotid regions.*

![Figure 3: Clinical DVH Comparison for Representative Prostate and H&N Cases](fig3_dvh_comparison.png)
*Figure 3. Cumulative dose-volume histograms (DVHs) for (A) `Prostate_SV` ($D_{\text{Rx}} = 78\text{ Gy}$) and (B) `HN_Nasopharynx` ($D_{\text{Rx}} = 70\text{ Gy}$) across all four VMAT techniques normalized to PTV $D_{95\%} = 100\%\,D_{\text{Rx}}$. `Seg20_OptColl` (thick red) achieves the steepest PTV homogeneity shoulder and lowest rectal, spinal cord, and parotid doses.*

**Table 3. Cohort-Averaged OAR Dosimetric Metrics Across All Four TrueBeam VMAT Strategies**

| Site / OAR | Metric | `1Arc_Coll0` | `1Arc_Coll30` | `2Arc_Coll30_330` | `Seg20_OptColl` | $\Delta$ vs. 0° | $\Delta$ vs. 30° |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Prostate (n=4)** | | | | | | | |
| Rectum | $D_{\text{mean}}$ (Gy) | 11.01 | 9.67 | 9.22 | **9.16** | -16.8% | -5.3% |
| Rectum | $D_{2\text{cc}}$ (Gy) | 53.84 | 48.99 | 47.71 | **46.38** | -13.9% | -5.3% |
| Rectum | $V_{50\text{Gy}}$ (%) | 4.07 | 2.61 | 2.41 | **2.32** | -43.0% | -11.1% |
| Bladder | $D_{\text{mean}}$ (Gy) | 15.66 | 13.74 | **13.16** | 13.61 | -13.1% | -0.9% |
| Bladder | $D_{2\text{cc}}$ (Gy) | 58.70 | 53.46 | 52.25 | **51.31** | -12.6% | -4.0% |
| Bladder | $V_{50\text{Gy}}$ (%) | 4.00 | 2.59 | **2.36** | 2.38 | -40.5% | -8.1% |
| Femoral Heads | $D_{\text{mean}}$ (Gy) | 9.06 | 9.02 | 8.58 | **8.55** | -5.6% | -5.2% |
| **H&N (n=4)** | | | | | | | |
| Spinal Cord | $D_{\text{mean}}$ (Gy) | 10.01 | 7.44 | 7.16 | **6.40** | -36.1% | -14.0% |
| Spinal Cord | $D_{\max}$ (Gy) | 25.87 | 20.09 | **19.01** | 19.20 | -25.8% | -4.4% |
| Spinal Cord | $D_{2\text{cc}}$ (Gy) | 21.55 | 14.52 | 13.69 | **12.92** | -40.0% | -11.0% |
| Brainstem | $D_{\text{mean}}$ (Gy) | 3.64 | 3.33 | 3.46 | **3.03** | -16.8% | -9.0% |
| Brainstem | $D_{\max}$ (Gy) | 20.75 | 18.36 | **17.95** | 18.96 | -8.6% | +3.3% |
| Parotid-L | $D_{\text{mean}}$ (Gy) | 19.14 | 15.56 | **15.26** | 16.04 | -16.2% | +3.1% |
| Parotid-R | $D_{\text{mean}}$ (Gy) | 14.84 | 12.56 | **11.81** | 11.85 | -20.1% | -5.7% |
| Parotid-R | $V_{26\text{Gy}}$ (%) | 25.42 | 15.69 | 13.44 | **12.90** | -49.3% | -17.8% |
| Oral Cavity | $D_{\max}$ (Gy) | 56.82 | 54.21 | 51.18 | **49.06** | -13.7% | -9.5% |

---

### 3.4 Monitor Units and TrueBeam Delivery Efficiency
Table 4 and Figure 4C–D detail the mechanical and operational trade-offs on a clinical 6 MV TrueBeam (600 MU/min). Eliminating island blocking reduced Bortfeld sliding-window MU by **-19.3%** vs. `1Arc_Coll0` ($p = 0.0002$) and **-28.9%** vs. `2Arc_Coll30_330` ($p = 0.0001$), while also shrinking mean tracked jaw aperture area by **-17.8%** compared with `1Arc_Coll30` ($79.2\text{ cm}^2$ vs. $96.4\text{ cm}^2$).

Across 18 sub-arcs, `Seg20_OptColl` required a cohort mean of $522.5^\circ$ cumulative collimator rotation ($34.8\text{ s}$ at $15^\circ/\text{s}$) plus $42.5\text{ s}$ of AFS inter-field verification overhead ($17 \times 2.5\text{ s}$), yielding a total per-fraction TrueBeam AFS delivery time of **380.9 s (6.3 min)**. This adds **+72.6 s (+23.6%)** relative to single-arc `1Arc_Coll30` (308.3 s / 5.1 min), but remains **52.6 s (-12.1%) faster than standard clinical two-arc `2Arc_Coll30_330`** (433.5 s / 7.2 min). Without AFS (manual mode-up at 8.0 s/field), `Seg20_OptColl` rises to 474.4 s (7.9 min), exceeding two-arc delivery by 35.4 s.

![Figure 4: Cohort-Wide Conformity, OAR Sparing, MU Efficiency, and TrueBeam Delivery Time](fig4_cohort_gains_delivery.png)
*Figure 4. Cohort-wide comparison across all 8 clinical cases: (A) Paddick Conformity Index, (B) site-stratified mean critical OAR metrics, (C) Bortfeld sliding-window MU index per fraction, and (D) stacked TrueBeam 6 MV delivery time breakdown under Auto-Field Sequencing (AFS).*

**Table 4. TrueBeam 6 MV Delivery Time, Collimator Slew, and Aperture Geometry (Cohort Mean, n=8)**

| Strategy | Fields | MU Index / fx | Mean Aperture (cm²) | Collimator Slew (°) | Beam-On (s) | Slew Time (s) | AFS Overhead (s) | Total AFS Time (s) | Manual Time (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1Arc_Coll0` | 1 | 3764 | 70.5 | 0.0 | 376.4 | 0.0 | 0.0 | 376.4 (6.3 min) | 376.4 |
| `1Arc_Coll30` | 1 | 3083 | 96.4 | 0.0 | 308.3 | 0.0 | 0.0 | **308.3 (5.1 min)** | 308.3 |
| `2Arc_Coll30_330` | 2 | 4270 | 96.3 | 60.0 | 427.0 | 4.0 | 2.5 | 433.5 (7.2 min) | 439.0 |
| `Seg20_OptColl` | 18 | **3036** | 79.2 | 522.5 | **303.6** | 34.8 | 42.5 | 380.9 (6.3 min) | 474.4 |

---

### 3.5 Optimal Sector Width (`10°–60°`) and Collimator Change Frequency
Figure 5 and Table 5 summarize the controlled sector-width and change-frequency sweep across `10°`, `20°`, `30°`, `45°`, `60°`, and `Fixed 30°` on identical 36-control-point grids (24 plans across 2 Prostate and 2 H&N cases):

- **`20°` (18 sub-arcs) maximizes absolute plan quality:** Achieved the highest cohort-mean Paddick CI (`0.745`), lowest normal-tissue mean dose (`10.35 Gy`), lowest sliding-window MU (`2789`), and lowest H&N spinal cord $D_{\max}$ (`19.26 Gy` vs. `22.40 Gy` for `Fixed 30°`).
- **`10°` (36 sub-arcs) provides zero dosimetric gain over `20°`:** Despite doubling nominal sub-arcs from 18 to 36 (15.5 effective collimator changes), `10°` showed no improvement in CI (`0.739` vs. `0.745`), Prostate rectum $D_{\text{mean}}$ (`6.06` vs. `6.02 Gy`), or H&N cord $D_{\max}$ (`20.05` vs. `19.26 Gy`), while adding **+56.0 s** of TrueBeam AFS delivery overhead (`413 s` vs. `357 s`).
- **`30°` (12 sub-arcs) forms the overall clinical Pareto knee:** Retained **99.6% of `20°`'s conformity** (`CI = 0.742`), matched HI (`0.327` vs. `0.328`) and Prostate rectal sparing (`6.00` vs. `6.02 Gy`), and remained within `0.40 Gy` on H&N cord $D_{\max}$ (`19.66 Gy`), while cutting sub-arcs by 33% and lowering AFS delivery time to **332 s** (`322 s` merged—only +18 s over `Fixed 30°`).
- **`45°` (8 sub-arcs) is optimal for Prostate:** Achieved the lowest Prostate rectal $D_{\text{mean}}$ (`5.82 Gy`, -16.1% vs. `Fixed 30°`), identical CI (`0.868`), and an AFS delivery time of **285 s** (`282 s` merged)—indistinguishable from a single fixed `30°` arc (`284 s`) because MU savings fully offset the 7 AFS transitions.
- **`60°` (6 sub-arcs) triggers a sharp H&N quality cliff:** While Prostate degraded only slightly (`CI: 0.868 → 0.853`), H&N conformity plunged (`0.610–0.619 → 0.555`), H&N cord $D_{\max}$ jumped from `19.26–19.86 Gy` to `22.28 Gy` (essentially reverting to `Fixed 30°`'s `22.40 Gy`), and MUs rose by +9%. A `60°` sector is too wide to isolate AP/PA cord-shielding orientations (`~75°–110°`) from adjacent lateral/oblique sectors.
- **True Collimator Change Frequency:** Across the `20°–45°` Pareto region, counting only transitions with $|\Delta\theta_c| \ge 10^\circ$ revealed that only **5–7 effective collimator changes per 358° arc** (6–8 merged sub-arcs) in H&N and **5–9 changes** (6–10 merged sub-arcs; 5–6 at `45°`) in Prostate are actually needed to capture full dosimetric benefit (Fig. 5C).

![Figure 5: Sector-Width Pareto Frontier and Optimal Collimator Change Frequency](fig5_sector_width_pareto.png)
*Figure 5. Sector-width (`10°–60°`) and collimator change-frequency sweep across identical 36-control-point grids: (A) Paddick CI vs. sector width showing the sharp drop-off at `60°`, (B) site-specific primary OAR sparing (Prostate rectum $D_{\text{mean}}$ and H&N spinal cord $D_{\max}$), (C) nominal sub-arcs vs. actual needed collimator changes ($|\Delta\theta_c| \ge 10^\circ$), and (D) conformity vs. TrueBeam AFS delivery time Pareto frontier for unmerged and plateau-merged deliveries.*

**Table 5. Collimator Sector-Width Granularity and Change-Frequency Comparison (Controlled 36-CP Sweep, n=4)**

| Sector Width | Nominal Sub-Arcs | Effective Changes ($\|\Delta\theta_c\| \ge 10^\circ$) | Merged Fields | All-Case CI | Prostate CI / Rectum $D_{\text{mean}}$ (Gy) | H&N CI / Cord $D_{\max}$ (Gy) | MU Index / fx | AFS Time Unmerged / Merged (s) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`10°`** | 36 | 15.5 | 16.5 | 0.739 | 0.868 / 6.06 | 0.610 / 20.05 | 2804 | 413 / 365 |
| **`20°`** | 18 | 9.3 | 10.3 | **0.745** | **0.870** / 6.02 | **0.619 / 19.26** | **2789** | 357 / 338 |
| **`30°` ★** | 12 | **7.0** | **8.0** | 0.742 | 0.869 / 6.00 | 0.614 / 19.66 | 2805 | 332 / 322 |
| **`45°`** | 8 | **5.3** | **6.3** | 0.739 | 0.868 / **5.82** | 0.610 / 19.86 | 2806 | **321 / 317** |
| **`60°`** | 6 | 4.3 | 5.3 | 0.704 | 0.853 / 5.91 | 0.555 / 22.28 | 3056 | 335 / 333 |
| **`Fixed 30°`** | 1 | 0.0 | 1.0 | 0.695 | 0.820 / 6.94 | 0.570 / 22.40 | 3043 | 304 / 304 |

---

### 3.6 Two-Full-Arc Coplanar Complementary 30°-Sector VMAT Results
Figure 6 displays the automated 30°-sector collimator trajectories for Arc 1 (CW) and complementary Arc 2 (CCW) across all 8 clinical plans (full angle listings in Appendix Tables A2 and A3), while Figure 7 and Table 6 present the resulting two-arc dosimetry and delivery efficiency across all 24 two-arc plans.

- **Statistically significant gains over standard clinical two-arc VMAT (`2Arc_Fixed30_330`):** Across all 8 cases, `2Arc_Seg30_OptColl` significantly improved **Paddick CI by +4.3%** (`0.733 → 0.765`, $p_t = 0.031$, $p_w = 0.039$, improved in 7/8 cases) and significantly reduced **body normal-tissue $D_{\text{mean}}$ by -3.7%** (`-0.39 Gy`, $p_w = 0.039$, improved in 7/8 cases), while improving **HI by -8.7%** (`0.349 → 0.319`) and lowering **MUs by -2.1%** (`4200 → 4113`).
- **Prostate cohort (n = 4):** `2Arc_Seg30_OptColl` raised mean CI from `0.774` to **`0.809`** (+4.5%; reaching **`0.940`** in `Prostate_Simple` and **`0.840`** in `Prostate_SV`), improved HI from `0.294` to **`0.268`**, and **reduced rectal $D_{\text{mean}}$ in 4 of 4 prostate cases** (-10.7% mean: `9.24 → 8.25 Gy`; `Prostate_Simple`: -27.2%, `Prostate_SV`: -14.0%, `Prostate_AsymSV`: -9.2%, `Prostate_PelvicNodes`: -4.5%) with -3.7% lower MUs.
- **Head-and-Neck cohort (n = 4):** `2Arc_Seg30_OptColl` raised mean CI from `0.692` to **`0.720`** (+4.0%), improved HI from `0.404` to **`0.369`** (-8.7%), lowered normal-tissue dose by -5.0% (`12.61 → 11.98 Gy`), and lowered bilateral parotid $D_{\text{mean}}$ (`15.3/11.8 → 14.9/11.3 Gy`). In `HN_Nasopharynx`, CI increased by **+13.5%** (`0.539 → 0.612`), HI improved by **-27.5%** (`0.542 → 0.393`), spinal cord $D_{\max}$ dropped by **-25.8%** (`20.70 → 15.36 Gy`), and bilateral parotid $D_{\text{mean}}$ dropped by **-15.7%** (`20.1 → 16.95 Gy`).
- **Versus `2Arc_Fixed0` (0°/0°):** `2Arc_Seg30_OptColl` delivered large, uniform gains in 8/8 cases (**CI +24.5%**, $p < 0.0001$; **HI -21.2%**, $p = 0.004$; **normal-tissue dose -11.4%**, $p = 0.011$).
- **Delivery trade-off:** Applying 12 × 30° complementary sectors to both arcs increased cohort-mean TrueBeam AFS delivery time from `427 s` (`2Arc_Fixed30_330`) to **`510 s` (8.5 min, plateau-merged)** or `523 s` (8.7 min, unmerged)—an additional `+83 s` per fraction.

![Figure 6: Two-Full-Arc Coplanar 30°-Sector Collimator Trajectories Across All 8 Plans](fig6_two_arc_collimator_trajectories.png)
*Figure 6. Automated 30°-sector collimator orientations (plotted modulo $180^\circ$) for Arc 1 CW (solid red) and complementary Arc 2 CCW (dashed blue, constrained to $\ge 25^\circ$ separation from Arc 1) across all 4 Prostate (top) and 4 Head-and-Neck (bottom) cases, compared with standard clinical `30°/330°` (`30°/150°` mod $180^\circ$, dotted gray).*

![Figure 7: Two-Full-Arc Coplanar VMAT Dosimetry and Delivery Comparison](fig7_two_arc_dosimetry_comparison.png)
*Figure 7. Two-full-arc coplanar TrueBeam VMAT comparison (`2Arc_Fixed0`, `2Arc_Fixed30_330`, and `2Arc_Seg30_OptColl`) across all 8 cases: (A) Paddick Conformity Index, (B) cohort-average critical OAR sparing, (C) target Homogeneity Index, and (D) TrueBeam 6 MV AFS delivery time and MU comparison.*

**Table 6. Two-Full-Arc Coplanar TrueBeam VMAT Dosimetry, OAR Sparing, and Delivery Comparison (All 8 Cases)**

| Site | Strategy (2 Coplanar Arcs) | Paddick CI | HI | Body NT $D_{\text{mean}}$ (Gy) | Primary OARs | MU Index / fx | AFS Time Unm / Merged (s) |
| :--- | :--- | :---: | :---: | :---: | :--- | :---: | :---: |
| **Prostate (n=4)** | `2Arc_Fixed0` (0°/0°) | 0.652 | 0.336 | 9.11 | Rectum 11.02 Gy \| Bladder 15.68 Gy | 3976 | 400 / 400 |
| | `2Arc_Fixed30_330` (30°/330°) | 0.774 | 0.294 | 8.63 | Rectum 9.24 Gy \| Bladder 13.15 Gy | 4496 | 456 / 456 |
| | **`2Arc_Seg30_OptColl`** | **0.809** | **0.268** | **8.47** | **Rectum 8.25 Gy** \| **Bladder 12.89 Gy** | **4332** | 539 / 526 |
| **H&N (n=4)** | `2Arc_Fixed0` (0°/0°) | 0.577 | 0.473 | 13.97 | Cord $D_{\max}$ 25.88 Gy \| Parotids 19.2 / 14.9 Gy | 3453 | 348 / 348 |
| | `2Arc_Fixed30_330` (30°/330°) | 0.692 | 0.404 | 12.61 | Cord $D_{\max}$ 18.86 Gy \| Parotids 15.3 / 11.8 Gy | 3904 | 397 / 397 |
| | **`2Arc_Seg30_OptColl`** | **0.720** | **0.369** | **11.98** | Cord $D_{\max}$ 18.90 Gy (NPC: **15.36 Gy**) \| **Parotids 14.9 / 11.3 Gy** | **3894** | 507 / 494 |
| **Paired $p$ (n=8)** | `Seg30` vs. `2Arc_Fixed0` | **<0.0001** (+24.5%) | **0.004** (-21.2%) | **0.011** (-11.4%) | — | 0.003 (+10.7%) | **<0.001** (+39.9%) |
| | `Seg30` vs. `2Arc_30_330` | **0.031** (+4.3%) | 0.152 (-8.7%) | **0.039*** (-3.7%) | — | 0.359 (-2.1%) | **<0.001** (+22.5%) |

*\*Wilcoxon signed-rank $p_w = 0.039$ (paired $t$-test $p_t = 0.087$).*

---

## 4. Discussion

### 4.1 Quantifying the True Clinical Gain: Fixed 0° vs. Clinical 30° vs. 2-Arc VMAT
Our results provide a nuanced, physically grounded answer to how much plan quality is gained by segmenting a full 358° TrueBeam VMAT arc into eighteen 20° collimator-optimized sub-arcs:

1. **Large, uniform gains over non-rotated 0° VMAT (`1Arc_Coll0`):** Fixed 0° delivery suffers severe island blocking whenever bilateral or concave PTV lobes occupy shared horizontal Millennium 120 leaf rows, along with axial interleaf-leakage stacking. Automated 20°-sector collimator rotation improved every single case in our cohort (+18.3% CI, -16.5% HI, -8.8% normal-tissue dose, -19.3% MU, -16.8% rectal $D_{\text{mean}}$, -25.8% cord $D_{\max}$, all $p \le 0.02$).
2. **Selective, anatomy-driven gains over clinical fixed 30° VMAT (`1Arc_Coll30`):** A key clinical finding of this study is that a simple fixed 30° collimator already recovers roughly 75%–85% of the non-rotated 0° penalty by breaking coplanar leaf-leakage alignment and partially angling leaves across horizontal concavities. Consequently, `Seg20_OptColl` yields modest cohort-averaged improvements over `1Arc_Coll30` (+2.2% CI, -4.9% HI, -5.3% rectal $D_{\text{mean}}$, -14.0% cord $D_{\text{mean}}$), **concentrated in geometrically complex, tightly abutting concave targets** (`HN_Nasopharynx`, `Prostate_SV`, `HN_Oropharynx_Bilat`, `HN_Larynx_BilatNeck`) where optimal collimator angles swing cleanly to $70^\circ\text{–}110^\circ$ at AP/PA sectors to shield midline OARs.
3. **Single-arc equivalence to clinical two-arc VMAT (`2Arc_Coll30_330`):** Perhaps the most practically compelling finding is that a **single 358° arc segmented into 18 × 20° collimator-optimized sub-arcs matches standard two-arc clinical VMAT in target conformity, homogeneity, and OAR sparing** (even slightly outperforming 2-arc on rectal $D_{\text{mean}}$, rectal $D_{2\text{cc}}$, and spinal cord $D_{\text{mean}}$/$D_{2\text{cc}}$), while requiring **28.9% fewer MUs** ($p = 0.0001$) and **12.1% shorter TrueBeam AFS delivery time** (6.3 min vs. 7.2 min).

### 4.2 An Actionable Algorithmic Insight: Avoiding Near-0° Interleaf Stacking
Inspection of the two cases where `1Arc_Coll30` slightly outperformed `Seg20_OptColl` (`Prostate_PelvicNodes` and `HN_Unilateral_Tonsil`) revealed an important physical pitfall of purely geometric BEV cost functions: on vertically elongated nodal chains viewed from lateral/oblique gantry angles, $\theta_c \approx 0^\circ$ minimizes the rectangular jaw bounding-box area $A_{\text{jaw}}$ and has zero island blocking, causing the DP optimizer to select $0^\circ$ across 8–10 consecutive lateral sectors (Appendix A). However, holding $\theta_c \approx 0^\circ$ over broad lateral arc spans causes interleaf leakage and 5 mm leaf-edge stair-stepping to stack coherently in identical axial planes—the exact artifact clinical physicists avoid by offsetting collimators to $\ge 15^\circ$. In future clinical implementations, imposing a simple **oblique-angle floor** (e.g., penalizing $|\theta_c \bmod 180^\circ| < 15^\circ$ unless $A_{\text{OAR,IB}} > 0$) or evaluating **coupled fluence-collimator optimization** [9, 11] will retain the full OAR island-blocking gains while eliminating coplanar leaf-stacking artifacts.

### 4.3 Clinical TrueBeam Workflow, Auto-Field Sequencing, and QA Considerations
Implementing 18 × 20° sub-arcs on a current Varian TrueBeam is **100% compatible with standard clinical mode** (Eclipse RapidArc + TrueBeam AFS) and requires no Developer Mode XML or hardware modification:
- **Auto-Field Sequencing (AFS) is mandatory:** With AFS enabled, 17 sub-arc transitions add ~42.5 s mode-up + ~34.8 s collimator slew (~77 s total), keeping total delivery at ~6.3 min (faster than 2-arc VMAT). Without AFS, manual therapist mode-up pushes delivery to ~7.9 min and increases workflow burden.
- **Optimal sector granularity and change frequency (`20°–30°` vs. `10°`, `45°`, `60°`):** Our controlled sweep (Section 3.5, Fig. 5) quantifies the exact delivery-quality Pareto frontier. Updating every `10°` (36 sub-arcs) provides no dosimetric advantage over `20°` while adding +56 s of AFS overhead, whereas coarsening to `60°` (6 sub-arcs) causes H&N plan quality to collapse (`CI: 0.619 → 0.555`, cord $D_{\max}$: `19.26 → 22.28 Gy`). Consequently, **`30°` sectors (12 sub-arcs; 7.0 effective changes)** represent the best universal clinical compromise, **`20°` (18 sub-arcs; 7–9 effective changes)** is preferable for severely concave H&N cases requiring maximum cord/parotid sparing, and **`45°` (8 sub-arcs; 5–6 effective changes)** suffices for prostate with zero delivery-time penalty relative to a single fixed `30°` arc. Merging consecutive sectors with $|\Delta\theta_c| < 10^\circ$ reduces the clinical beam count to just **6–8 variable-width sub-arcs** per 358° arc while preserving 100% of the optimized collimator trajectory.
- **Patient-specific QA & Eclipse planning:** In Varian Eclipse, 18 sub-arcs can be automatically generated via an Eclipse Scripting API (ESAPI) script from a single template arc, optimized simultaneously by the Photon Optimizer (PO) with all 18 sub-arcs sharing one optimization objective, and verified in a single composite portal dosimetry / ArcCHECK / Delta4 measurement. Because each sub-arc is a standard static-collimator RapidArc field, standard TrueBeam interlocks and dosimetric leaf-gap (DLG) calibrations apply unchanged.

### 4.4 Limitations and Future Work
This study used an analytical 6 MV Millennium 120 sliding-window dose engine on 8 synthetic anatomical phantoms rather than a clinical Monte Carlo / AcurosXB algorithm on retrospective CT datasets. Although absolute sliding-window MU indices scale higher than commercial Eclipse RapidArc MUs (due to unsmoothed per-segment Bortfeld variation), all four strategies used identical physics, normalization, and MU accounting, making relative comparisons rigorous. Future work will wrap this exact 18-sector BEV + DP collimator selection algorithm into a **Varian ESAPI v16 C# plugin** to evaluate retrospective clinical prostate and H&N CT datasets with AcurosXB dose calculation and experimental TrueBeam Portal Dosimetry QA.

---

## 5. Conclusion

Splitting a standard 358° Varian TrueBeam VMAT arc (`181°–179°`) into anatomy-optimized sub-arcs delivers major, statistically significant improvements over non-rotated 0° VMAT (+18.3% conformity, -16.5% homogeneity index, -8.8% normal-tissue dose, -19.3% MUs, -16.8% rectal $D_{\text{mean}}$, and -25.8% spinal cord $D_{\max}$). Compared with standard clinical fixed 30° single-arc VMAT, gains are concentrated in severely concave multi-OAR anatomies such as nasopharynx (-26.6% cord $D_{\max}$, -16.6% parotid $D_{\text{mean}}$) and prostate + seminal vesicles (-13.5% rectal $D_{\text{mean}}$), and a single segmented arc matches clinical two-arc VMAT in plan quality with 28.9% fewer MUs and 12.1% shorter TrueBeam AFS delivery time. Finally, systematic granularity analysis (`10°–60°`) demonstrates that **5–7 effective collimator changes per 358° arc**—implemented via **`30°` sectors (12 sub-arcs)** as the general clinical sweet spot, **`20°` (18 sub-arcs)** for peak concave H&N sparing, or **`45°` (8 sub-arcs)** for zero-time-penalty prostate delivery—capture the full dosimetric benefit while avoiding both `10°` over-segmentation overhead and the `60°` H&N quality cliff. When deployed in routine **two-full-arc coplanar clinical VMAT** with complementary Arc 1 CW / Arc 2 CCW 30°-sector trajectories (`2Arc_Seg30_OptColl`), this method achieves statistically significant conformity (+4.3%, $p = 0.031$), normal-tissue sparing (-3.7%, $p_w = 0.039$), and prostate rectal dose reductions (-10.7% across 4/4 cases) even over standard clinical `30°/330°` two-arc VMAT.

---

## References

1. Otto K. Volumetric modulated arc therapy: IMRT in a single gantry arc. *Med Phys*. 2008;35(1):310–317.
2. Palma D, Vollans E, James K, et al. Volumetric modulated arc therapy for delivery of prostate radiotherapy: comparison with intensity-modulated radiotherapy and three-dimensional conformal radiotherapy. *Int J Radiat Oncol Biol Phys*. 2008;72(4):996–1001.
3. Bortfeld T, Webb S. Single-arc IMRT? *Phys Med Biol*. 2009;54(1):N9–N20.
4. Kang J, Ford EC, Smith K, Wong J, McNutt TR. A method for optimizing LINAC treatment geometry for volumetric modulated arc therapy of multiple brain metastases. *Med Phys*. 2010;37(8):4146–4154.
5. Zhang P, Happersett L, Yang Y, Yamada Y, Mageras G, Hunt M. Optimization of collimator trajectory in volumetric modulated arc therapy: development and evaluation for paraspinal SBRT. *Int J Radiat Oncol Biol Phys*. 2010;77(2):591–599.
6. MacDonald RL, Thomas CG. Dynamic trajectory-based couch motion for improvement of radiation therapy trajectories in cranial SRT. *Med Phys*. 2015;42(5):2317–2325.
7. MacDonald RL, Thomas CG, Syme A. Dynamic collimator trajectory algorithm for multiple metastases dynamic conformal arc treatment planning. *Med Phys*. 2018;45(1):5–17.
8. Ahn BS, Park SY, Park JM, Choi CH, Chun M, Kim JI. Dosimetric effects of sectional adjustments of collimator angles on volumetric modulated arc therapy for irregularly-shaped targets. *PLoS One*. 2017;12(4):e0174924.
9. Lock M, Best L, Wong E, et al. A dosimetric comparison of dynamic collimator rotation VMAT vs. fixed collimator VMAT for prostate and head-and-neck cancer. *J Appl Clin Med Phys*. 2018;19(4):125–133.
10. Li X, Zhang Z, Wang X, et al. Dynamic collimator angle optimization for volumetric modulated arc therapy in head and neck cancer. *Radiat Oncol*. 2020;15:112.
11. Kim JI, Park SY, Kim HJ, Kim JH, Ye SJ, Park JM. The sensitivity of edge-metric modulation index to collimator angle in VMAT. *Phys Med*. 2019;60:12–19.
12. Kim H, Li R, Lee R, Xing L. Beam's-eye-view dosimetrics (BEVD) guided rotational station parameter optimized radiation therapy (SPORT) planning based on reweighted total-variation minimization. *Phys Med Biol*. 2015;60(5):N71–N82.
13. Varian Medical Systems. *TrueBeam Technical Reference Guide — Volume 2: Imaging & Delivery (Auto-Field Sequencing and Millennium 120 MLC Specifications)*. Palo Alto, CA; 2020.
14. Bortfeld TR, Kahler DL, Waldron TJ, Boyer AL. X-ray field compensation with multileaf collimators. *Int J Radiat Oncol Biol Phys*. 1994;28(3):723–730.
15. Paddick I. A simple scoring ratio to index the conformity of radiosurgical treatment plans. *J Neurosurg*. 2000;93(Suppl 3):219–222.
16. ICRU Report 83. Prescribing, Recording, and Reporting Photon-Beam Intensity-Modulated Radiation Therapy (IMRT). *J ICRU*. 2010;10(1):1–106.
17. Marks LB, Yorke ED, Jackson A, et al. Use of normal tissue complication probability models in the clinic (QUANTEC). *Int J Radiat Oncol Biol Phys*. 2010;76(3 Suppl):S10–S19.

---

## Appendix A. Automated 18-Sector TrueBeam Collimator Trajectories

Table A1 lists the exact TrueBeam IEC 61217 deliverable collimator angles (degrees, in $[0^\circ, 175^\circ] \cup [185^\circ, 360^\circ)$) selected by the BEV + dynamic programming optimizer across all 18 contiguous sub-arcs (`S1: 181°–201°` through `S18: 161°–179°`) for every case in the cohort.

**Table A1. Optimal 20°-Sector TrueBeam Deliverable Collimator Angles (Degrees)**

| Sector | Gantry Arc (°) | `Pr_Simple` | `Pr_SV` | `Pr_Nodes` | `Pr_AsymSV` | `HN_Oroph` | `HN_NPC` | `HN_Larynx` | `HN_Tonsil` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| S1 | 181 → 201 | 5 | 120 | 40 | 125 | 115 | 105 | 95 | 175 |
| S2 | 201 → 221 | 5 | 95 | 355 | 95 | 175 | 110 | 95 | 0 |
| S3 | 221 → 241 | 290 | 105 | 0 | 80 | 0 | 175 | 170 | 0 |
| S4 | 241 → 261 | 280 | 115 | 0 | 165 | 0 | 0 | 175 | 355 |
| S5 | 261 → 281 | 290 | 150 | 0 | 160 | 0 | 0 | 0 | 0 |
| S6 | 281 → 301 | 285 | 165 | 355 | 160 | 0 | 0 | 0 | 275 |
| S7 | 301 → 321 | 275 | 145 | 355 | 0 | 355 | 0 | 295 | 295 |
| S8 | 321 → 341 | 205 | 140 | 5 | 310 | 290 | 285 | 275 | 0 |
| S9 | 341 → 1 | 185 | 135 | 335 | 315 | 250 | 285 | 270 | 0 |
| S10 | 1 → 21 | 355 | 45 | 335 | 235 | 250 | 255 | 255 | 355 |
| S11 | 21 → 41 | 270 | 40 | 0 | 265 | 185 | 250 | 270 | 355 |
| S12 | 41 → 61 | 270 | 35 | 0 | 260 | 0 | 185 | 0 | 0 |
| S13 | 61 → 81 | 265 | 95 | 0 | 185 | 0 | 0 | 0 | 5 |
| S14 | 81 → 101 | 240 | 90 | 0 | 210 | 0 | 355 | 0 | 5 |
| S15 | 101 → 121 | 250 | 80 | 0 | 190 | 0 | 0 | 5 | 65 |
| S16 | 121 → 141 | 245 | 80 | 0 | 220 | 0 | 0 | 355 | 75 |
| S17 | 141 → 161 | 355 | 85 | 10 | 230 | 355 | 75 | 270 | 105 |
| S18 | 161 → 179 | 355 | 60 | 40 | 225 | 290 | 80 | 275 | 175 |

---

### Table A2. Two-Full-Arc Coplanar Prostate Plans — Automated 30°-Sector Collimator Angles (Arc 1 CW / Arc 2 CCW, Degrees)

| Sector | Gantry Arc (°) | `Prostate_Simple` | `Prostate_SV` | `Prostate_PelvicNodes` | `Prostate_AsymSV` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| S1 | 181 → 211 | 20 / 340 | 120 / 95 | 155 / 40 | 100 / 305 |
| S2 | 211 → 241 | 90 / 335 | 105 / 155 | 0 / 30 | 95 / 245 |
| S3 | 241 → 271 | 100 / 255 | 115 / 155 | 0 / 25 | 165 / 220 |
| S4 | 271 → 301 | 110 / 265 | 115 / 165 | 0 / 335 | 160 / 215 |
| S5 | 301 → 331 | 95 / 335 | 90 / 145 | 355 / 25 | 140 / 255 |
| S6 | 331 → 1 | 25 / 340 | 130 / 95 | 335 / 310 | 95 / 300 |
| S7 | 1 → 31 | 340 / 20 | 60 / 85 | 340 / 315 | 55 / 295 |
| S8 | 31 → 61 | 270 / 65 | 90 / 35 | 0 / 330 | 80 / 300 |
| S9 | 61 → 91 | 265 / 55 | 95 / 35 | 0 / 25 | 165 / 25 |
| S10 | 91 → 121 | 250 / 95 | 95 / 25 | 0 / 25 | 20 / 155 |
| S11 | 121 → 151 | 270 / 65 | 80 / 25 | 5 / 30 | 40 / 115 |
| S12 | 151 → 179 | 340 / 20 | 60 / 85 | 40 / 5 | 60 / 85 |

### Table A3. Two-Full-Arc Coplanar Head & Neck Plans — Automated 30°-Sector Collimator Angles (Arc 1 CW / Arc 2 CCW, Degrees)

| Sector | Gantry Arc (°) | `HN_Oropharynx_Bilat` | `HN_Nasopharynx` | `HN_Larynx_BilatNeck` | `HN_Unilateral_Tonsil` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| S1 | 181 → 211 | 115 / 260 | 105 / 260 | 85 / 125 | 25 / 340 |
| S2 | 211 → 241 | 0 / 330 | 165 / 315 | 110 / 65 | 20 / 345 |
| S3 | 241 → 271 | 0 / 335 | 155 / 0 | 15 / 345 | 345 / 15 |
| S4 | 271 → 301 | 0 / 25 | 15 / 340 | 345 / 20 | 70 / 95 |
| S5 | 301 → 331 | 355 / 20 | 15 / 345 | 290 / 80 | 125 / 95 |
| S6 | 331 → 1 | 285 / 75 | 90 / 295 | 270 / 65 | 15 / 40 |
| S7 | 1 → 31 | 255 / 100 | 75 / 280 | 275 / 65 | 20 / 165 |
| S8 | 31 → 61 | 0 / 30 | 35 / 5 | 240 / 115 | 15 / 150 |
| S9 | 61 → 91 | 0 / 25 | 25 / 0 | 195 / 165 | 15 / 145 |
| S10 | 91 → 121 | 0 / 335 | 340 / 5 | 195 / 165 | 60 / 115 |
| S11 | 121 → 151 | 0 / 25 | 345 / 15 | 255 / 130 | 75 / 110 |
| S12 | 151 → 179 | 75 / 100 | 75 / 100 | 275 / 70 | 165 / 140 |
