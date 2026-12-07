"""
3D Synthetic Clinical Anatomical Phantoms for Prostate and Head & Neck VMAT
==========================================================================
Generates realistic voxelized 3D anatomical cases on an isotropic grid
(3.0 mm voxels for fast, accurate 3D VMAT optimization and dose calculation)
representing clinical Varian TrueBeam Prostate and Head & Neck cohorts.

Coordinate convention (IEC 61217 patient coordinates, mm, isocenter at origin):
    x: Patient Left (+x) / Right (-x)
    y: Patient Anterior (+y) / Posterior (-y)   [Note: Gantry 0 deg is from +y (anterior)]
    z: Patient Superior (+z) / Inferior (-z)
"""

from dataclasses import dataclass, field
from typing import Dict, List, Tuple
import numpy as np


@dataclass
class PatientCase:
    name: str
    site: str  # "Prostate" or "HN"
    description: str
    rx_gy: float
    fractions: int
    voxel_mm: float
    grid_shape: Tuple[int, int, int]  # (nx, ny, nz)
    coords_mm: Tuple[np.ndarray, np.ndarray, np.ndarray]  # 1D x, y, z arrays
    body: np.ndarray  # bool (nx, ny, nz)
    ptv: np.ndarray   # bool (nx, ny, nz)
    oars: Dict[str, np.ndarray]  # name -> bool (nx, ny, nz)
    oar_weights: Dict[str, float]  # clinical priority weight for collimator & dose opt
    oar_types: Dict[str, str]      # "serial" (max dose) or "parallel" (mean/vol dose)
    oar_limits_gy: Dict[str, float]  # clinical dose objective reference (Gy)

    @property
    def voxel_vol_cc(self) -> float:
        return (self.voxel_mm / 10.0) ** 3

    def ptv_vol_cc(self) -> float:
        return float(np.sum(self.ptv) * self.voxel_vol_cc)


def _make_grid(nx: int, ny: int, nz: int, voxel_mm: float):
    x = (np.arange(nx) - (nx - 1) / 2.0) * voxel_mm
    y = (np.arange(ny) - (ny - 1) / 2.0) * voxel_mm
    z = (np.arange(nz) - (nz - 1) / 2.0) * voxel_mm
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    return (x, y, z), (X, Y, Z)


def _ellipsoid(X, Y, Z, cx, cy, cz, rx, ry, rz):
    return (((X - cx) / rx) ** 2 + ((Y - cy) / ry) ** 2 + ((Z - cz) / rz) ** 2) <= 1.0


def _cylinder_z(X, Y, Z, cx, cy, rx, ry, zmin, zmax):
    return ((((X - cx) / rx) ** 2 + ((Y - cy) / ry) ** 2) <= 1.0) & (Z >= zmin) & (Z <= zmax)


def build_prostate_cohort(voxel_mm: float = 3.0) -> List[PatientCase]:
    """
    Build 4 Prostate VMAT cases (78 Gy / 39 fx) spanning convex to strongly
    concave/bifurcated pelvic anatomies.
    Grid: 88 x 72 x 60 voxels @ 3.0 mm = 264 x 216 x 180 mm (covers pelvis + femurs).
    """
    coords, (X, Y, Z) = _make_grid(88, 72, 60, voxel_mm)
    # Pelvis body contour (elliptical cylinder: 320 mm L-R truncated to grid, 210 mm A-P)
    body = ((X / 155.0) ** 2 + (Y / 102.0) ** 2) <= 1.0

    # Common pelvic OARs
    rectum_base = _cylinder_z(X, Y, Z, 0.0, -34.0, 15.0, 15.0, -60.0, 60.0)
    bladder_base = _ellipsoid(X, Y, Z, 0.0, 34.0, 18.0, 34.0, 26.0, 32.0)
    femur_l = _ellipsoid(X, Y, Z, 92.0, -5.0, -8.0, 22.0, 22.0, 26.0) | _cylinder_z(X, Y, Z, 96.0, -5.0, 16.0, 16.0, -85.0, -10.0)
    femur_r = _ellipsoid(X, Y, Z, -92.0, -5.0, -8.0, 22.0, 22.0, 26.0) | _cylinder_z(X, Y, Z, -96.0, -5.0, 16.0, 16.0, -85.0, -10.0)
    femurs = (femur_l | femur_r) & body

    cases: List[PatientCase] = []

    # 1. Prostate_Simple: Convex prostate-only PTV
    ptv1 = _ellipsoid(X, Y, Z, 0.0, 0.0, -4.0, 26.0, 22.0, 24.0) & body
    rectum1 = rectum_base & (~ptv1) & body
    bladder1 = bladder_base & (~ptv1) & body
    cases.append(PatientCase(
        name="Prostate_Simple",
        site="Prostate",
        description="Prostate-only convex PTV (low-risk control)",
        rx_gy=78.0, fractions=39, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv1,
        oars={"Rectum": rectum1, "Bladder": bladder1, "FemoralHeads": femurs},
        oar_weights={"Rectum": 3.0, "Bladder": 1.8, "FemoralHeads": 0.6},
        oar_types={"Rectum": "parallel", "Bladder": "parallel", "FemoralHeads": "serial"},
        oar_limits_gy={"Rectum": 35.0, "Bladder": 38.0, "FemoralHeads": 45.0},
    ))

    # 2. Prostate_SV: Prostate + bilateral seminal vesicles wrapping around anterior rectum
    prostate_core = _ellipsoid(X, Y, Z, 0.0, 2.0, -10.0, 26.0, 22.0, 23.0)
    # Bilateral seminal vesicles extending superior-posterior-laterally around rectum
    sv_l = _ellipsoid(X, Y, Z, 22.0, -16.0, 14.0, 15.0, 18.0, 16.0)
    sv_r = _ellipsoid(X, Y, Z, -22.0, -16.0, 14.0, 15.0, 18.0, 16.0)
    sv_bridge_l = _ellipsoid(X, Y, Z, 13.0, -6.0, 6.0, 12.0, 14.0, 12.0)
    sv_bridge_r = _ellipsoid(X, Y, Z, -13.0, -6.0, 6.0, 12.0, 14.0, 12.0)
    ptv2 = (prostate_core | sv_l | sv_r | sv_bridge_l | sv_bridge_r) & (~_cylinder_z(X, Y, Z, 0.0, -32.0, 13.0, 13.0, -60.0, 60.0)) & body
    rectum2 = _cylinder_z(X, Y, Z, 0.0, -30.0, 15.0, 15.0, -60.0, 60.0) & (~ptv2) & body
    bladder2 = bladder_base & (~ptv2) & body
    cases.append(PatientCase(
        name="Prostate_SV",
        site="Prostate",
        description="Prostate + bilateral seminal vesicles (posterior rectal concavity)",
        rx_gy=78.0, fractions=39, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv2,
        oars={"Rectum": rectum2, "Bladder": bladder2, "FemoralHeads": femurs},
        oar_weights={"Rectum": 3.5, "Bladder": 2.0, "FemoralHeads": 0.6},
        oar_types={"Rectum": "parallel", "Bladder": "parallel", "FemoralHeads": "serial"},
        oar_limits_gy={"Rectum": 35.0, "Bladder": 38.0, "FemoralHeads": 45.0},
    ))

    # 3. Prostate_PelvicNodes: High-risk prostate + SV + bilateral pelvic lymph node chains
    # Creates a strong U-shaped / bifurcated PTV with bowel + rectum + bladder in the center
    node_l = _cylinder_z(X, Y, Z, 44.0, -8.0, 15.0, 22.0, -5.0, 56.0)
    node_r = _cylinder_z(X, Y, Z, -44.0, -8.0, 15.0, 22.0, -5.0, 56.0)
    presacral = _ellipsoid(X, Y, Z, 0.0, -46.0, 32.0, 38.0, 10.0, 18.0)
    ptv3 = (ptv2 | node_l | node_r | presacral) & (~_cylinder_z(X, Y, Z, 0.0, -28.0, 14.0, 14.0, -60.0, 60.0)) & body
    rectum3 = _cylinder_z(X, Y, Z, 0.0, -28.0, 15.0, 15.0, -60.0, 52.0) & (~ptv3) & body
    bladder3 = _ellipsoid(X, Y, Z, 0.0, 30.0, 12.0, 30.0, 24.0, 28.0) & (~ptv3) & body
    bowel3 = _ellipsoid(X, Y, Z, 0.0, 8.0, 42.0, 32.0, 28.0, 22.0) & (~ptv3) & (~bladder3) & (~rectum3) & body
    cases.append(PatientCase(
        name="Prostate_PelvicNodes",
        site="Prostate",
        description="High-risk prostate + SV + bilateral pelvic lymph nodes (bifurcated U-shape)",
        rx_gy=78.0, fractions=39, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv3,
        oars={"Rectum": rectum3, "Bladder": bladder3, "BowelBag": bowel3, "FemoralHeads": femurs},
        oar_weights={"Rectum": 3.5, "Bladder": 2.2, "BowelBag": 2.5, "FemoralHeads": 0.6},
        oar_types={"Rectum": "parallel", "Bladder": "parallel", "BowelBag": "parallel", "FemoralHeads": "serial"},
        oar_limits_gy={"Rectum": 35.0, "Bladder": 38.0, "BowelBag": 30.0, "FemoralHeads": 45.0},
    ))

    # 4. Prostate_AsymSV_Bowel: Prostate + elongated asymmetric seminal vesicles + anterior bowel dip
    sv_l4 = _ellipsoid(X, Y, Z, 26.0, -18.0, 18.0, 16.0, 20.0, 20.0)
    sv_r4 = _ellipsoid(X, Y, Z, -20.0, -15.0, 14.0, 14.0, 17.0, 16.0)
    ptv4 = (prostate_core | sv_l4 | sv_r4 | sv_bridge_l | sv_bridge_r) & (~_cylinder_z(X, Y, Z, 0.0, -30.0, 13.5, 13.5, -60.0, 60.0)) & body
    rectum4 = _cylinder_z(X, Y, Z, 0.0, -30.0, 15.0, 15.0, -60.0, 60.0) & (~ptv4) & body
    bladder4 = _ellipsoid(X, Y, Z, 0.0, 32.0, 15.0, 32.0, 25.0, 30.0) & (~ptv4) & body
    bowel4 = _ellipsoid(X, Y, Z, 0.0, 6.0, 44.0, 36.0, 26.0, 18.0) & (~ptv4) & (~bladder4) & body
    cases.append(PatientCase(
        name="Prostate_AsymSV",
        site="Prostate",
        description="Prostate + asymmetric extended seminal vesicles with tight rectal/bowel abutment",
        rx_gy=78.0, fractions=39, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv4,
        oars={"Rectum": rectum4, "Bladder": bladder4, "BowelBag": bowel4, "FemoralHeads": femurs},
        oar_weights={"Rectum": 3.5, "Bladder": 2.0, "BowelBag": 2.0, "FemoralHeads": 0.6},
        oar_types={"Rectum": "parallel", "Bladder": "parallel", "BowelBag": "parallel", "FemoralHeads": "serial"},
        oar_limits_gy={"Rectum": 35.0, "Bladder": 38.0, "BowelBag": 30.0, "FemoralHeads": 45.0},
    ))

    return cases


def build_hn_cohort(voxel_mm: float = 3.0) -> List[PatientCase]:
    """
    Build 4 Head & Neck VMAT cases (70 Gy / 35 fx) featuring concave bilateral
    horseshoe targets wrapping around spinal cord, brainstem, parotids, and oral cavity.
    Grid: 68 x 68 x 64 voxels @ 3.0 mm = 204 x 204 x 192 mm (head & neck).
    """
    coords, (X, Y, Z) = _make_grid(68, 68, 64, voxel_mm)
    # Head & neck tapered elliptical body contour (wider at shoulders/head, narrower at mid-neck)
    rx_body = 72.0 + 10.0 * np.clip((Z - 20.0) / 50.0, 0.0, 1.0) + 12.0 * np.clip((-Z - 35.0) / 40.0, 0.0, 1.0)
    ry_body = 76.0 + 10.0 * np.clip((Z - 20.0) / 50.0, 0.0, 1.0)
    body = ((X / rx_body) ** 2 + (Y / ry_body) ** 2) <= 1.0

    # Common H&N critical structures
    cord = _cylinder_z(X, Y, Z, 0.0, -28.0, 9.5, 9.5, -90.0, 26.0) & body
    brainstem = _ellipsoid(X, Y, Z, 0.0, -24.0, 44.0, 15.0, 14.0, 22.0) & body
    parotid_l = _ellipsoid(X, Y, Z, 50.0, -4.0, 16.0, 15.0, 22.0, 24.0) & body
    parotid_r = _ellipsoid(X, Y, Z, -50.0, -4.0, 16.0, 15.0, 22.0, 24.0) & body
    oral_cav = _ellipsoid(X, Y, Z, 0.0, 34.0, 14.0, 26.0, 22.0, 18.0) & body

    cases: List[PatientCase] = []

    # 5. HN_Oropharynx_Bilat: Classic concave bilateral horseshoe wrapping around cord + parotids
    primary_oro = _ellipsoid(X, Y, Z, 0.0, 4.0, 12.0, 36.0, 18.0, 22.0)
    neck_l = _cylinder_z(X, Y, Z, 36.0, -10.0, 15.0, 22.0, -56.0, 28.0)
    neck_r = _cylinder_z(X, Y, Z, -36.0, -10.0, 15.0, 22.0, -56.0, 28.0)
    avoid_central = _cylinder_z(X, Y, Z, 0.0, -26.0, 16.0, 18.0, -90.0, 60.0)
    ptv5 = (primary_oro | neck_l | neck_r) & (~avoid_central) & body
    cases.append(PatientCase(
        name="HN_Oropharynx_Bilat",
        site="HN",
        description="Bilateral oropharynx horseshoe PTV wrapping around spinal cord & parotids",
        rx_gy=70.0, fractions=35, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv5,
        oars={
            "SpinalCord": cord & (~ptv5),
            "Brainstem": brainstem & (~ptv5),
            "Parotid_L": parotid_l & (~ptv5),
            "Parotid_R": parotid_r & (~ptv5),
            "OralCavity": oral_cav & (~ptv5),
        },
        oar_weights={"SpinalCord": 4.5, "Brainstem": 4.0, "Parotid_L": 2.8, "Parotid_R": 2.8, "OralCavity": 1.8},
        oar_types={"SpinalCord": "serial", "Brainstem": "serial", "Parotid_L": "parallel", "Parotid_R": "parallel", "OralCavity": "parallel"},
        oar_limits_gy={"SpinalCord": 45.0, "Brainstem": 54.0, "Parotid_L": 26.0, "Parotid_R": 26.0, "OralCavity": 35.0},
    ))

    # 6. HN_Nasopharynx: Superiorly shifted concave PTV abutting brainstem + optic apparatus + bilateral parotids
    npc_primary = _ellipsoid(X, Y, Z, 0.0, 4.0, 38.0, 34.0, 20.0, 18.0)
    npc_neck_l = _cylinder_z(X, Y, Z, 34.0, -8.0, 14.0, 20.0, -34.0, 42.0)
    npc_neck_r = _cylinder_z(X, Y, Z, -34.0, -8.0, 14.0, 20.0, -34.0, 42.0)
    avoid_bs = _ellipsoid(X, Y, Z, 0.0, -24.0, 42.0, 18.0, 17.0, 26.0) | _cylinder_z(X, Y, Z, 0.0, -28.0, 14.0, 14.0, -90.0, 30.0)
    ptv6 = (npc_primary | npc_neck_l | npc_neck_r) & (~avoid_bs) & body
    cases.append(PatientCase(
        name="HN_Nasopharynx",
        site="HN",
        description="Nasopharynx concave PTV tightly abutting brainstem, cord, and bilateral parotids",
        rx_gy=70.0, fractions=35, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv6,
        oars={
            "SpinalCord": cord & (~ptv6),
            "Brainstem": brainstem & (~ptv6),
            "Parotid_L": parotid_l & (~ptv6),
            "Parotid_R": parotid_r & (~ptv6),
            "OralCavity": oral_cav & (~ptv6),
        },
        oar_weights={"SpinalCord": 4.5, "Brainstem": 4.8, "Parotid_L": 2.8, "Parotid_R": 2.8, "OralCavity": 1.6},
        oar_types={"SpinalCord": "serial", "Brainstem": "serial", "Parotid_L": "parallel", "Parotid_R": "parallel", "OralCavity": "parallel"},
        oar_limits_gy={"SpinalCord": 45.0, "Brainstem": 54.0, "Parotid_L": 26.0, "Parotid_R": 26.0, "OralCavity": 35.0},
    ))

    # 7. HN_Larynx_BilatNeck: Inferiorly shifted bilateral neck + larynx horseshoe around cord & esophagus
    larynx_core = _ellipsoid(X, Y, Z, 0.0, 10.0, -22.0, 26.0, 18.0, 24.0)
    l_neck_l = _cylinder_z(X, Y, Z, 36.0, -8.0, 15.0, 21.0, -64.0, 8.0)
    l_neck_r = _cylinder_z(X, Y, Z, -36.0, -8.0, 15.0, 21.0, -64.0, 8.0)
    ptv7 = (larynx_core | l_neck_l | l_neck_r) & (~avoid_central) & body
    cases.append(PatientCase(
        name="HN_Larynx_BilatNeck",
        site="HN",
        description="Larynx + bilateral neck horseshoe PTV wrapping around spinal cord",
        rx_gy=70.0, fractions=35, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv7,
        oars={
            "SpinalCord": cord & (~ptv7),
            "Brainstem": brainstem & (~ptv7),
            "Parotid_L": parotid_l & (~ptv7),
            "Parotid_R": parotid_r & (~ptv7),
            "OralCavity": oral_cav & (~ptv7),
        },
        oar_weights={"SpinalCord": 4.5, "Brainstem": 2.5, "Parotid_L": 2.6, "Parotid_R": 2.6, "OralCavity": 1.8},
        oar_types={"SpinalCord": "serial", "Brainstem": "serial", "Parotid_L": "parallel", "Parotid_R": "parallel", "OralCavity": "parallel"},
        oar_limits_gy={"SpinalCord": 45.0, "Brainstem": 54.0, "Parotid_L": 26.0, "Parotid_R": 26.0, "OralCavity": 35.0},
    ))

    # 8. HN_Unilateral_Tonsil: Asymmetric unilateral tonsil/neck PTV abutting ipsilateral parotid & cord
    tonsil_prim = _ellipsoid(X, Y, Z, 22.0, 6.0, 10.0, 22.0, 20.0, 22.0)
    tonsil_neck = _cylinder_z(X, Y, Z, 34.0, -10.0, 16.0, 22.0, -54.0, 26.0)
    ptv8 = (tonsil_prim | tonsil_neck) & (~avoid_central) & body
    cases.append(PatientCase(
        name="HN_Unilateral_Tonsil",
        site="HN",
        description="Unilateral tonsil + ipsilateral neck PTV abutting parotid, oral cavity, and cord",
        rx_gy=70.0, fractions=35, voxel_mm=voxel_mm, grid_shape=X.shape,
        coords_mm=coords, body=body, ptv=ptv8,
        oars={
            "SpinalCord": cord & (~ptv8),
            "Brainstem": brainstem & (~ptv8),
            "Parotid_L": parotid_l & (~ptv8),
            "Parotid_R": parotid_r & (~ptv8),
            "OralCavity": oral_cav & (~ptv8),
        },
        oar_weights={"SpinalCord": 4.5, "Brainstem": 3.5, "Parotid_L": 2.5, "Parotid_R": 3.0, "OralCavity": 2.2},
        oar_types={"SpinalCord": "serial", "Brainstem": "serial", "Parotid_L": "parallel", "Parotid_R": "parallel", "OralCavity": "parallel"},
        oar_limits_gy={"SpinalCord": 45.0, "Brainstem": 54.0, "Parotid_L": 26.0, "Parotid_R": 26.0, "OralCavity": 35.0},
    ))

    return cases


def build_all_cases(voxel_mm: float = 3.0) -> List[PatientCase]:
    return build_prostate_cohort(voxel_mm) + build_hn_cohort(voxel_mm)


if __name__ == "__main__":
    cases = build_all_cases()
    for c in cases:
        oar_str = ", ".join(f"{k}:{np.sum(v)*c.voxel_vol_cc:.1f}cc" for k, v in c.oars.items())
        print(f"{c.name:22s} | {c.site:8s} | PTV={c.ptv_vol_cc():6.1f} cc | {oar_str}")
