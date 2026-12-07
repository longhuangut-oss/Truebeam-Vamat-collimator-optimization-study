"""
DICOM-RT Plan (.dcm) & Varian TrueBeam Developer Mode XML (.xml) Exporter
=========================================================================
Reads the generated Varian Millennium 120 dynamic .mlc files and mlc_manifest.csv
to export:
  1. Valid DICOM-RT Plan files (SOP Class 1.2.840.10008.5.1.4.1.1.481.5) for all
     8 cases x 4 VMAT strategies (32 RTPLAN .dcm files), using exact DICOM IEC 61217
     Millennium 120 MLCX 120-leaf positions (mm), LeafPositionBoundaries, ASYMX/ASYMY
     jaws, GantryAngle/Direction, BeamLimitingDeviceAngle (collimator), and realistic
     clinical BeamMeterset (MU/fx).
  2. Varian TrueBeam Developer Mode XML files (SchemaVersion 1.0) for Seg20_OptColl
     across all 8 cases, containing all 18 contiguous 20-deg sub-beams with automated
     collimator angles and dynamic Millennium 120 MLC control points.
"""

import datetime
from pathlib import Path
from typing import Dict, List, Tuple
import numpy as np
import pandas as pd
import pydicom
from pydicom.dataset import Dataset, FileDataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import ExplicitVRLittleEndian, generate_uid

from mlc_physics import LEAF_EDGES_MM

BASE_DIR = Path(__file__).resolve().parent
DICOM_ROOT = BASE_DIR / "dicom_rtplans"
XML_ROOT = BASE_DIR / "truebeam_xml"

RT_PLAN_SOP_CLASS_UID = "1.2.840.10008.5.1.4.1.1.481.5"


def parse_varian_mlc(mlc_path: Path) -> Tuple[List[float], List[float], float, np.ndarray, np.ndarray]:
    """
    Parse a Varian File Rev H .mlc file.
    Returns (gantry_list_deg, index_list, coll_deg, A_cm[n_cp, 60], B_cm[n_cp, 60]).
    """
    gantries: List[float] = []
    indices: List[float] = []
    coll_deg = 0.0
    A_rows: List[np.ndarray] = []
    B_rows: List[np.ndarray] = []

    cur_A = None
    cur_B = None
    for raw in mlc_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or "=" not in line:
            continue
        k, v = [p.strip() for p in line.split("=", 1)]
        if k == "Field":
            if cur_A is not None:
                A_rows.append(cur_A)
                B_rows.append(cur_B)
            cur_A = np.zeros(60, dtype=np.float64)
            cur_B = np.zeros(60, dtype=np.float64)
        elif k == "Index":
            indices.append(float(v))
        elif k == "Collimator":
            coll_deg = float(v)
        elif k == "Gantry":
            gantries.append(float(v))
        elif k.startswith("Leaf ") and cur_A is not None:
            tag = k.split()[1]  # e.g. "1A" or "60B"
            bank = tag[-1]
            idx = int(tag[:-1]) - 1
            if bank == "A":
                cur_A[idx] = float(v)
            else:
                cur_B[idx] = float(v)

    if cur_A is not None:
        A_rows.append(cur_A)
        B_rows.append(cur_B)

    return gantries, indices, coll_deg, np.vstack(A_rows), np.vstack(B_rows)


def _clinical_mu_per_fx(site: str, strategy: str) -> float:
    """Representative clinical 6 MV TrueBeam VMAT MU/fx (2.0 Gy/fx) scaled by strategy efficiency."""
    base = 580.0 if site == "Prostate" else 640.0
    scale = {
        "1Arc_Coll0": 1.22,
        "1Arc_Coll30": 1.00,
        "2Arc_Coll30_330": 1.38,
        "Seg20_OptColl": 0.985,
    }[strategy]
    return round(base * scale, 1)


def export_dicom_rtplan(
    case_name: str,
    site: str,
    strategy: str,
    beam_df: pd.DataFrame,
    out_path: Path,
):
    """Build and save a standards-compliant DICOM-RT Plan (.dcm) for a given Case & Strategy."""
    now = datetime.datetime.now()
    date_str = now.strftime("%Y%m%d")
    time_str = now.strftime("%H%M%S")

    sop_uid = generate_uid()
    study_uid = generate_uid()
    series_uid = generate_uid()
    for_uid = generate_uid()

    file_meta = FileMetaDataset()
    file_meta.MediaStorageSOPClassUID = RT_PLAN_SOP_CLASS_UID
    file_meta.MediaStorageSOPInstanceUID = sop_uid
    file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
    file_meta.ImplementationClassUID = generate_uid()

    ds = FileDataset(str(out_path), {}, file_meta=file_meta, preamble=b"\0" * 128)
    ds.is_little_endian = True
    ds.is_implicit_VR = False

    # Patient / Study / Series / Equipment
    ds.PatientName = f"{site}^{case_name}"
    ds.PatientID = case_name
    ds.PatientBirthDate = ""
    ds.PatientSex = "M" if site == "Prostate" else "O"
    ds.StudyDate = date_str
    ds.StudyTime = time_str
    ds.StudyInstanceUID = study_uid
    ds.SeriesInstanceUID = series_uid
    ds.FrameOfReferenceUID = for_uid
    ds.SOPClassUID = RT_PLAN_SOP_CLASS_UID
    ds.SOPInstanceUID = sop_uid
    ds.Modality = "RTPLAN"
    ds.Manufacturer = "Varian Medical Systems"
    ds.ManufacturerModelName = "TrueBeam_AutoCollOpt_Research"
    ds.SoftwareVersions = "1.0"

    # RT General Plan
    label = f"{strategy[:12]}"
    ds.RTPlanLabel = label
    ds.RTPlanName = f"{case_name}_{strategy}"
    ds.RTPlanDescription = f"TrueBeam 6MV Millennium120 VMAT ({strategy}) for {case_name}"
    ds.RTPlanDate = date_str
    ds.RTPlanTime = time_str
    ds.RTPlanGeometry = "PATIENT"

    rx_gy = 78.0 if site == "Prostate" else 70.0
    n_fx = 39 if site == "Prostate" else 35
    total_mu_fx = _clinical_mu_per_fx(site, strategy)
    n_beams = len(beam_df)
    mu_per_beam = round(total_mu_fx / max(n_beams, 1), 2)
    dose_per_beam_fx = round((rx_gy / n_fx) / max(n_beams, 1), 4)

    # Fraction Group Sequence
    fg = Dataset()
    fg.FractionGroupNumber = 1
    fg.NumberOfFractionsPlanned = n_fx
    fg.NumberOfBeams = n_beams
    fg.NumberOfBrachyApplicationSetups = 0
    ref_beams = []

    # Beam Sequence
    beams = []
    leaf_bounds_mm = [round(float(v), 1) for v in LEAF_EDGES_MM]

    for b_idx, (_, brow) in enumerate(beam_df.iterrows(), start=1):
        mlc_path = BASE_DIR / str(brow["MLC_File"])
        gantries, indices, coll_deg, A_cm, B_cm = parse_varian_mlc(mlc_path)
        n_cp = len(gantries)

        # Determine gantry rotation direction (CW vs CC)
        if "CCW" in str(brow["Beam_Name"]):
            g_dir = "CC"
        else:
            g_dir = "CW"

        # Referenced beam in FractionGroup
        rb = Dataset()
        rb.ReferencedBeamNumber = b_idx
        rb.BeamDose = dose_per_beam_fx
        rb.BeamMeterset = mu_per_beam
        ref_beams.append(rb)

        beam = Dataset()
        beam.BeamNumber = b_idx
        beam.BeamName = str(brow["Beam_Name"])[:16]
        beam.BeamDescription = f"{strategy} {brow['Beam_Name']} Coll={coll_deg:.0f}deg"
        beam.BeamType = "DYNAMIC"
        beam.RadiationType = "PHOTON"
        beam.TreatmentDeliveryType = "TREATMENT"
        beam.TreatmentMachineName = "TrueBeam"
        beam.PrimaryDosimeterUnit = "MU"
        beam.SourceAxisDistance = 1000.0
        beam.NumberOfWedges = 0
        beam.NumberOfCompensators = 0
        beam.NumberOfBoli = 0
        beam.NumberOfBlocks = 0
        beam.NumberOfControlPoints = n_cp
        beam.FinalCumulativeMetersetWeight = 1.0

        # Beam Limiting Device Sequence (ASYMX, ASYMY, MLCX)
        bld_x = Dataset()
        bld_x.RTBeamLimitingDeviceType = "ASYMX"
        bld_x.NumberOfLeafJawPairs = 1

        bld_y = Dataset()
        bld_y.RTBeamLimitingDeviceType = "ASYMY"
        bld_y.NumberOfLeafJawPairs = 1

        bld_mlc = Dataset()
        bld_mlc.RTBeamLimitingDeviceType = "MLCX"
        bld_mlc.NumberOfLeafJawPairs = 60
        bld_mlc.LeafPositionBoundaries = leaf_bounds_mm

        beam.BeamLimitingDeviceSequence = Sequence([bld_x, bld_y, bld_mlc])

        # Control Point Sequence
        x1_mm = round(float(brow["X1_cm"]) * 10.0, 1)
        x2_mm = round(float(brow["X2_cm"]) * 10.0, 1)
        y1_mm = round(float(brow["Y1_cm"]) * 10.0, 1)
        y2_mm = round(float(brow["Y2_cm"]) * 10.0, 1)

        cp_seq = []
        for k in range(n_cp):
            cp = Dataset()
            cp.ControlPointIndex = k
            cp.GantryAngle = round(float(gantries[k]), 2)
            cp.GantryRotationDirection = g_dir if k < (n_cp - 1) else "NONE"
            cp.CumulativeMetersetWeight = round(float(indices[k]), 6)

            # DICOM IEC 61217 MLCX LeafJawPositions (120 values in mm):
            # First 60 = Bank X1 (B): -B_cm * 10.0; Next 60 = Bank X2 (A): +A_cm * 10.0
            mlc_pos_mm = (
                [round(float(-v * 10.0), 2) for v in B_cm[k]]
                + [round(float(v * 10.0), 2) for v in A_cm[k]]
            )
            bld_pos_mlc = Dataset()
            bld_pos_mlc.RTBeamLimitingDeviceType = "MLCX"
            bld_pos_mlc.LeafJawPositions = mlc_pos_mm

            if k == 0:
                cp.NominalBeamEnergy = 6.0
                cp.DoseRateSet = 600.0
                cp.BeamLimitingDeviceAngle = round(float(coll_deg), 2)
                cp.BeamLimitingDeviceRotationDirection = "NONE"
                cp.PatientSupportAngle = 0.0
                cp.PatientSupportRotationDirection = "NONE"
                cp.TableTopEccentricAngle = 0.0
                cp.TableTopEccentricRotationDirection = "NONE"
                cp.TableTopVerticalPosition = 0.0
                cp.TableTopLongitudinalPosition = 0.0
                cp.TableTopLateralPosition = 0.0
                cp.IsocenterPosition = [0.0, 0.0, 0.0]

                bld_pos_x = Dataset()
                bld_pos_x.RTBeamLimitingDeviceType = "ASYMX"
                bld_pos_x.LeafJawPositions = [x1_mm, x2_mm]

                bld_pos_y = Dataset()
                bld_pos_y.RTBeamLimitingDeviceType = "ASYMY"
                bld_pos_y.LeafJawPositions = [y1_mm, y2_mm]

                cp.BeamLimitingDevicePositionSequence = Sequence([bld_pos_x, bld_pos_y, bld_pos_mlc])
            else:
                cp.BeamLimitingDevicePositionSequence = Sequence([bld_pos_mlc])

            cp_seq.append(cp)

        beam.ControlPointSequence = Sequence(cp_seq)
        beams.append(beam)

    fg.ReferencedBeamSequence = Sequence(ref_beams)
    ds.FractionGroupSequence = Sequence([fg])
    ds.BeamSequence = Sequence(beams)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    ds.save_as(str(out_path), write_like_original=False)


def export_truebeam_xml(
    case_name: str,
    site: str,
    beam_df: pd.DataFrame,
    out_path: Path,
):
    """
    Export a Varian TrueBeam Developer Mode XML (SchemaVersion 1.0) combining all
    18 contiguous 20-deg sub-arcs (Seg20_OptColl) into one deliverable sequence.
    """
    total_mu_fx = _clinical_mu_per_fx(site, "Seg20_OptColl")
    n_sec = len(beam_df)
    mu_per_sec = total_mu_fx / max(n_sec, 1)

    lines = [
        '<?xml version="1.0" encoding="utf-8"?>',
        '<VarianResearchBeam SchemaVersion="1.0">',
        "  <SetBeam>",
        "    <Id>1</Id>",
        "    <MLCModel>NDS120</MLCModel>",
        "    <Accs />",
        "    <ControlPoints>",
    ]

    cum_mu = 0.0
    for s_idx, (_, brow) in enumerate(beam_df.iterrows(), start=1):
        mlc_path = BASE_DIR / str(brow["MLC_File"])
        gantries, indices, coll_deg, A_cm, B_cm = parse_varian_mlc(mlc_path)
        n_cp = len(gantries)
        x1_cm = float(brow["X1_cm"])
        x2_cm = float(brow["X2_cm"])
        y1_cm = float(brow["Y1_cm"])
        y2_cm = float(brow["Y2_cm"])

        for k in range(n_cp):
            cp_mu = cum_mu + indices[k] * mu_per_sec
            lines.append("      <Cp>")
            if k == 0:
                lines.append("        <SubBeam>")
                lines.append(f"          <Seq>{s_idx - 1}</Seq>")
                lines.append(f"          <Name>{brow['Beam_Name']}</Name>")
                lines.append("        </SubBeam>")
                lines.append("        <Energy>6x</Energy>")
                lines.append("        <DRate>600</DRate>")
                lines.append(f"        <Y1>{abs(y1_cm):.2f}</Y1>")
                lines.append(f"        <Y2>{abs(y2_cm):.2f}</Y2>")
                lines.append(f"        <X1>{abs(x1_cm):.2f}</X1>")
                lines.append(f"        <X2>{abs(x2_cm):.2f}</X2>")
            lines.append(f"        <Mu>{cp_mu:.3f}</Mu>")
            lines.append(f"        <GantryRtn>{gantries[k]:.2f}</GantryRtn>")
            lines.append(f"        <CollRtn>{coll_deg:.2f}</CollRtn>")
            b_str = " ".join(f"{v:.2f}" for v in B_cm[k])
            a_str = " ".join(f"{v:.2f}" for v in A_cm[k])
            lines.append("        <Mlc>")
            lines.append("          <ID>1</ID>")
            lines.append(f"          <B>{b_str}</B>")
            lines.append(f"          <A>{a_str}</A>")
            lines.append("        </Mlc>")
            lines.append("      </Cp>")
        cum_mu += mu_per_sec

    lines.extend([
        "    </ControlPoints>",
        "  </SetBeam>",
        "</VarianResearchBeam>",
    ])

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    df_man = pd.read_csv(BASE_DIR / "mlc_manifest.csv")
    n_dcm = 0
    n_xml = 0

    for (case_name, site), case_grp in df_man.groupby(["Case", "Site"], sort=False):
        for strat, strat_grp in case_grp.groupby("Strategy", sort=False):
            dcm_path = DICOM_ROOT / case_name / f"RTPLAN_{case_name}_{strat}.dcm"
            export_dicom_rtplan(case_name, site, strat, strat_grp, dcm_path)
            n_dcm += 1

            if strat == "Seg20_OptColl":
                xml_path = XML_ROOT / f"TB_DevMode_{case_name}_Seg20_OptColl.xml"
                export_truebeam_xml(case_name, site, strat_grp, xml_path)
                n_xml += 1

        print(f"Exported 4 DICOM RTPLAN (.dcm) + 1 TrueBeam XML for {case_name}")

    # Verify one DICOM RTPLAN reads back cleanly via pydicom
    sample_dcm = DICOM_ROOT / "HN_Nasopharynx" / "RTPLAN_HN_Nasopharynx_Seg20_OptColl.dcm"
    ds_check = pydicom.dcmread(str(sample_dcm))
    print(f"\nVerification readback: {sample_dcm.name}")
    print(f"  SOPClassUID: {ds_check.SOPClassUID} | Modality: {ds_check.Modality}")
    print(f"  PatientID: {ds_check.PatientID} | Beams: {len(ds_check.BeamSequence)} | Fx: {ds_check.FractionGroupSequence[0].NumberOfFractionsPlanned}")
    b0 = ds_check.BeamSequence[0]
    cp0 = b0.ControlPointSequence[0]
    print(f"  Beam 1: {b0.BeamName} | CPs={b0.NumberOfControlPoints} | Gantry0={cp0.GantryAngle} | Coll={cp0.BeamLimitingDeviceAngle} | MLCX len={len(cp0.BeamLimitingDevicePositionSequence[2].LeafJawPositions)}")
    print(f"\nDone! Exported {n_dcm} DICOM-RT Plan (.dcm) files and {n_xml} TrueBeam Developer Mode (.xml) files.")


if __name__ == "__main__":
    main()
