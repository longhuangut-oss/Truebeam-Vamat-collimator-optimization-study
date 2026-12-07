"""
Varian TrueBeam Delivery Time, Monitor Unit (MU), and Modulation Complexity Model
=================================================================================
Models standard clinical Varian TrueBeam (6 MV flattened, 600 MU/min) delivery
constraints for:
  - 1-Arc Fixed Collimator (0 deg or 30 deg): 1 continuous 358 deg RapidArc field
  - 2-Arc Fixed Collimator (30 deg / 330 deg): 2 continuous 358 deg RapidArc fields
  - 20-deg Segmented Collimator-Rotated Arc: 18 contiguous sub-arcs (17 x 20 deg + 1 x 18 deg)
    delivered sequentially with Varian Auto-Field Sequencing (AFS).

Mechanical parameters (Varian TrueBeam clinical specifications):
  - Max gantry speed:      6.0 deg/s
  - Max collimator speed: 15.0 deg/s
  - Max dose rate (6 MV): 600 MU/min (10.0 MU/s)
  - AFS inter-field mode-up / verification overhead: 2.5 s per field transition
  - Manual field sequencing (reported for comparison): 8.0 s per field transition
"""

from dataclasses import dataclass
from typing import List
import numpy as np


MAX_GANTRY_SPEED_DPS = 6.0      # deg/s
MAX_COLL_SPEED_DPS = 15.0       # deg/s
MAX_DOSE_RATE_MUPM = 600.0      # MU/min (6 MV flattened)
AFS_OVERHEAD_SEC = 2.5          # TrueBeam Auto-Field Sequencing mode-up per sub-arc
MANUAL_OVERHEAD_SEC = 8.0       # Manual mode-up per sub-arc (worst-case without AFS)


@dataclass
class DeliveryMetrics:
    strategy: str
    n_fields: int
    total_mu_per_fx: float
    mean_aperture_area_cm2: float
    mean_leaf_span_mm: float
    total_coll_slew_deg: float
    beam_on_sec: float
    coll_slew_sec: float
    afs_overhead_sec: float
    total_delivery_afs_sec: float
    total_delivery_manual_sec: float


def _tb_signed_angle(c_deg: float) -> float:
    c = c_deg % 360.0
    return c if c <= 180.0 else c - 360.0


def estimate_truebeam_delivery(
    strategy: str,
    sector_coll_angles: List[float],
    sector_spans_deg: List[float],
    sector_mus_per_fx: List[float],
    mean_aperture_area_cm2: float,
    mean_leaf_span_mm: float,
    is_two_arc: bool = False,
) -> DeliveryMetrics:
    """
    Estimate per-fraction TrueBeam 6 MV (600 MU/min) delivery time and mechanical metrics.
    """
    if is_two_arc:
        # 2 continuous 358 deg arcs (Arc 1 CW at 30 deg, Arc 2 CCW at 330 deg)
        n_fields = 2
        half = len(sector_mus_per_fx) // 2
        mu_arc1 = float(np.sum(sector_mus_per_fx[:half]))
        mu_arc2 = float(np.sum(sector_mus_per_fx[half:]))
        t_arc1 = max(358.0 / MAX_GANTRY_SPEED_DPS, mu_arc1 / (MAX_DOSE_RATE_MUPM / 60.0))
        t_arc2 = max(358.0 / MAX_GANTRY_SPEED_DPS, mu_arc2 / (MAX_DOSE_RATE_MUPM / 60.0))
        beam_on_sec = t_arc1 + t_arc2
        total_coll_slew = abs(_tb_signed_angle(330.0) - _tb_signed_angle(30.0))  # 60 deg
        coll_slew_sec = total_coll_slew / MAX_COLL_SPEED_DPS
        afs_overhead = AFS_OVERHEAD_SEC * (n_fields - 1)
        manual_overhead = MANUAL_OVERHEAD_SEC * (n_fields - 1)
        total_mu = mu_arc1 + mu_arc2
    elif len(set(round(a, 1) for a in sector_coll_angles)) == 1 and "Seg20" not in strategy:
        # Single continuous 358 deg arc
        n_fields = 1
        total_mu = float(np.sum(sector_mus_per_fx))
        beam_on_sec = max(358.0 / MAX_GANTRY_SPEED_DPS, total_mu / (MAX_DOSE_RATE_MUPM / 60.0))
        total_coll_slew = 0.0
        coll_slew_sec = 0.0
        afs_overhead = 0.0
        manual_overhead = 0.0
    else:
        # 18 contiguous 20 deg sub-arcs (17 x 20 deg + 1 x 18 deg)
        n_fields = len(sector_spans_deg)
        total_mu = float(np.sum(sector_mus_per_fx))
        beam_on_sec = 0.0
        for span, mu in zip(sector_spans_deg, sector_mus_per_fx):
            t_gantry = span / MAX_GANTRY_SPEED_DPS
            t_mu = mu / (MAX_DOSE_RATE_MUPM / 60.0)
            beam_on_sec += max(t_gantry, t_mu)

        total_coll_slew = 0.0
        for i in range(1, n_fields):
            slew = abs(_tb_signed_angle(sector_coll_angles[i]) - _tb_signed_angle(sector_coll_angles[i - 1]))
            total_coll_slew += slew
        coll_slew_sec = total_coll_slew / MAX_COLL_SPEED_DPS
        afs_overhead = AFS_OVERHEAD_SEC * (n_fields - 1)
        manual_overhead = MANUAL_OVERHEAD_SEC * (n_fields - 1)

    return DeliveryMetrics(
        strategy=strategy,
        n_fields=n_fields,
        total_mu_per_fx=total_mu,
        mean_aperture_area_cm2=mean_aperture_area_cm2,
        mean_leaf_span_mm=mean_leaf_span_mm,
        total_coll_slew_deg=total_coll_slew,
        beam_on_sec=beam_on_sec,
        coll_slew_sec=coll_slew_sec,
        afs_overhead_sec=afs_overhead,
        total_delivery_afs_sec=beam_on_sec + coll_slew_sec + afs_overhead,
        total_delivery_manual_sec=beam_on_sec + coll_slew_sec + manual_overhead,
    )
