"""Hierarchical GIS/LiDAR screening pipeline for pre-telescopic sightline
equalization, modular metrology, and curved-Earth visibility analysis.

Version: 2.3 (with Stage 5 vernier acuity vertical resolution reporting and
Stage 6 cardinal fallback).
License: GPL-3.0-only
Author: Wojciech Sobieściak (ORCID: 0009-0004-7752-3595)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from skimage.transform import probabilistic_hough_line

EARTH_RADIUS_M = 6_371_000.0

SHARED_CORE_AXES_DEG: Tuple[float, ...] = (18.0, 198.0, 108.0, 288.0)

BRANCH_A_MOD11_AXES_DEG: Tuple[float, ...] = (
    6.0, 24.0, 66.0, 84.0, 102.0, 132.0,
    186.0, 204.0, 246.0, 264.0, 282.0, 312.0,
)
BRANCH_B_MOD3_AXES_DEG: Tuple[float, ...] = tuple(float(a) for a in range(0, 360, 18))

BRANCH_A_MULTIPLES: Tuple[int, ...] = (11, 22, 33, 44, 55, 66, 77, 154)
BRANCH_B_MULTIPLES: Tuple[int, ...] = (9, 15, 18, 27, 30, 36, 42, 600, 900, 1800)

VERNIER_ARCSEC_RANGE: Tuple[float, float] = (10.0, 15.0)
TURN_180_THRESHOLD_DEG: float = 0.03


@dataclass(frozen=True)
class LineSegment:
    """Extracted planar linear feature in projected metric coordinates."""

    x0_m: float
    y0_m: float
    x1_m: float
    y1_m: float
    length_m: float
    azimuth_deg: float


def angular_diff_deg(a: float, b: float) -> float:
    """Shortest angular difference in degrees on [0, 180]."""
    diff = abs((a - b) % 360.0)
    return min(diff, 360.0 - diff)


def undirected_axial_diff_deg(a: float, b: float) -> float:
    """Shortest axial difference modulo 180 degrees on [0, 90]."""
    diff = abs((a - b) % 180.0)
    return min(diff, 180.0 - diff)


def refraction_from_elevation_m(elevation_m_asl: float) -> float:
    """Select altitude-scaled terrestrial refraction coefficient k."""
    if elevation_m_asl < 500.0:
        return 0.13
    if elevation_m_asl < 3_000.0:
        return 0.11
    return 0.10


def apparent_elevation_deg(
    target_h_m: float,
    observer_h_m: float,
    distance_m: float,
    refraction_k: float,
    earth_radius_m: float = EARTH_RADIUS_M,
) -> float:
    """Apparent vertical angle accounting for Earth curvature and refraction."""
    if distance_m <= 0.0:
        raise ValueError("distance_m must be strictly positive")
    curvature_drop_m = (1.0 - refraction_k) * (distance_m ** 2) / (2.0 * earth_radius_m)
    return math.degrees(math.atan((target_h_m - observer_h_m - curvature_drop_m) / distance_m))


def compute_vernier_dz_m(
    slant_distance_m: float,
    viewing_mode: str = "same_frame",
) -> Dict[str, float]:
    """Compute minimum naked-eye resolvable vertical offset dz = r * theta.

    Does not clip arm lengths; reports physical vertical sensitivity alongside
    the 180-degree turn naked-eye threshold (0.03 deg) so DEM noise can be
    compared directly against visual acuity.
    """
    if slant_distance_m < 0.0:
        raise ValueError("slant_distance_m must be non-negative")
    theta_low_rad = math.radians(VERNIER_ARCSEC_RANGE[0] / 3600.0)
    theta_high_rad = math.radians(VERNIER_ARCSEC_RANGE[1] / 3600.0)
    theta_mid_rad = math.radians(12.5 / 3600.0)
    theta_turn_rad = math.radians(TURN_180_THRESHOLD_DEG)

    dz_vernier_min_m = slant_distance_m * theta_low_rad
    dz_vernier_max_m = slant_distance_m * theta_high_rad
    dz_vernier_mid_m = slant_distance_m * theta_mid_rad
    dz_turn_180_m = slant_distance_m * theta_turn_rad
    active_dz_m = dz_turn_180_m if viewing_mode == "turn_180" else dz_vernier_mid_m

    return {
        "viewing_mode": viewing_mode,
        "vernier_dz_min_m": round(dz_vernier_min_m, 4),
        "vernier_dz_mid_m": round(dz_vernier_mid_m, 4),
        "vernier_dz_max_m": round(dz_vernier_max_m, 4),
        "turn_180_dz_m": round(dz_turn_180_m, 4),
        "active_dz_m": round(active_dz_m, 4),
    }


def stage1_extract_lines(
    binary_mask: np.ndarray,
    pixel_size_m: float,
    min_length_m: float = 300.0,
    line_gap_px: int = 5,
    hough_threshold: int = 25,
) -> List[LineSegment]:
    """Extract planar line segments from a binary micro-relief mask."""
    min_len_px = max(2, int(round(min_length_m / pixel_size_m)))
    raw_lines = probabilistic_hough_line(
        binary_mask.astype(bool),
        threshold=hough_threshold,
        line_length=min_len_px,
        line_gap=line_gap_px,
    )
    segments: List[LineSegment] = []
    for (c0, r0), (c1, r1) in raw_lines:
        dx_m = (c1 - c0) * pixel_size_m
        dy_m = (r0 - r1) * pixel_size_m
        length_m = math.hypot(dx_m, dy_m)
        if length_m < min_length_m:
            continue
        az_deg = math.degrees(math.atan2(dx_m, dy_m)) % 360.0
        segments.append(
            LineSegment(
                x0_m=c0 * pixel_size_m,
                y0_m=r0 * pixel_size_m,
                x1_m=c1 * pixel_size_m,
                y1_m=r1 * pixel_size_m,
                length_m=length_m,
                azimuth_deg=az_deg,
            )
        )
    return segments


def stage2_shared_core_gate(
    segments: Sequence[LineSegment],
    tol_deg: float = 1.5,
) -> List[LineSegment]:
    """Keep lines aligned with the shared axial gate (18/198 and 108/288 deg)."""
    hits: List[LineSegment] = []
    for seg in segments:
        if any(angular_diff_deg(seg.azimuth_deg, axis) <= tol_deg for axis in SHARED_CORE_AXES_DEG):
            hits.append(seg)
    return hits


def stage3_branch_classification(
    segments: Sequence[LineSegment],
    tol_deg: float = 1.5,
) -> Dict[str, object]:
    """Classify surrounding lines into Branch A (mod 11) or Branch B (mod 3)."""
    hits_a = [
        s for s in segments
        if any(angular_diff_deg(s.azimuth_deg, ax) <= tol_deg for ax in BRANCH_A_MOD11_AXES_DEG)
    ]
    hits_b = [
        s for s in segments
        if any(angular_diff_deg(s.azimuth_deg, ax) <= tol_deg for ax in BRANCH_B_MOD3_AXES_DEG)
    ]
    if len(hits_a) >= len(hits_b) and len(hits_a) > 0:
        winner = "BRANCH_A_MOD11"
    elif len(hits_b) > 0:
        winner = "BRANCH_B_MOD3"
    else:
        winner = "UNCLASSIFIED"
    return {
        "selected_branch": winner,
        "branch_a_count": len(hits_a),
        "branch_b_count": len(hits_b),
    }


def stage4_targeted_metrology(
    segments: Sequence[LineSegment],
    selected_branch: str,
    unit_m: float,
    rel_tol: float = 0.03,
) -> Dict[str, object]:
    """Match segment lengths against branch-specific modular multiples."""
    multiples = BRANCH_A_MULTIPLES if selected_branch == "BRANCH_A_MOD11" else BRANCH_B_MULTIPLES
    matched: List[Dict[str, float]] = []
    for seg in segments:
        for m in multiples:
            target_m = m * unit_m
            rel_err = abs(seg.length_m - target_m) / target_m
            if rel_err <= rel_tol:
                matched.append(
                    {
                        "length_m": round(seg.length_m, 2),
                        "multiple": m,
                        "target_m": round(target_m, 2),
                        "rel_error": round(rel_err, 4),
                    }
                )
                break
    return {
        "branch": selected_branch,
        "unit_m": unit_m,
        "matched_count": len(matched),
        "matches": matched,
    }


def _refraction_visibility_cap_m(
    d_half_m: float,
    delta_h_m: float,
    refraction_k: float,
    min_angle_deg: float = TURN_180_THRESHOLD_DEG,
) -> float:
    """Maximum perpendicular arm b where apparent angle remains >= min_angle_deg."""
    a_coeff = (1.0 - refraction_k) / (2.0 * EARTH_RADIUS_M)
    b_coeff = math.tan(math.radians(min_angle_deg))
    c_coeff = -delta_h_m
    disc = b_coeff ** 2 - 4.0 * a_coeff * c_coeff
    if disc <= 0.0:
        return 0.0
    r_max_m = (-b_coeff + math.sqrt(disc)) / (2.0 * a_coeff)
    if r_max_m <= d_half_m:
        return 0.0
    return math.sqrt(r_max_m ** 2 - d_half_m ** 2)


def stage5_apollonius_sightline_test(
    segments: Sequence[LineSegment],
    dh1_m: float,
    dh2_m: float,
    baseline_m: float,
    axis_az_deg: float,
    station_elevation_m_asl: float,
    refraction_k: Optional[float] = None,
    equal_ratio_eps: float = 0.02,
    ratio_bounds: Tuple[float, float] = (0.25, 0.40),
    az_tol_deg: float = 1.5,
    dem_vertical_uncertainty_m: Optional[float] = None,
) -> Dict[str, object]:
    """Evaluate 3D Circle of Apollonius equalization (finite R vs. R -> inf).

    Reports `vernier_dz_m` (10-15 arcsec for same-frame exterior loci and
    0.03 deg for 180-degree turn interior/bisector loci) without altering the
    lateral arm-length bounds. Optionally flags whether DEM vertical error
    exceeds the naked-eye resolution threshold.
    """
    k_val = (
        refraction_from_elevation_m(station_elevation_m_asl)
        if refraction_k is None
        else refraction_k
    )
    ratio = dh1_m / dh2_m
    is_bisector = abs(ratio - 1.0) <= equal_ratio_eps

    if is_bisector:
        d_half_m = 0.5 * baseline_m
        mean_dh_m = 0.5 * (dh1_m + dh2_m)
        perp_az_1 = (axis_az_deg - 90.0) % 360.0
        perp_az_2 = (axis_az_deg + 90.0) % 360.0

        vis_cap_m = _refraction_visibility_cap_m(d_half_m, mean_dh_m, k_val)
        inner_max_m = min(ratio_bounds[0] * d_half_m, vis_cap_m)
        outer_max_m = min(ratio_bounds[1] * d_half_m, vis_cap_m)

        near_hits = [
            s for s in segments
            if undirected_axial_diff_deg(s.azimuth_deg, perp_az_1) <= az_tol_deg
            and s.length_m <= max(inner_max_m, 1.0)
        ]
        lateral_hits = [
            s for s in segments
            if undirected_axial_diff_deg(s.azimuth_deg, perp_az_1) <= az_tol_deg
            and inner_max_m < s.length_m <= outer_max_m
        ]

        slant_mid_m = d_half_m
        slant_outer_m = math.hypot(d_half_m, outer_max_m)
        vernier_info = compute_vernier_dz_m(slant_mid_m, viewing_mode="turn_180")
        vernier_outer = compute_vernier_dz_m(slant_outer_m, viewing_mode="turn_180")

        dem_resolves_eye = (
            None
            if dem_vertical_uncertainty_m is None
            else dem_vertical_uncertainty_m <= vernier_info["active_dz_m"]
        )

        return {
            "geometry_regime": "BISECTOR_LIMIT_R_INF",
            "refraction_k": k_val,
            "bisector_azimuths_deg": (round(perp_az_1, 2), round(perp_az_2, 2)),
            "near_axis_zone_m": (0.0, round(inner_max_m, 1)),
            "lateral_base_zone_m": (round(inner_max_m, 1), round(outer_max_m, 1)),
            "refraction_visibility_cap_m": round(vis_cap_m, 1),
            "near_axis_hit_count": len(near_hits),
            "lateral_base_hit_count": len(lateral_hits),
            "passed": (len(near_hits) + len(lateral_hits)) > 0,
            "vernier_dz_m": vernier_info,
            "vernier_dz_outer_m": vernier_outer["active_dz_m"],
            "dem_within_visual_threshold": dem_resolves_eye,
        }

    # Finite-radius Apollonius circle (harmonic conjugate loci along axis)
    lam = min(dh1_m, dh2_m) / max(dh1_m, dh2_m)
    d_ext_m = baseline_m * lam / (1.0 - lam)
    d_int_m = baseline_m * lam / (1.0 + lam)
    radius_m = 0.5 * (d_ext_m + d_int_m)

    vernier_ext = compute_vernier_dz_m(d_ext_m, viewing_mode="same_frame")
    vernier_int = compute_vernier_dz_m(d_int_m, viewing_mode="turn_180")

    dem_resolves_eye = (
        None
        if dem_vertical_uncertainty_m is None
        else dem_vertical_uncertainty_m <= vernier_ext["active_dz_m"]
    )

    return {
        "geometry_regime": "FINITE_APOLLONIUS_CIRCLE",
        "refraction_k": k_val,
        "lambda_ratio": round(lam, 4),
        "exterior_distance_from_lower_m": round(d_ext_m, 1),
        "interior_distance_from_lower_m": round(d_int_m, 1),
        "apollonius_radius_m": round(radius_m, 1),
        "passed": True,
        "vernier_dz_m": vernier_ext,
        "vernier_dz_interior_turn_m": vernier_int,
        "dem_within_visual_threshold": dem_resolves_eye,
    }


def stage6_cardinal_fallback(
    segments: Sequence[LineSegment],
    stage5_result: Dict[str, object],
    cardinal_tol_deg: float = 1.0,
    ratio_target: float = 2.0,
    ratio_rel_tol: float = 0.05,
) -> Dict[str, object]:
    """Terminal fallback for orthogonal cardinal frames (e.g., 1:2 frames)."""
    ns_segs = [s for s in segments if undirected_axial_diff_deg(s.azimuth_deg, 0.0) <= cardinal_tol_deg]
    ew_segs = [s for s in segments if undirected_axial_diff_deg(s.azimuth_deg, 90.0) <= cardinal_tol_deg]

    paired = False
    for a in ns_segs:
        for b in ew_segs:
            hi, lo = max(a.length_m, b.length_m), min(a.length_m, b.length_m)
            if lo > 0.0 and abs((hi / lo) - ratio_target) / ratio_target <= ratio_rel_tol:
                paired = True
                break
        if paired:
            break

    passed_3d = bool(stage5_result.get("passed", False))
    return {
        "ns_count": len(ns_segs),
        "ew_count": len(ew_segs),
        "orthogonal_ratio_match": paired,
        "passed_3d_visibility": passed_3d,
        "accepted": paired and passed_3d,
    }


def run_hierarchical_pipeline(
    segments: Sequence[LineSegment],
    dh1_m: float,
    dh2_m: float,
    baseline_m: float,
    axis_az_deg: float,
    station_elevation_m_asl: float,
    unit_m: float,
    dem_vertical_uncertainty_m: Optional[float] = None,
) -> Dict[str, object]:
    """Run the full 6-stage screening cascade."""
    gate_hits = stage2_shared_core_gate(segments)
    stage5_res = stage5_apollonius_sightline_test(
        segments=segments,
        dh1_m=dh1_m,
        dh2_m=dh2_m,
        baseline_m=baseline_m,
        axis_az_deg=axis_az_deg,
        station_elevation_m_asl=station_elevation_m_asl,
        dem_vertical_uncertainty_m=dem_vertical_uncertainty_m,
    )

    if not gate_hits:
        fallback = stage6_cardinal_fallback(segments, stage5_res)
        status = "CARDINAL_FALLBACK_CANDIDATE" if fallback["accepted"] else "REJECTED_AT_GATE"
        return {
            "status": status,
            "shared_core_hits": 0,
            "stage5_sightline": stage5_res,
            "stage6_cardinal_fallback": fallback,
        }

    branch_res = stage3_branch_classification(segments)
    metrology_res = stage4_targeted_metrology(
        segments=segments,
        selected_branch=str(branch_res["selected_branch"]),
        unit_m=unit_m,
    )
    return {
        "status": "PRIMARY_SHARED_CORE",
        "shared_core_hits": len(gate_hits),
        "stage3_branch": branch_res,
        "stage4_metrology": metrology_res,
        "stage5_sightline": stage5_res,
    }
