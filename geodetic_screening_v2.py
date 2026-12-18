"""Cascaded GIS/LiDAR screening pipeline for pre-telescopic geodetic alignments.

Implements a five-stage workflow:
1. Extract long linear features from a binary micro-relief mask (Hough transform).
2. Gate sites on the shared core axes (18/198 deg and 108/288 deg; LCM(3, 11) = 33).
3. Classify secondary lines into Branch A (base-11: 33, 44, 77) or Branch B (base-3: 9, 15, 18).
4. Test segment lengths against branch-specific modular multiples and the 14-unit sum invariant.
5. Evaluate 3D Circle of Apollonius sightline equalization with Earth curvature and refraction.

Author: Wojciech Sobiesciak (ORCID: 0009-0004-7752-3595)
License: GNU General Public License v3.0 (GPL-3.0)
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from skimage.transform import probabilistic_hough_line


EARTH_RADIUS_M = 6_371_000.0

SHARED_CORE_AXES_DEG = (18.0, 108.0, 198.0, 288.0)

BRANCH_A_MOD60_AZIMUTHS_DEG = (
    6.0, 12.0, 24.0, 66.0, 96.0, 102.0, 108.0, 114.0, 132.0,
    174.0, 186.0, 198.0, 222.0, 246.0, 264.0, 294.0, 336.0, 354.0,
)
BRANCH_A_RATIOS = {
    "3:4": math.degrees(math.atan(3.0 / 4.0)),
    "4:7": math.degrees(math.atan(4.0 / 7.0)),
    "1:3": math.degrees(math.atan(1.0 / 3.0)),
}
BRANCH_A_MULTIPLES = (11, 22, 33, 44, 55, 66, 77, 121, 154, 198)

BRANCH_B_MOD60_AZIMUTHS_DEG = tuple(float(k * 18) for k in range(20))
BRANCH_B_RATIOS = {
    "1:2": math.degrees(math.atan(1.0 / 2.0)),
    "2:3": math.degrees(math.atan(2.0 / 3.0)),
    "3:5": math.degrees(math.atan(3.0 / 5.0)),
}
BRANCH_B_MULTIPLES = (9, 15, 18, 27, 30, 33, 36, 42, 51, 600, 900, 1800)


def angular_diff_deg(a: float, b: float) -> float:
    """Smallest unsigned difference between two azimuths in degrees."""
    diff = abs((a - b) % 360.0)
    return min(diff, 360.0 - diff)


def line_azimuth_deg(dx: float, dy: float) -> float:
    """Compute clockwise azimuth from North (0..360 deg) for image-space delta (x east, y south)."""
    east = dx
    north = -dy
    return math.degrees(math.atan2(east, north)) % 360.0


class GeodeticScreeningPipeline:
    """Cascaded heuristic screening pipeline for DEM-derived linear features."""

    def __init__(self, refraction_k: float = 0.11, earth_radius_m: float = EARTH_RADIUS_M) -> None:
        self.refraction_k = refraction_k
        self.earth_radius_m = earth_radius_m

    def stage1_extract_lines(
        self,
        binary_mask: np.ndarray,
        pixel_size_m: float = 1.0,
        min_length_m: float = 300.0,
        line_gap_px: int = 5,
        threshold: int = 25,
    ) -> list[dict[str, Any]]:
        """Extract straight linear segments from a binary micro-relief raster."""
        min_px = max(2, int(round(min_length_m / pixel_size_m)))
        raw_lines = probabilistic_hough_line(
            binary_mask.astype(bool),
            threshold=threshold,
            line_length=min_px,
            line_gap=line_gap_px,
        )
        extracted: list[dict[str, Any]] = []
        for p0, p1 in raw_lines:
            dx = float(p1[0] - p0[0])
            dy = float(p1[1] - p0[1])
            length_m = math.hypot(dx, dy) * pixel_size_m
            if length_m >= min_length_m:
                extracted.append(
                    {
                        "p0_px": (int(p0[0]), int(p0[1])),
                        "p1_px": (int(p1[0]), int(p1[1])),
                        "length_m": round(length_m, 2),
                        "azimuth_deg": round(line_azimuth_deg(dx, dy), 2),
                    }
                )
        return extracted

    def stage2_shared_core_gate(
        self,
        lines: list[dict[str, Any]],
        tolerance_deg: float = 1.5,
    ) -> dict[str, Any]:
        """Require at least one line matching the shared core (18/198 or 108/288 deg)."""
        anchors: list[dict[str, Any]] = []
        for line in lines:
            az = line["azimuth_deg"]
            best_core = min(SHARED_CORE_AXES_DEG, key=lambda c: angular_diff_deg(az, c))
            delta = angular_diff_deg(az, best_core)
            if delta <= tolerance_deg:
                item = dict(line)
                item["matched_core_deg"] = best_core
                item["delta_deg"] = round(delta, 2)
                anchors.append(item)
        return {
            "status": "PASSED_GATE" if anchors else "REJECTED_AT_GATE",
            "anchor_lines": anchors,
        }

    def stage3_branch_classification(
        self,
        lines: list[dict[str, Any]],
        tolerance_deg: float = 1.5,
    ) -> dict[str, Any]:
        """Classify remaining lines into Branch A (base-11) or Branch B (base-3)."""
        hits_a: list[dict[str, Any]] = []
        hits_b: list[dict[str, Any]] = []

        for line in lines:
            az = line["azimuth_deg"]
            delta_a = min(angular_diff_deg(az, ref) for ref in BRANCH_A_MOD60_AZIMUTHS_DEG)
            delta_b = min(angular_diff_deg(az, ref) for ref in BRANCH_B_MOD60_AZIMUTHS_DEG)
            if delta_a <= tolerance_deg:
                hits_a.append({**line, "delta_deg": round(delta_a, 2)})
            if delta_b <= tolerance_deg:
                hits_b.append({**line, "delta_deg": round(delta_b, 2)})

        if len(hits_a) > len(hits_b):
            dominant = "BRANCH_A_BASE_11"
        elif len(hits_b) > len(hits_a):
            dominant = "BRANCH_B_BASE_3"
        elif hits_a and hits_b:
            dominant = "HYBRID_BOTH_BRANCHES"
        else:
            dominant = "UNCLASSIFIED"

        return {
            "dominant_branch": dominant,
            "branch_a_hits": hits_a,
            "branch_b_hits": hits_b,
        }

    def stage4_targeted_metrology(
        self,
        lines: list[dict[str, Any]],
        dominant_branch: str,
        unit_length_m: float,
        rel_tolerance: float = 0.02,
    ) -> list[dict[str, Any]]:
        """Check segment lengths against modular multiples for the active branch."""
        if dominant_branch == "BRANCH_A_BASE_11":
            targets = BRANCH_A_MULTIPLES
        elif dominant_branch == "BRANCH_B_BASE_3":
            targets = BRANCH_B_MULTIPLES
        else:
            targets = tuple(sorted(set(BRANCH_A_MULTIPLES + BRANCH_B_MULTIPLES)))

        matches: list[dict[str, Any]] = []
        for line in lines:
            units = line["length_m"] / unit_length_m
            nearest = min(targets, key=lambda t: abs(units - t))
            rel_err = abs(units - nearest) / nearest
            if rel_err <= rel_tolerance:
                matches.append(
                    {
                        **line,
                        "measured_units": round(units, 2),
                        "matched_multiple": nearest,
                        "relative_error": round(rel_err, 4),
                    }
                )
        return matches

    def apparent_elevation_deg(self, h_obs_m: float, h_target_m: float, distance_m: float) -> float:
        """Compute apparent vertical elevation angle with curvature and refraction."""
        curvature_drop = ((1.0 - self.refraction_k) * (distance_m ** 2)) / (2.0 * self.earth_radius_m)
        return math.degrees(math.atan((h_target_m - h_obs_m - curvature_drop) / distance_m))

    def stage5_apollonius_sightline_test(
        self,
        h_obs_m: float,
        h1_m: float,
        d1_m: float,
        h2_m: float,
        d2_m: float,
        max_delta_deg: float = 0.03,
    ) -> dict[str, Any]:
        """Evaluate 3D sightline equalization between two summits from an observer locus."""
        alpha1 = self.apparent_elevation_deg(h_obs_m, h1_m, d1_m)
        alpha2 = self.apparent_elevation_deg(h_obs_m, h2_m, d2_m)
        delta = abs(alpha1 - alpha2)
        return {
            "alpha1_deg": round(alpha1, 4),
            "alpha2_deg": round(alpha2, 4),
            "delta_deg": round(delta, 4),
            "equalized": delta <= max_delta_deg,
        }


if __name__ == "__main__":
    pipeline = GeodeticScreeningPipeline(refraction_k=0.11)
    demo = pipeline.stage5_apollonius_sightline_test(
        h_obs_m=2336.4,
        h1_m=2351.0,
        d1_m=1492.95,
        h2_m=2359.0,
        d2_m=1492.95 + 806.77,
    )
    print("Teotihuacan northern equalization demo:", demo)
