# Metrological & Geometric Screening Specification (`pre-telescopic-geodesy-lidar`)

This document separates **heuristic screening constants** used by `geodetic_screening_v2.py` from independent archaeological verification (metric lengths, stratigraphy, background control samples, and 3D sightline physics).

## 1. Primary Shared-Core Gate (Stage 2)

- **Shared axial intersection:** `LCM(3, 11) = 33`, yielding primary screening axes at **`18° / 198°`** and **`108° / 288°`** (`±1.5°` default angular tolerance).
- **Role:** Reduces multiple-testing noise on DEM/LiDAR rasters before branch selection. Passing Stage 2 identifies a candidate alignment for downstream testing, not intentional design.

## 2. Metrological Branch Classification (Stage 3) & Targeted Multiples (Stage 4)

- **Branch A (base-11 family — `33, 44, 77`):** Additive sum `33 + 44 + 77 = 154 = 14 × 11`; secondary cycle azimuths (`84° / 264°`, `102° / 282°`, `24° / 204°`, `6° / 186°`); orthogonal ratios `3:4`, `4:7`, `1:3`.
- **Branch B (base-3 family — `9, 15, 18`):** Additive sum `9 + 15 + 18 = 42 = 14 × 3`; step directions at `18°` increments; ratios `1:2`, `2:3`, `3:5`.
- **Regional scope rule:** Region-specific scribal ratio tables (such as the 15 right-triangle row ratios on Old Babylonian tablet *Plimpton 322* from Larsa) are **excluded** from the universal screening gate because they encode side ratios rather than degree angles and would inflate false-positive density across unrelated landscapes.

## 3. Curved-Earth 3D Sightlines & Refraction (Stage 5)

- **Mean Earth radius:** `R_E = 6,371,000 m`.
- **Elevation-scaled terrestrial refraction (`k`):**
  - `< 500 m ASL`: `k = 0.13` (lowland Egypt and southern Mesopotamia).
  - `500–3,000 m ASL`: `k = 0.11` (Basin of Mexico / Teotihuacán).
  - `≥ 3,000 m ASL`: `k = 0.10` (Bolivian Altiplano / Tiwanaku).
  - *Caveat:* Fixed elevation bands do not capture diurnal near-ground thermal gradients over heated desert or alluvial surfaces.
- **Equal-height perpendicular bisector limit (`|Δh1 / Δh2 − 1| ≤ 0.02`, `R → ∞`):**
  - Evaluated along `axis_az ± 90°` from the midpoint of the inter-summit baseline (`d_half`).
  - **Near-axis zone:** `0` to `0.25 × d_half` (reported in meters).
  - **Lateral baseline zone:** `0.25 × d_half` to `0.40 × d_half` (reported in meters as a heuristic window calibrated on Saqqara's `3,663.91 m` baseline, without transferring regional units across cultures).
  - Both zones are capped at the distance where apparent summit elevation drops below `0.03°`.
- **Visual acuity reporting (`vernier_dz_m`):**
  - Same-frame exterior viewing: `10"–15"` (midpoint `12.5"`).
  - `180°` turn-around viewing (interior loci and bisectors): `0.03°` (`~1.8'`).
  - Optional `dem_vertical_uncertainty_m` sets `dem_within_visual_threshold` without altering lateral arm reach.

## 4. Cardinal Fallback (Stage 6 — `v1.0.0`)

- Runs **only** when Stage 2 rejects a site on the oblique shared-core gate.
- Flags `CARDINAL_FALLBACK_CANDIDATE` only when all three hold:
  1. Orthogonal pair near `0° / 180° ± 1.0°` and `90° / 270° ± 1.0°`.
  2. Segment length ratio `1:2` (`2.0 ± 5%`).
  3. Positive Stage 5 3D sightline test.

## 5. Planned Specification (`v1.1.0` — Not Executed in `v1.0.0`): Stage 7 Cluster-Reduced 3D Lateral Scan

> **Implementation status:** Specification only. `geodetic_screening_v2.py` (`v1.0.0`) executes Stages 1–6 only; Stage 7 will ship as a separate module/function (`stage7_lateral_3d_candidates`) in `v1.1.0` so that the archived `v1.0.0` release remains reproducible.

When expanding outward from an on-axis equalization station across a DEM raster, raw thresholding (`err = |α1(x, y) − α2(x, y)| ≤ θ_tol`) yields broad pixel bands on flat plains. To reduce pixel bands to at most `top_k` discrete candidate stations (`3–10` points), `v1.1.0` applies three sequential masks:

1. **Local relief mask (`relief >= min_relief_m`):** Compute `relief = dem - gaussian_filter(dem, sigma=sigma_bg_px)` (default `sigma_bg_m = 50.0 m`, `min_relief_m = 0.25 m`) to suppress flat alluvial background while retaining mounds, embankments, and bedrock outcrops.
2. **Stage 1 linear intersection (`line_buffer_mask`):** Rasterize linear segments extracted in `stage1_extract_lines` with a narrow corridor buffer (default `±5.0 m`) and form `cand = (err <= theta_tol) & (relief >= min_relief_m) & line_buffer_mask`.
3. **Connected-component reduction (`scipy.ndimage.label`):** Group touching `True` pixels in `cand` into connected clusters (`labeled, n = label(cand)`), select the single minimum-error pixel (`argmin(err)`) inside each cluster, sort candidates ascending by `err`, and truncate to `top_k` (default `10`).
