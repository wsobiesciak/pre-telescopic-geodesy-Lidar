# Development Roadmap — `pre-telescopic-geodesy-lidar`

## `v1.0.0` (December 2026 — Baseline Synthesis Release)
* **Six-stage screening pipeline (`geodetic_screening_v2.py`):** Linear vector/DEM feature extraction, shared oblique axial gate (`18° / 198°` and `108° / 288°` linked to `LCM(3, 11) = 33`), modular family branching (`base-11` and `base-3`), site-altitude atmospheric refraction scaling (`k = 0.13`, `0.11`, `0.10`), 3D sightline equalization loci (finite Circle of Apollonius `R < ∞` and limiting perpendicular bisector `R → ∞`), and cardinal–solstice fallback routing.

---

## `v1.1.0` (Planned Post-Synthesis Extension — Sexagesimal `Base-60` Branch)
* **Sexagesimal (`Base-60`) Metrological & Deflection Module:** Planned extension to evaluate coordinate-free vertex deflection ratios (`b / d`) and historical Sumerian/Old Babylonian surveying units (`nindan`, `UŠ`, and `danna`) across flat alluvial plains, including conditional inner priority corridors for equal-height anchor pairs.
* **Multi-Board DEM/LiDAR Tile Processing:** Batch tiling support for wide alluvial plains and basin-scale elevation models without manual board splitting.
