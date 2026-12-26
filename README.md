# Pre-Telescopic Geodesy & LiDAR Screening Pipeline

Hierarchical six-stage GIS/LiDAR screening script (`geodetic_screening_v2.py`) for detecting long linear terrain features, filtering candidate survey axes through a shared modular core, classifying base-11 and base-3 families, checking modular length multiples, evaluating 3D Circle of Apollonius sightline equalization with Earth curvature and atmospheric refraction, and routing cardinal fallback frames.

## Pipeline Overview

1. **Stage 1 (`stage1_extract_lines`)** — Extracts long linear features from binary DEM/LiDAR micro-relief masks using the Hough transform.
2. **Stage 2 (`stage2_shared_core_gate`)** — Screens extracted lines against the narrow shared core (`18° / 198°` and `108° / 288°`) linked to `lcm(3, 11) = 33`.
3. **Stage 3 (`stage3_branch_classification`)** — Classifies neighboring lines into Branch A (base-11 sequence `33, 44, 77` and integer offset ratios `3:4`, `4:7`, `1:3`) or Branch B (base-3 sequence `9, 15, 18` and ratios `1:2`, `2:3`, `3:5`).
4. **Stage 4 (`stage4_targeted_metrology`)** — Tests segment lengths against expected multiples of the matched branch.
5. **Stage 5 (`stage5_apollonius_sightline_test`)** — Checks 3D apparent vertical elevation equalization across Earth curvature and refraction.
6. **Stage 6 (`stage6_cardinal_fallback`)** — Evaluates orthogonal cardinal frames (e.g., 1:2 frames) when a site bypasses the oblique Stage 2 gate.

Mathematical parameter definitions and heuristic thresholds are documented in [`docs/metrology_spec.md`](docs/metrology_spec.md).

## Installation

```bash
pip install -r requirements.txt
```

## Usage

```bash
python geodetic_screening_v2.py
```
## Comparative Geodetic Scope

This `v1.0.0` release serves strictly as a reproducible first-pass noise filter and target-prioritization tool (`geodetic_screening_v2.py`) across paired monumental anchors. Comparative synthesis across Egypt, southern Mesopotamia, the Bolivian Altiplano, and central Mexico demonstrates that while ancient builders used distinct horizontal arithmetic systems (`base-11`, `base-3`, and `base-60`), every region obeyed identical curved-Earth visibility physics and solved vertical elevation equalization through Circle of Apollonius geometry—either as a finite locus (`R < ∞`) for unequal summit heights or as the limiting perpendicular bisector (`R → ∞`) for equal heights.

## Author & Related Preprints

- **Author:** Wojciech Sobieściak (Independent Researcher, Poland)
- **ORCID:** [0009-0004-7752-3595](https://orcid.org/0009-0004-7752-3595)
- **Contact:** `w.sobiesciak.research@gmail.com`
- **Memphite Necropolis (Egypt, v2.0):** https://doi.org/10.5281/zenodo.25022733
- **Tiwanaku (Bolivia):** https://doi.org/10.5281/zenodo.25255698
- **Teotihuacán (Mexico):** https://doi.org/10.5281/zenodo.25361958
- **Southern Mesopotamia (Uruk–Larsa & Ur–Eridu):** https://doi.org/10.5281/zenodo.25584687

## License & Commercial Licensing

This repository is released under the **GNU General Public License v3.0 (`GPL-3.0`)**; see [`LICENSE`](LICENSE) for full terms. Academic researchers and open-source users may run, study, and modify the code under `GPL-3.0`.

Organizations seeking proprietary integration, closed-source deployment, or commercial licensing outside the terms of `GPL-3.0` may contact the copyright holder at `w.sobiesciak.research@gmail.com`.
