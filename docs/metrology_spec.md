# Mathematical Specification of Screening Constants

Recommended path inside the GitHub repository: `docs/metrology\_spec.md`.

## Methodological Scope

The numeric constants in `geodetic\_screening\_v2.py` serve strictly as **heuristic pre-screening filters** to reduce search space on large DEM/LiDAR rasters. Passing an angular filter does **not** constitute archaeological proof on its own; candidate features require independent metrological consistency in local units, physical 3D sightline equalization, and field verification (surface survey, photogrammetry, or GPR).

## 1\. Two Additive Sequences and the 14-Unit Sum Invariant

|Property|Branch A (`33, 44, 77`)|Branch B (`9, 15, 18`)|
|-|-|-|
|Base module|`11` (`3 × 11`, `4 × 11`, `7 × 11`)|`3` (`3 × 3`, `5 × 3`, `6 × 3`)|
|Additive behavior|`33 + 44 = 77`, followed by `121`, `198`|`9 + 15 = 24 != 18`; starting from `(15, 18)` yields `15 + 18 = 33`, then `51`|
|Sum of first three terms|`33 + 44 + 77 = 154 = 14 × 11`|`9 + 15 + 18 = 42 = 14 × 3`|
|Base-60 representation|`33`, `44`, `1,17` (next: `2,01`, `3,18`)|`9`, `15`, `18`|
|Residues mod 60 (`6°` step)|Closed 24-step cycle with `18` unique angles; omits `0°`, `90°`, `180°`, `270°`|`20` multiples of `3 × 6° = 18°`|

## 2\. Shared Core Gate (`LCM(3, 11) = 33`)

Because `LCM(3, 11) = 33`, both sequences intersect at `33` (directly as the opening term of Branch A and as `15 + 18 = 33` from the trailing pair of Branch B). Multiples of `33 × 6° = 198° (mod 360°)` define the primary gate axes used in `stage2\_shared\_core\_gate`:

* `18° / 198°`
* `108° / 288°`

Secondary shared angles appearing later in the 24-step cycle include `24° / 204°`, `66° / 246°`, and `132° / 312°`.

## 3\. Integer Right-Triangle Offset Ratios

In pre-telescopic field surveying, durable angles were laid out using integer horizontal-to-longitudinal cord offsets rather than degree protractors:

* **Branch A ratios:** `33 : 44 = 3 : 4` (`arctan(3/4) = 36.87°`), `44 : 77 = 4 : 7` (`arctan(4/7) = 29.74°`), and `11 : 33 = 1 : 3` (`arctan(1/3) = 18.43°`).
* **Branch B ratios:** `9 : 15 = 3 : 5` (`arctan(3/5) = 30.96°`), `9 : 18 = 1 : 2` (`arctan(1/2) = 26.57°`), and `2 : 3` (`arctan(2/3) = 33.69°`).

## 4\. 3D Apparent Elevation Equation

For observer elevation `h\_0`, target summit elevation `h\_1`, geodesic distance `d`, Earth radius `R\_E = 6,371,000 m`, and atmospheric refraction coefficient `k`:

```text
alpha = arctan( (h\_1 - h\_0 - (1 - k) \* d^2 / (2 \* R\_E)) / d )
```

