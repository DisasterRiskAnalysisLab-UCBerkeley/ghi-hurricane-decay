# Changelog

## 1.0.0 (2026-12-20)

First public release.

- Decay model f1–f4 for the four normalizing radii (ROCI, RMW, R0, R34), with all 16 parameter sets from Table 1 at full precision, plus fit statistics and standard errors.
- `apply_decay`: turns normal-conditions GHI into GHI during a hurricane (Eqs. 10–11).
- Helpers: `category_from_wind`, `roci_from_r0`, `haversine_km`.
- MATLAB function `ghidecay_f.m`, which reads the same parameter file.
- Example scripts that reproduce Fig. 5 and apply the model to one storm snapshot.
- Corrections relative to the original research code and article:
  - The f4/ROCI slope (a) and scale (c) coefficients were exchanged in the original helper used for Fig. 6; the correct order is used here.
  - Two typesetting errors in the published Table 1 are documented in the README.
