# Stochastic Modeling of Solar Irradiance During Hurricanes

## Overview

This repository accompanies our 2022 Stochastic Environmental Research and Risk Assessment paper introducing a stochastic model of solar irradiance decay during hurricanes. Hurricanes bring optically thick clouds that absorb and reflect light, so they can sharply reduce solar generation even when solar panels are undamaged.

The model converts Global Horizontal Irradiance (GHI) under normal conditions into GHI during a hurricane. It uses two hurricane features:

- Hurricane category
- Distance from the site to the hurricane center, normalized by the hurricane size (the radius of outermost closed isobar, ROCI, performs best)

The model was developed through mixed-effects regression on a dataset that merges historical GHI with Atlantic hurricane activity. The methodology is demonstrated with stochastic simulations of irradiance in the Southern United States during a synthetic storm, from its genesis to its dissipation.

<p align="center"><img src="examples/fig5_decay_functions.png" width="680" alt="Fitted f4 decay functions for the four normalizing radii"></p>

## Publication

Ceferino, L., Lin, N., & Xi, D. (2022). Stochastic modeling of solar irradiance during hurricanes. Stochastic Environmental Research and Risk Assessment, 36, 2681–2693.

[Read the paper](https://doi.org/10.1007/s00477-021-02154-2)

## Code and Data

The model is implemented in this repository as a lightweight Python package, `ghidecay`, with a companion MATLAB function. The only dependency is NumPy.

The repository includes:

- The GHI decay model for all four functional forms (f1–f4) and four normalizing radii (ROCI, RMW, R0, R34)
- Fitted parameters for all 16 models at full precision, with fit statistics and standard errors ([`src/ghidecay/data/parameters.csv`](src/ghidecay/data/parameters.csv))
- Functions to apply the decay to normal-conditions GHI, and helpers for storm category, ROCI and site-to-storm distance
- A MATLAB function that reads the same parameter file ([`matlab/ghidecay_f.m`](matlab/ghidecay_f.m))
- Example scripts, including one that reproduces Fig. 5 of the paper
- Tests that check the parameters against Tables 1 and S2 of the paper

The GHI data come from the NREL National Solar Radiation Database (NSRDB, Physical Solar Model v3), and the historical hurricane data from the National Hurricane Center's HURDAT2 database. Both are publicly available.

The code is released under the MIT License.

### Installation

```bash
pip install git+https://github.com/DisasterRiskAnalysisLab-UCBerkeley/ghi-hurricane-decay.git
```

To run the examples, install the optional plotting dependency:

```bash
pip install "hurricane-ghi-decay[examples] @ git+https://github.com/DisasterRiskAnalysisLab-UCBerkeley/ghi-hurricane-decay.git"
```

Python 3.10 or later is required.

### Quick Start

```python
import ghidecay

# Reduction factor f (log space) for a Category 4 storm, site at 0.5 ROCI from the center
f = ghidecay.reduction_factor(R=0.5, category=4)        # -1.21: median GHI ~70% lower

# From absolute distances (distance and radius in the same units, e.g. km)
dist_km = ghidecay.haversine_km(site_lat, site_lon, storm_lat, storm_lon)
cat     = ghidecay.category_from_wind(max_wind_kt)       # -1, 0 (tropical storm), 1-5
ghi_h   = ghidecay.apply_decay(ghi_normal, dist_km, cat, roci_km)
```

`ghi_normal` can be the median GHI under normal conditions, which gives the median GHI during the hurricane, or a random draw of normal-conditions GHI, which gives one stochastic realization (Eq. 11). All functions accept NumPy arrays, so whole grids of sites and series of time steps can be passed at once.

If a storm dataset has no ROCI, as with many synthetic catalogs, it can be estimated from R0:

```python
roci_km = ghidecay.roci_from_r0(r0_km)   # ROCI = 0.18·R0 + 226 km, capped at R0
```

### Model

A hurricane shifts the median of GHI under normal conditions in log space (Eqs. 3 and 10):

$$\ln I^h = \ln I + f(R, C), \qquad I^h = I\,e^{f(R,C)}$$

Here $R = d/\text{radius}$ is the distance from the site to the hurricane center normalized by a storm radius, and $C$ is the category (0 = tropical storm, 1–5 = Saffir–Simpson). The recommended form, f4 with R = d/ROCI, has the lowest AIC (Eq. 5d):

$$
f_4(R,C)=\begin{cases}
(a_2C+a_1)\,\ln\!\dfrac{R+b_2C+b_1}{c_2C+c_1} & R+b_2C+b_1<c_2C+c_1\\[4pt]
0 & \text{otherwise}
\end{cases}
$$

| f4 / ROCI | a1 | a2 | b1 | b2 | c1 | c2 |
|---|---|---|---|---|---|---|
| Value | 1.9657 | 0.0965 | 1.1494 | −0.1256 | 2.4773 | −0.1392 |

The coefficients a set the intensity of the decay, b corrects it at short distances, and c sets where it ends. The decay ends at R = c − b ≈ 1.3 ROCI for every category. The other 15 models are available through `ghidecay.get_parameters(model, radius)`.

### Scope and Assumptions

- The model was fitted on 22 Atlantic-basin hurricanes (1998–2017) that made landfall and reached at least Category 3 during their lifetime. GHI was matched to HURDAT2 at 3-hour steps, using daytime records with median normal-conditions GHI above 10 Wh/m², for about 0.75 million balanced samples.
- The model covers categories 0–5. For weaker systems (category −1), `reduction_factor` returns f = 0 by default; pass `below_tropical_storm="error"` to raise an error instead.
- Normal-conditions GHI is an input. The paper estimates it from 20 years of NSRDB data for the same site, month and time of day, assuming GHI is lognormal.
- The fitted mixed-effects model also includes a fixed intercept, about −0.12 for f4/ROCI. Following the paper, f excludes it; it is stored in `DecayParameters.intercept` for transparency.

### Examples

- [`examples/reproduce_fig5.py`](examples/reproduce_fig5.py): redraws Fig. 5 of the paper from the stored parameters.
- [`examples/storm_snapshot.py`](examples/storm_snapshot.py): applies the model to one storm snapshot on a latitude–longitude grid. The storm and the normal-conditions GHI field are illustrative placeholders.

### Tests

```bash
pip install -e ".[test]"
pytest
```

The tests check every coefficient against Table 1 and every AIC against Table S2, as well as the paper's headline numbers and the shape of each fitted curve.

### Errata and Notes

- Two values in the published Table 1 were typeset incorrectly; this repository uses the values from the fitting record. For f4 / RMW, a1 is printed as 0.774 but the fitted value is 0.747. For f2 / R0, b2 is printed as 4.62×10⁻¹ but the fitted value is 4.62×10⁻²; with the printed value, the decay region would vanish for Category 2 and above.
- The original helper code used for the synthetic-storm application (Section 4.2, Fig. 6) exchanged the f4/ROCI slope coefficients (a) with the scale coefficients (c). The fit, Table 1, Fig. 5 and the values reported in the text (for example, f4 = −1.21 at 0.5 ROCI for Category 4) use the correct values. With the exchanged values, the same case gives f4 = −1.38, and the decay ends between 0.8 and 1.9 ROCI depending on category instead of at about 1.3 ROCI. This repository uses the correct values.

## Funding

This research was supported by the Andlinger Center for Energy and the Environment at Princeton University through the Distinguished Postdoctoral Fellowship, and by the National Science Foundation under grants 1520683 and 1652448.

## Citation

If you use these research resources, please cite the associated publication.

```bibtex
@article{ceferino2022stochastic,
  title   = {Stochastic modeling of solar irradiance during hurricanes},
  author  = {Ceferino, Luis and Lin, Ning and Xi, Dazhi},
  journal = {Stochastic Environmental Research and Risk Assessment},
  volume  = {36},
  pages   = {2681--2693},
  year    = {2022},
  doi     = {10.1007/s00477-021-02154-2}
}
```

## Research Group

[Disaster Risk Analysis Lab | UC Berkeley](https://disasterrisklab.berkeley.edu/)
