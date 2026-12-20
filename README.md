# hurricane-ghi-decay

A stochastic model of **solar irradiance (GHI) decay during hurricanes**, implemented from

> Ceferino, L., Lin, N., & Xi, D. (2022). Stochastic modeling of solar irradiance during hurricanes.
> *Stochastic Environmental Research and Risk Assessment*, 36, 2681–2693.
> https://doi.org/10.1007/s00477-021-02154-2

Hurricanes reduce solar generation even when panels survive, because optically thick clouds absorb and reflect light. This package gives the paper's fitted model, which turns GHI under normal conditions into GHI during a hurricane, using only the hurricane category and the site's distance to the storm center normalized by the storm size. You can use it for any real or synthetic storm track, from genesis to dissipation.

<p align="center"><img src="examples/fig5_decay_functions.png" width="680" alt="Fitted f4 decay functions for the four normalizing radii"></p>

## Install

```bash
pip install git+https://github.com/DisasterRiskAnalysisLab-UCBerkeley/ghi-hurricane-decay.git
# for the examples:  pip install "hurricane-ghi-decay[examples] @ git+https://github.com/DisasterRiskAnalysisLab-UCBerkeley/ghi-hurricane-decay.git"
```

The only dependency is NumPy. Python ≥ 3.9.

## Quick start

```python
import ghidecay

# Reduction factor f (log space) for a Cat-4 storm, site at 0.5 ROCI from the center
f = ghidecay.reduction_factor(R=0.5, category=4)        # -1.21  -> median GHI ~70% lower

# From absolute distances (same units for distance and radius, e.g. km)
dist_km = ghidecay.haversine_km(site_lat, site_lon, storm_lat, storm_lon)
cat     = ghidecay.category_from_wind(max_wind_kt)       # -1, 0 (TS), 1..5
ghi_h   = ghidecay.apply_decay(ghi_normal, dist_km, cat, roci_km)
```

`ghi_normal` can be:
* the **median** GHI under normal conditions, which gives the median GHI during the hurricane; or
* a **random draw** of normal-conditions GHI, which gives one stochastic realization during the hurricane (Eq. 11).

All functions broadcast over NumPy arrays, so you can pass whole grids of sites and series of time steps at once.

If a storm set has no ROCI, as with many synthetic catalogs, estimate it from R0:

```python
roci_km = ghidecay.roci_from_r0(r0_km)   # ROCI = 0.18·R0 + 226 km (fitted on the 22 storms), capped at R0
```

## The model

In log space, a hurricane shifts the median of GHI under normal conditions (Eqs. 3 and 10):

$$\ln I^h = \ln I + f(R, C), \qquad I^h = I\,e^{f(R,C)}$$

Here $R = d/\text{radius}$ is the site's distance to the storm center normalized by a storm radius, and $C$ is the category (0 = tropical storm, 1–5 = Saffir–Simpson). The recommended form, **f4 with R = d/ROCI**, has the lowest AIC (Eq. 5d):

$$
f_4(R,C)=\begin{cases}
(a_2C+a_1)\,\ln\!\dfrac{R+b_2C+b_1}{c_2C+c_1} & R+b_2C+b_1<c_2C+c_1\\[4pt]
0 & \text{otherwise}
\end{cases}
$$

| f4 / ROCI | a1 | a2 | b1 | b2 | c1 | c2 |
|---|---|---|---|---|---|---|
| value | 1.9657 | 0.0965 | 1.1494 | −0.1256 | 2.4773 | −0.1392 |

* **a** sets how strong the decay is, **b** corrects it at short distances, and **c** sets where it ends.
* The decay ends at R = c − b ≈ 1.3 ROCI for every category.

All 16 fits from Table 1 are available, covering forms f1–f4 and normalizing radii ROCI, RMW, R0 and R34. Each comes with its fit statistics (log-likelihood, AIC from Table S2, BIC, residual σ) and the standard errors of its coefficients:

```python
p = ghidecay.get_parameters("f3", "R34")
ghidecay.reduction_factor(R, C, model="f3", radius="R34")
```

The parameters are stored at full precision in [`src/ghidecay/data/parameters.csv`](src/ghidecay/data/parameters.csv). This one file is used by both the Python package and the MATLAB function in [`matlab/ghidecay_f.m`](matlab/ghidecay_f.m).

## Scope and assumptions

* **Fitting data.** The model was fitted on 22 Atlantic-basin storms (1998–2017) that made landfall and reached at least Category 3 during their lifetime. GHI came from NREL NSRDB PSM v3, at 4 km resolution, matched to HURDAT2 at 3-hour steps. Only daytime records with median normal-conditions GHI above 10 Wh/m² were used. The fit used about 0.75 million samples, balanced across categories and distance bins.
* **Valid range.** The model covers categories 0–5. For weaker systems (category −1), `reduction_factor` returns f = 0 by default; pass `below_tropical_storm="error"` to raise an error instead. Beyond the plateau distance, f = 0.
* **Normal-conditions GHI is your input.** The paper estimates it from 20 years of NSRDB data for the same site, month and time of day, assuming GHI is lognormal. This package does not download NSRDB data.
* **Intercept.** The fitted mixed-effects model also has a fixed intercept, about −0.12 for f4/ROCI, which is the mean of the between-time random effect. Following the paper, f excludes it. It is kept in `DecayParameters.intercept` for transparency.

## Examples

| Script | What it does |
|---|---|
| [`examples/reproduce_fig5.py`](examples/reproduce_fig5.py) | Redraws Fig. 5 (f4 for the four normalizing radii) from the stored parameters. |
| [`examples/storm_snapshot.py`](examples/storm_snapshot.py) | Applies the model to one storm snapshot on a lat/lon grid. The storm and the normal-conditions GHI field are placeholders. |

## Errata and notes on the original code

1. **Table 1 typos in the published article.** Two values were typeset wrongly; the package uses the values from the fitting record.
   * f4 / RMW, a1: printed 0.774, fitted **0.747**.
   * f2 / R0, b2: printed 4.62×10⁻¹, fitted **4.62×10⁻²**. With the printed value, the decay region would vanish for Category ≥ 2.
2. **Application code behind Fig. 6.** The authors' original helper used for the synthetic-storm application (Section 4.2, Fig. 6) assigned the f4/ROCI slope coefficients (a) to the scale (c) and the scale coefficients to the slope.
   * The fit itself, Table 1, Fig. 5 and the numbers in the text (for example, f4 = −1.21 at 0.5 ROCI for Category 4) all use the correct values.
   * Fig. 6 was produced with the exchanged values. For Category 4 at 0.5 ROCI those give f = −1.38 instead of −1.21, and the decay ends at 0.8–1.9 ROCI depending on category, instead of about 1.3.
   * This package uses the correct values, and the test suite checks them.

## Tests

```bash
pip install -e ".[test]"
pytest
```

The tests check every coefficient against Table 1 and every AIC against Table S2. They also check the paper's headline numbers, and the shape of each fitted curve: it never rises above zero, never decreases with distance, and joins the plateau continuously.

## Citation

If you use this package, please cite the paper (see [`CITATION.cff`](CITATION.cff)):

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

## License

Code: MIT (see [`LICENSE`](LICENSE)).
