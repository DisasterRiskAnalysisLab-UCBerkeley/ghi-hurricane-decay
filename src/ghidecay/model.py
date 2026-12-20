"""GHI decay model during hurricanes (Ceferino, Lin & Xi, 2022, Eqs. 5 and 10-11)."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

from .parameters import DEFAULT_MODEL, DEFAULT_RADIUS, DecayParameters, get_parameters


def _params(model, radius) -> DecayParameters:
    if isinstance(model, DecayParameters):
        return model
    return get_parameters(model, radius)


def reduction_factor(
    R: ArrayLike,
    category: ArrayLike,
    model: str | DecayParameters = DEFAULT_MODEL,
    radius: str = DEFAULT_RADIUS,
    below_tropical_storm: str = "zero",
) -> np.ndarray:
    """Median log-reduction of GHI, f(R, C) (Eq. 5).

    ``ln(I_h) = ln(I) + f(R, C)``, so the median GHI during the hurricane is
    ``exp(f)`` times the median GHI under normal conditions. f <= 0.

    Parameters
    ----------
    R : array_like
        Normalized distance d / radius (dimensionless, >= 0), where d is the
        distance from the site to the hurricane center and ``radius`` is the
        storm's ROCI, RMW, R0 or R34 at that time, in the same units as d.
    category : array_like
        Hurricane category: 0 = tropical storm, 1-5 = Saffir-Simpson. Broadcast
        against ``R``. Use :func:`ghidecay.category_from_wind` to convert winds.
    model : {"f1", "f2", "f3", "f4"} or DecayParameters
        Functional form (default f4, the best-performing model).
    radius : {"ROCI", "RMW", "R0", "R34"}
        Normalizing radius the parameters were fitted with (default ROCI).
        Ignored if ``model`` is a :class:`DecayParameters`.
    below_tropical_storm : {"zero", "error"}
        Handling of category < 0 (tropical depressions and weaker). The model
        was fitted for categories 0-5. "zero" returns f = 0 (no decay), as in
        the paper's application; "error" raises.

    Returns
    -------
    numpy.ndarray
        f(R, C), same broadcast shape as ``R`` and ``category``.
    """
    p = _params(model, radius)
    R, C = np.broadcast_arrays(np.asarray(R, dtype=float), np.asarray(category, dtype=float))

    if np.any(R < 0):
        raise ValueError("normalized distance R must be non-negative")
    if np.any(C > 5):
        raise ValueError("category must be <= 5")
    below = C < 0
    if np.any(below) and below_tropical_storm == "error":
        raise ValueError("category < 0 is outside the fitted range (0-5)")
    if below_tropical_storm not in ("zero", "error"):
        raise ValueError("below_tropical_storm must be 'zero' or 'error'")

    slope = p.a1 + p.a2 * C
    shifted = R + p.b1 + p.b2 * C
    scale = p.c1 + p.c2 * C

    active = (shifted < scale) & ~below
    f = np.zeros(R.shape, dtype=float)
    # Inside the decay region shifted > 0 for every fitted parameter set with
    # R >= 0 and C in [0, 5]; guard anyway so the log is always defined.
    ok = active & (shifted > 0)
    f[ok] = slope[ok] * np.log(shifted[ok] / scale[ok])
    return f


def decay_extent(
    category: ArrayLike,
    model: str | DecayParameters = DEFAULT_MODEL,
    radius: str = DEFAULT_RADIUS,
) -> np.ndarray:
    """Normalized distance at which the decay ends (f reaches 0): R = c - b.

    For f4/ROCI this is about 1.3 for every category.
    """
    p = _params(model, radius)
    C = np.asarray(category, dtype=float)
    return (p.c1 + p.c2 * C) - (p.b1 + p.b2 * C)


def decay(
    distance: ArrayLike,
    category: ArrayLike,
    storm_radius: ArrayLike,
    model: str | DecayParameters = DEFAULT_MODEL,
    radius: str = DEFAULT_RADIUS,
    below_tropical_storm: str = "zero",
) -> np.ndarray:
    """Reduction factor f from absolute distances.

    Convenience wrapper: computes R = distance / storm_radius and calls
    :func:`reduction_factor`. ``distance`` and ``storm_radius`` must share
    units (e.g. km), and ``storm_radius`` must be the radius named by
    ``radius`` (ROCI by default). A storm_radius of 0 (no storm) gives f = 0.
    """
    d, rad, C = np.broadcast_arrays(
        np.asarray(distance, dtype=float),
        np.asarray(storm_radius, dtype=float),
        np.asarray(category, dtype=float),
    )
    no_storm = rad <= 0
    R = np.divide(d, rad, out=np.zeros(d.shape), where=~no_storm)
    C = np.where(no_storm, -1.0, C)
    return reduction_factor(R, C, model=model, radius=radius,
                            below_tropical_storm=below_tropical_storm)


def apply_decay(
    ghi_normal: ArrayLike,
    distance: ArrayLike,
    category: ArrayLike,
    storm_radius: ArrayLike,
    model: str | DecayParameters = DEFAULT_MODEL,
    radius: str = DEFAULT_RADIUS,
    below_tropical_storm: str = "zero",
) -> np.ndarray:
    """GHI during a hurricane from GHI under normal conditions (Eqs. 10-11).

    ``I_h = I * exp(f(R, C))``

    ``ghi_normal`` can be the median normal-conditions GHI (giving the median
    GHI during the hurricane, Eq. 3) or a random realization of normal-
    conditions GHI (giving a stochastic realization during the hurricane,
    Eq. 11). The paper estimates normal-conditions GHI from 20 years of NREL
    NSRDB PSM v3 data at the same site, month and time of day.
    """
    f = decay(distance, category, storm_radius, model=model, radius=radius,
              below_tropical_storm=below_tropical_storm)
    return np.asarray(ghi_normal, dtype=float) * np.exp(f)
