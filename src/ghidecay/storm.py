"""Storm-geometry helpers used with the GHI decay model."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

EARTH_RADIUS_KM = 6371.0
KNOTS_PER_MS = 1.0 / 0.514444

# ROCI-R0 regression over the 22 historical storms (Section 4.2 of the paper,
# reported there rounded as ROCI = 0.18 * R0 + 226 km).
ROCI_R0_SLOPE = 0.1798650839883241
ROCI_R0_INTERCEPT_KM = 226.144834

# Saffir-Simpson lower bounds, 1-minute sustained wind, knots.
_CATEGORY_BOUNDS_KT = (34.0, 64.0, 83.0, 96.0, 113.0, 137.0)


def category_from_wind(max_wind: ArrayLike, units: str = "kt") -> np.ndarray:
    """Hurricane category from 1-minute maximum sustained wind.

    Returns -1 below tropical-storm strength (< 34 kt), 0 for tropical storms
    and 1-5 for Saffir-Simpson categories.

    Parameters
    ----------
    max_wind : array_like
    units : {"kt", "m/s"}
    """
    v = np.asarray(max_wind, dtype=float)
    if units == "m/s":
        v = v * KNOTS_PER_MS
    elif units != "kt":
        raise ValueError("units must be 'kt' or 'm/s'")
    return np.searchsorted(_CATEGORY_BOUNDS_KT, v, side="right").astype(int) - 1


def roci_from_r0(r0_km: ArrayLike, cap_at_r0: bool = True) -> np.ndarray:
    """Estimate ROCI (km) from R0 (km), e.g. for synthetic storms without ROCI.

    ``ROCI = 0.1799 * R0 + 226.1`` km, the regression fitted on the 22 historical
    storms. With ``cap_at_r0`` (default, as in the paper's application code)
    ROCI is not allowed to exceed R0, which matters only for small storms
    (R0 < ~276 km).
    """
    r0 = np.asarray(r0_km, dtype=float)
    roci = ROCI_R0_SLOPE * r0 + ROCI_R0_INTERCEPT_KM
    return np.minimum(r0, roci) if cap_at_r0 else roci


def haversine_km(lat1: ArrayLike, lon1: ArrayLike, lat2: ArrayLike, lon2: ArrayLike) -> np.ndarray:
    """Great-circle distance in km between points given in decimal degrees."""
    lat1, lon1, lat2, lon2 = map(np.radians, map(np.asarray, (lat1, lon1, lat2, lon2)))
    a = (np.sin((lat2 - lat1) / 2) ** 2
         + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2)
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
