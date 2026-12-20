"""ghidecay: stochastic model of solar irradiance (GHI) decay during hurricanes.

Implementation of Ceferino, L., Lin, N., & Xi, D. (2022). Stochastic modeling of
solar irradiance during hurricanes. Stochastic Environmental Research and Risk
Assessment, 36, 2681-2693. https://doi.org/10.1007/s00477-021-02154-2

Quick start
-----------
>>> import ghidecay
>>> f = ghidecay.reduction_factor(R=0.5, category=4)   # f4, R = d / ROCI
>>> round(float(f), 2)
-1.21
>>> ghi = ghidecay.apply_decay(ghi_normal=800.0, distance=250.0, category=4, storm_radius=500.0)
>>> round(float(ghi), 1)   # W/m^2, ~70% below normal
238.0
"""

from .model import apply_decay, decay, decay_extent, reduction_factor
from .parameters import (
    DEFAULT_MODEL,
    DEFAULT_RADIUS,
    MODELS,
    RADII,
    DecayParameters,
    all_parameters,
    get_parameters,
)
from .storm import category_from_wind, haversine_km, roci_from_r0

__version__ = "1.0.0"

__all__ = [
    "reduction_factor",
    "decay",
    "apply_decay",
    "decay_extent",
    "get_parameters",
    "all_parameters",
    "DecayParameters",
    "MODELS",
    "RADII",
    "DEFAULT_MODEL",
    "DEFAULT_RADIUS",
    "category_from_wind",
    "roci_from_r0",
    "haversine_km",
    "__version__",
]
