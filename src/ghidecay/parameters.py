"""Fitted parameters of the GHI decay model (Ceferino, Lin & Xi, 2022, Table 1).

All 16 fits (four functional forms f1-f4 x four normalizing radii) are stored in
``data/parameters.csv``. That file is the single source of truth; it was
exported at full precision from the authors' fitting record and matches the
published Table 1 to three significant figures, except for two typesetting
errors in the published table (see README, "Errata").
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, fields
from functools import lru_cache
from importlib import resources

MODELS = ("f1", "f2", "f3", "f4")
RADII = ("ROCI", "RMW", "R0", "R34")

DEFAULT_MODEL = "f4"
DEFAULT_RADIUS = "ROCI"


@dataclass(frozen=True)
class DecayParameters:
    """Parameters of one fitted decay function.

    The reduction factor is

        f(R, C) = (a1 + a2*C) * ln[(R + b1 + b2*C) / (c1 + c2*C)]   if R + b < c
                = 0                                                  otherwise

    where R = d / radius is the normalized distance and C the hurricane category
    (0 = tropical storm, 1-5 = Saffir-Simpson). Coefficients that a given form
    holds constant across categories (b2 in f1 and f3, c2 in f1 and f2) are 0.

    Attributes
    ----------
    a1, a2 : slope (intensity of decay)
    b1, b2 : short-distance correction
    c1, c2 : scale (sets where the decay reaches the plateau f = 0)
    intercept : fixed intercept of the fitted mixed-effects model (the mean of
        the between-time random effect). Not part of f in the paper and not
        used by :func:`ghidecay.decay`; kept for transparency.
    sigma : standard deviation of the within-time residual (log space).
    loglik, aic, bic : fit statistics (AIC reported in Table S2).
    se_* : standard errors of the coefficients (0 where not estimated).
    """

    model: str
    radius: str
    a1: float
    a2: float
    b1: float
    b2: float
    c1: float
    c2: float
    intercept: float
    sigma: float
    loglik: float
    aic: float
    bic: float
    se_a1: float
    se_a2: float
    se_b1: float
    se_b2: float
    se_c1: float
    se_c2: float
    se_intercept: float


@lru_cache(maxsize=None)
def _load() -> dict[tuple[str, str], DecayParameters]:
    names = [f.name for f in fields(DecayParameters)]
    table: dict[tuple[str, str], DecayParameters] = {}
    path = resources.files("ghidecay").joinpath("data/parameters.csv")
    with path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            values = {
                k: (row[k] if k in ("model", "radius") else float(row[k]))
                for k in names
            }
            table[(row["model"], row["radius"])] = DecayParameters(**values)
    return table


def get_parameters(model: str = DEFAULT_MODEL, radius: str = DEFAULT_RADIUS) -> DecayParameters:
    """Return the fitted parameters for a functional form and normalizing radius.

    Parameters
    ----------
    model : {"f1", "f2", "f3", "f4"}
    radius : {"ROCI", "RMW", "R0", "R34"}
        Radius used to normalize distance. The paper recommends f4 with ROCI
        (lowest AIC).
    """
    model = model.lower()
    radius = radius.upper()
    if model not in MODELS:
        raise ValueError(f"model must be one of {MODELS}, got {model!r}")
    if radius not in RADII:
        raise ValueError(f"radius must be one of {RADII}, got {radius!r}")
    return _load()[(model, radius)]


def all_parameters() -> list[DecayParameters]:
    """All 16 fitted parameter sets, ordered as in Table 1."""
    return [get_parameters(m, r) for m in MODELS for r in RADII]
