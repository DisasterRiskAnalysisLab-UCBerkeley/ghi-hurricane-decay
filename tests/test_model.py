import numpy as np
import pytest

import ghidecay
from ghidecay import (
    all_parameters,
    apply_decay,
    category_from_wind,
    decay,
    decay_extent,
    get_parameters,
    haversine_km,
    reduction_factor,
    roci_from_r0,
)

# f4 / ROCI at R = 0.5 for C = 0..5, as computed in the authors' fitting record
# ("Statistical Comparison Mixed Effects v5.xlsx", cells F31:F36).
F4_ROCI_AT_HALF = [
    -0.7995635558650955,
    -0.8828926115979435,
    -0.9773979238876797,
    -1.085874942055837,
    -1.2121502077851,
    -1.3616134344237418,
]

# Table 1 as published (a1, a2, b1, b2, c1, c2); None = coefficient not in that form.
TABLE_1 = {
    ("f1", "ROCI"): (1.38, 2.37e-1, 6.43e-1, None, 1.95, None),
    ("f1", "RMW"): (7.78e-1, 8.85e-2, 1.27, None, 1.34e2, None),
    ("f1", "R0"): (6.42e-1, 1.47e-1, 5.45e-2, None, 1.04, None),
    ("f1", "R34"): (1.55, 2.45e-1, 1.30, None, 3.43, None),
    ("f2", "ROCI"): (1.37, 2.46e-1, 6.43e-1, 3.01e-3, 1.95, None),
    ("f2", "RMW"): (7.27e-1, 1.08e-1, 9.43e-1, 1.29e-1, 9.74e1, None),
    ("f2", "R0"): (1.63, 7.50e-1, 4.66e-1, 4.62e-2, 1.05, None),  # erratum: printed 4.62e-1
    ("f2", "R34"): (1.47, 3.47e-1, 1.33, 5.28e-2, 3.60, None),
    ("f3", "ROCI"): (1.34, 2.53e-1, 6.47e-1, None, 2.01, -1.90e-2),
    ("f3", "RMW"): (8.52e-1, 9.73e-2, 1.69, None, 1.62e1, 5.89e-1),
    ("f3", "R0"): (7.61e-1, 2.11e-1, 1.06e-1, None, 9.01e-1, -8.59e-2),
    ("f3", "R34"): (1.40, 2.90e-1, 1.27, None, 3.64, -7.70e-2),
    ("f4", "ROCI"): (1.97, 9.65e-2, 1.15, -1.26e-1, 2.48, -1.39e-1),
    ("f4", "RMW"): (7.47e-1, 1.41e-1, 1.02, 2.77e-1, 1.57e1, 7.98e-1),  # erratum: printed 7.74e-1
    ("f4", "R0"): (1.43, 8.66e-2, 3.99e-1, -6.36e-2, 1.16, -1.44e-1),
    ("f4", "R34"): (2.57, 4.96e-2, 2.99, -3.84e-1, 5.31, -4.59e-1),
}

# AIC, Table S2
TABLE_S2 = {
    "ROCI": (1410509, 1410509, 1410413, 1409974),
    "RMW": (1426868, 1426803, 1426309, 1426099),
    "R0": (1425834, 1426288, 1421222, 1418357),
    "R34": (1414603, 1414098, 1413676, 1412735),
}


def test_sixteen_parameter_sets():
    assert len(all_parameters()) == 16


@pytest.mark.parametrize("key", sorted(TABLE_1))
def test_parameters_match_table_1(key):
    p = get_parameters(*key)
    for name, published in zip(("a1", "a2", "b1", "b2", "c1", "c2"), TABLE_1[key]):
        value = getattr(p, name)
        if published is None:
            assert value == 0.0
        else:
            assert value == pytest.approx(published, rel=6e-3), name


@pytest.mark.parametrize("radius", sorted(TABLE_S2))
def test_aic_matches_table_s2(radius):
    for model, published in zip(ghidecay.MODELS, TABLE_S2[radius]):
        assert get_parameters(model, radius).aic == pytest.approx(published, abs=1)


def test_f4_roci_has_lowest_aic():
    best = min(all_parameters(), key=lambda p: p.aic)
    assert (best.model, best.radius) == ("f4", "ROCI")


def test_f4_roci_values_at_half_roci():
    f = reduction_factor(0.5, np.arange(6))
    np.testing.assert_allclose(f, F4_ROCI_AT_HALF, rtol=1e-12)


def test_paper_headline_cat4():
    # Section 4.2: a category-4 storm reduces median GHI by ~70% (f4 = -1.21)
    # at 0.5 ROCI from the center.
    f = float(reduction_factor(0.5, 4))
    assert f == pytest.approx(-1.21, abs=0.005)
    assert 1 - np.exp(f) == pytest.approx(0.70, abs=0.005)


def test_decay_extent_about_1p3_roci_for_all_categories():
    # Section 3.3: decay bounded by ~1.3 ROCI, nearly independent of category.
    ext = decay_extent(np.arange(6))
    assert np.all((ext > 1.25) & (ext < 1.35))


def test_legacy_swapped_parameters_are_not_used():
    # Earlier application code exchanged slope (a) and scale (c); that version
    # gives -1.38 for this case instead of -1.21.
    assert float(reduction_factor(0.5, 4)) != pytest.approx(-1.379, abs=0.01)


@pytest.mark.parametrize("p", all_parameters(), ids=lambda p: f"{p.model}-{p.radius}")
def test_shape_properties(p):
    cats = np.arange(6)
    R = np.linspace(0, 25, 2001)
    for c in cats:
        f = reduction_factor(R, c, model=p)
        assert np.all(np.isfinite(f))
        assert np.all(f <= 1e-12)
        assert np.all(np.diff(f) >= -1e-12)  # non-decreasing in distance
        # zero beyond the plateau, continuous at it
        ext = float(decay_extent(c, model=p))
        if 0 < ext < R[-1]:
            assert np.all(f[R >= ext] == 0)
            assert float(reduction_factor(max(ext - 1e-9, 0), c, model=p)) == pytest.approx(0, abs=1e-6)


def test_below_tropical_storm():
    assert float(reduction_factor(0.2, -1)) == 0.0
    with pytest.raises(ValueError):
        reduction_factor(0.2, -1, below_tropical_storm="error")
    with pytest.raises(ValueError):
        reduction_factor(0.2, 6)
    with pytest.raises(ValueError):
        reduction_factor(-0.1, 3)


def test_decay_uses_normalized_distance():
    np.testing.assert_allclose(decay(250.0, 4, 500.0), reduction_factor(0.5, 4))
    assert float(decay(100.0, 3, 0.0)) == 0.0  # no storm


def test_apply_decay_broadcasts():
    ghi = np.full((3, 4), 800.0)
    d = np.array([0.0, 200.0, 500.0, 900.0])
    out = apply_decay(ghi, d, 4, 500.0)
    assert out.shape == (3, 4)
    np.testing.assert_allclose(out[0], 800.0 * np.exp(decay(d, 4, 500.0)))
    assert out[0, -1] == 800.0  # 1.8 ROCI is past the plateau


def test_other_radii_selectable():
    a = reduction_factor(2.0, 3, model="f4", radius="RMW")
    b = reduction_factor(2.0, 3, model="f1", radius="R34")
    assert a < 0 and b < 0 and a != b
    with pytest.raises(ValueError):
        get_parameters("f5", "ROCI")
    with pytest.raises(ValueError):
        get_parameters("f4", "R50")


def test_category_from_wind():
    kt = [20, 34, 63.9, 64, 83, 96, 113, 136.9, 137, 160]
    np.testing.assert_array_equal(category_from_wind(kt), [-1, 0, 0, 1, 2, 3, 4, 4, 5, 5])
    assert int(category_from_wind(70.0, units="m/s")) == 4  # 136.1 kt
    assert int(category_from_wind(71.0, units="m/s")) == 5  # 138.0 kt
    assert int(category_from_wind(17.5, units="m/s")) == 0


def test_roci_from_r0():
    assert float(roci_from_r0(1000.0)) == pytest.approx(0.1799 * 1000 + 226.1, abs=0.1)
    assert float(roci_from_r0(200.0)) == 200.0  # capped at R0
    assert float(roci_from_r0(200.0, cap_at_r0=False)) > 200.0


def test_haversine():
    # one degree of latitude ~ 111.2 km
    assert float(haversine_km(25.0, -80.0, 26.0, -80.0)) == pytest.approx(111.19, abs=0.05)
    assert float(haversine_km(25.0, -80.0, 25.0, -80.0)) == 0.0
