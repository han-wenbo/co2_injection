"""
Tests for the Monte Carlo tools (co2sim/uncertainty.py).

Run from the project folder:   python -m pytest
"""

import numpy as np
import pytest

from co2sim.injectivity import max_safe_rate
from co2sim.model_2d import Aquifer2D
from co2sim.parameters import AquiferParameters
from co2sim.uncertainty import (
    fit_well_test_model,
    percentile_with_confidence,
    predict_safe_rate,
    run_monte_carlo,
    safe_rate_in_random_field,
)
from co2sim.wells import Well

PARAMS = AquiferParameters()
SMALL = dict(size=10e3, n_cells=21, padding_cells=8, injection_years=1.0)  # fast grid for the tests


def test_bootstrap_interval_contains_the_true_percentile():
    """1000 numbers from a normal distribution: the true 10th percentile is −1.2816."""
    values = np.random.default_rng(3).standard_normal(1000)
    estimate, low, high = percentile_with_confidence(values, 10)
    assert low < -1.2816 < high
    assert low < estimate < high


def test_bootstrap_interval_shrinks_with_more_samples():
    values = np.random.default_rng(4).standard_normal(1000)
    _, low_small, high_small = percentile_with_confidence(values[:50], 10)
    _, low_large, high_large = percentile_with_confidence(values, 10)
    assert high_large - low_large < high_small - low_small


def test_well_test_model_recovers_exact_law():
    """Rates made with rise = 300/k + 1.5 must give back c = 300, d = 1.5 and ratios of 1."""
    k = np.array([10.0, 30.0, 100.0, 300.0, 1000.0])
    rates = 7.5 / (300 / k + 1.5)
    c, d, ratios = fit_well_test_model(k, rates, allowed_rise=7.5)
    assert c == pytest.approx(300)
    assert d == pytest.approx(1.5)
    assert np.allclose(ratios, 1.0)
    assert predict_safe_rate(100.0, c, d, 7.5) == pytest.approx(7.5 / 4.5)


def test_same_seed_gives_the_same_answer():
    first = safe_rate_in_random_field(PARAMS, 5, 0.5, 2, **SMALL)
    second = safe_rate_in_random_field(PARAMS, 5, 0.5, 2, **SMALL)
    assert first == second


def test_no_variability_gives_the_uniform_rock_answer():
    rate, k_at_well = safe_rate_in_random_field(PARAMS, 5, 0.0, 2, **SMALL)

    def uniform(rate):
        well = Well(x=SMALL["size"] / 2, y=SMALL["size"] / 2, rate_mt_per_year=rate)
        return Aquifer2D(PARAMS, SMALL["size"], SMALL["size"], SMALL["n_cells"], SMALL["n_cells"], [well],
                         padding_cells=SMALL["padding_cells"])
    expected, _ = max_safe_rate(uniform, SMALL["injection_years"], dt_years=0.25)
    assert rate == pytest.approx(expected, rel=1e-9)
    assert k_at_well == pytest.approx(100.0, rel=1e-3)  # the 100 mD default


def test_cache_file_is_reused(tmp_path):
    cache = tmp_path / "runs.csv"
    rates, k = run_monte_carlo(PARAMS, 3, 0.5, 2, SMALL["size"], SMALL["n_cells"], SMALL["padding_cells"],
                               SMALL["injection_years"], cache_file=cache)
    assert len(cache.read_text().strip().splitlines()) == 1 + 3  # header + 3 fields

    again, _ = run_monte_carlo(PARAMS, 3, 0.5, 2, SMALL["size"], SMALL["n_cells"], SMALL["padding_cells"],
                               SMALL["injection_years"], cache_file=cache)
    assert np.allclose(again, rates)
    assert len(cache.read_text().strip().splitlines()) == 1 + 3  # nothing recomputed
