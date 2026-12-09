"""
Tests for phase 3: the maximum safe injection rate (co2sim/injectivity.py).

Run from the project folder:   python -m pytest
"""

import math

import pytest

from co2sim.injectivity import (
    closed_compartment_capacity,
    max_safe_rate,
    max_safe_rate_over_time,
    rise_history,
)
from co2sim.model_2d import Aquifer2D
from co2sim.model_radial import AquiferRadial
from co2sim.parameters import AquiferParameters
from co2sim.wells import Well

PARAMS = AquiferParameters()


def small_2d(rate):
    """A small, fast 2D model with two wells."""
    wells = [Well(x=4e3, y=5e3, rate_mt_per_year=rate), Well(x=6e3, y=5e3, rate_mt_per_year=rate)]
    return Aquifer2D(PARAMS, 10e3, 10e3, 21, 21, wells, padding_cells=8)


def radial(rate, radius=20e3, boundary="open"):
    return AquiferRadial(PARAMS, Well(x=0.0, rate_mt_per_year=rate), radius, 80, boundary=boundary)


def test_rise_scales_linearly_with_the_rate():
    _, rises_1 = rise_history(small_2d(1.0), 1.0, dt_years=0.05)
    _, rises_3 = rise_history(small_2d(3.0), 1.0, dt_years=0.05)
    for rise_1, rise_3 in zip(rises_1, rises_3):
        assert rise_3 == pytest.approx(3 * rise_1, rel=1e-9)


def test_safe_rate_puts_the_peak_exactly_on_the_limit():
    rate, _ = max_safe_rate(small_2d, 2.0)
    _, rises = rise_history(small_2d(rate), 2.0)
    assert PARAMS.initial_pressure + max(rises) == pytest.approx(PARAMS.max_safe_pressure, rel=1e-9)


def test_pressure_only_rises_while_injecting():
    """The peak of an injection of T years is reached at T (used by max_safe_rate_over_time)."""
    _, rises = rise_history(radial(1.0, boundary="closed", radius=5e3), 5.0)
    for earlier, later in zip(rises[:-1], rises[1:]):
        assert later >= earlier


def test_safe_rate_over_time_agrees_with_separate_runs():
    years, rates = max_safe_rate_over_time(radial, 4.0, dt_years=0.05)
    for duration in (1.0, 4.0):
        i = min(range(len(years)), key=lambda n: abs(years[n] - duration))
        separate, _ = max_safe_rate(radial, duration, dt_years=0.05)
        assert rates[i] == pytest.approx(separate, rel=1e-9)


def test_longer_injection_means_lower_safe_rate():
    _, rates = max_safe_rate_over_time(radial, 10.0)
    assert rates[-1] < rates[0]


def test_closed_compartment_stays_below_its_capacity_bound():
    radius = 5e3
    bound = closed_compartment_capacity(PARAMS, math.pi * radius**2 * PARAMS.thickness)  # [Mt]
    years, rates = max_safe_rate_over_time(lambda rate: radial(rate, radius, "closed"), 40.0, dt_years=0.1)
    for year, rate in zip(years, rates):
        assert rate * year < bound


def test_capacity_bound_formula():
    # φ c_t V Δp_allowed ρ = 0.2 · 1e-9 · 1e10 m³ · 7.5e6 Pa · 700 kg/m³ = 1.05e10 kg = 10.5 Mt
    assert closed_compartment_capacity(PARAMS, 1e10) == pytest.approx(10.5, rel=1e-3)
