"""
Phase 3: how fast can we inject without exceeding the safety limit?

The trick: the model is LINEAR
------------------------------
The pressure equation is linear in the pressure rise Δp and the injection q,
and Δp = 0 at the start. So if every well injects α times more, the pressure
rise is α times higher, everywhere and at every moment (also inside the
boreholes: the Peaceman term is proportional to the rate too).

That means ONE simulation is enough. Run it with every well at 1 Mt/yr and
record the highest rise Δp_1 (inside the wells, during the whole injection).
The largest safe rate is the one that makes the rise exactly the allowed rise:

    rate_max = 1 Mt/yr × Δp_allowed / Δp_1,       Δp_allowed = p_limit − p0

Example: Δp_1 = 4.68 MPa, Δp_allowed = 7.5 MPa  ->  rate_max = 1.6 Mt/yr per well.

What "safe rate" means here: all wells inject the same rate, constantly, for
the whole injection period. While a well injects, the pressure only goes up,
so the highest pressure is reached at the end of the injection period.
"""

from .parameters import SECONDS_PER_YEAR
from .solvers import BackwardEuler, simulate

REFERENCE_RATE = 1.0  # [Mt CO2 per year per well] used for the one simulation


def rise_history(model, injection_years, dt_years=0.05):
    """Run the model and record the highest pressure rise [Pa] after every time step.

    The highest pressure includes the pressure inside the boreholes
    (model.highest_pressure). The wells of `model` must be switched on for
    the whole period (stop_year = infinity).

    Returns (years, rises): two lists, one entry per time step (t = 0 left out).
    """
    p0 = model.params.initial_pressure
    dt = dt_years * SECONDS_PER_YEAR
    solver = BackwardEuler(model, dt)

    years, rises = [], []
    for time, pressure in simulate(model, solver, injection_years * SECONDS_PER_YEAR, snapshot_interval=dt):
        if time == 0.0:
            continue
        years.append(time / SECONDS_PER_YEAR)
        rises.append(model.highest_pressure(pressure, time) - p0)
    return years, rises


def max_safe_rate(make_model, injection_years, dt_years=0.05):
    """Largest rate per well [Mt/yr] that keeps the pressure below the limit.

    make_model(rate) must return a model in which every well injects `rate`
    Mt/yr without stopping. It is called once, with REFERENCE_RATE.

    Returns (rate_max, peak_rise_at_reference_rate [Pa]).
    """
    model = make_model(REFERENCE_RATE)
    _, rises = rise_history(model, injection_years, dt_years)
    peak_rise = max(rises)

    params = model.params
    allowed_rise = params.max_safe_pressure - params.initial_pressure
    return REFERENCE_RATE * allowed_rise / peak_rise, peak_rise


def max_safe_rate_over_time(make_model, longest_years, dt_years=0.05):
    """Largest safe rate [Mt/yr per well] for EVERY injection duration up to `longest_years`.

    Because the pressure only rises while the wells inject, the peak for an
    injection of T years is the rise at time T. So one simulation gives the
    answer for all durations at once.

    Returns (years, safe_rates): two lists.
    """
    model = make_model(REFERENCE_RATE)
    years, rises = rise_history(model, longest_years, dt_years)

    params = model.params
    allowed_rise = params.max_safe_pressure - params.initial_pressure
    safe_rates = []
    for rise in rises:
        safe_rates.append(REFERENCE_RATE * allowed_rise / rise)
    return years, safe_rates


def closed_compartment_capacity(params, volume):
    """Upper bound on the CO2 [Mt] a sealed compartment of rock volume `volume` [m³] can take.

    If the pressure were raised by the allowed rise EVERYWHERE in the
    compartment, the extra fluid that fits in is  φ · c_t · volume · Δp_allowed
    [m³]. In reality the pressure is highest at the well, so less fits in.
    """
    allowed_rise = params.max_safe_pressure - params.initial_pressure
    extra_volume = params.porosity * params.total_compressibility * volume * allowed_rise  # [m³]
    return extra_volume * params.co2_density / 1e9  # [Mt]
