"""
The parallel solvers must give the same pressures as the sequential one.

    python -m pytest tests/test_parallel.py
"""

import numpy as np
import pytest

from co2sim.model_1d import Aquifer1D
from co2sim.model_2d import Aquifer2D
from co2sim.parallel import ExplicitEulerNumba
from co2sim.parameters import SECONDS_PER_YEAR, AquiferParameters
from co2sim.solvers import ExplicitEuler, max_stable_time_step, number_of_steps, run_to_end
from co2sim.wells import Well

PARAMS = AquiferParameters()
YEAR = SECONDS_PER_YEAR


PARALLEL_SOLVERS = {
    "numba, one core": lambda model, dt: ExplicitEulerNumba(model, dt, parallel=False),
    "numba, parallel": lambda model, dt: ExplicitEulerNumba(model, dt, parallel=True),
}


def random_rock(shape, seed=0):
    """Permeability that varies randomly between 10 and 1000 mD."""
    rng = np.random.default_rng(seed)
    return PARAMS.permeability * 10 ** rng.uniform(-1, 1, size=shape)


def model_1d(boundary):
    # the well is switched off during the run, so the source term changes
    well = Well(x=4e3, rate_mt_per_year=1.0, stop_year=0.01)
    return Aquifer1D(PARAMS, 10e3, 1e3, 41, [well], permeability=random_rock(41), boundary=boundary)


def model_2d(boundary):
    wells = [Well(x=3e3, y=4e3, stop_year=0.01), Well(x=7e3, y=2e3, rate_mt_per_year=0.5, start_year=0.005)]
    return Aquifer2D(PARAMS, 10e3, 8e3, 13, 9, wells, permeability=random_rock((9, 13)), boundary=boundary)


def model_2d_padded(boundary):
    """The grid of run_2d.py in small: equal core cells with growing padding cells around them."""
    wells = [Well(x=3e3, y=4e3, stop_year=0.01), Well(x=7e3, y=2e3, rate_mt_per_year=0.5, start_year=0.005)]
    return Aquifer2D(PARAMS, 10e3, 8e3, 13, 9, wells, permeability=random_rock((9, 13)), boundary=boundary,
                     padding_cells=4, padding_growth=1.3)


@pytest.mark.parametrize("solver_name", list(PARALLEL_SOLVERS))
@pytest.mark.parametrize("boundary", ["open", "closed"])
@pytest.mark.parametrize("make_model", [model_1d, model_2d, model_2d_padded])
def test_same_pressure_as_sequential_solver(make_model, boundary, solver_name):
    model = make_model(boundary)
    dt = 0.9 * max_stable_time_step(model)
    end_time = 0.02 * YEAR  # a few hundred steps; the wells switch during the run

    expected = run_to_end(model, ExplicitEuler(model, dt), end_time)
    actual = run_to_end(model, PARALLEL_SOLVERS[solver_name](model, dt), end_time)

    # not bit-for-bit equal: the loops add the flows in a different order than NumPy
    assert actual == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("solver_name", list(PARALLEL_SOLVERS))
def test_same_borehole_pressure_as_sequential_solver(solver_name):
    """The safety check reads the pressure inside the boreholes: it must not depend on the solver."""
    model = model_2d_padded("open")
    dt = 0.9 * max_stable_time_step(model)
    end_time = 0.008 * YEAR  # both wells inject at this moment

    expected = run_to_end(model, ExplicitEuler(model, dt), end_time)
    actual = run_to_end(model, PARALLEL_SOLVERS[solver_name](model, dt), end_time)

    time = number_of_steps(end_time, dt) * dt
    assert model.well_pressures(actual, time) == pytest.approx(model.well_pressures(expected, time), rel=1e-12)
    assert model.highest_pressure(actual, time) == pytest.approx(model.highest_pressure(expected, time), rel=1e-12)


@pytest.mark.parametrize("solver_name", list(PARALLEL_SOLVERS))
@pytest.mark.parametrize("padding_cells", [0, 4])
def test_parallel_solver_keeps_all_injected_fluid(solver_name, padding_cells):
    """Sealed edges: the fluid stored in all cells equals the volume the well injected."""
    well = Well(x=3e3, y=4e3)
    model = Aquifer2D(PARAMS, 10e3, 10e3, 15, 15, [well], permeability=random_rock((15, 15)), boundary="closed",
                      padding_cells=padding_cells)
    dt = 0.9 * max_stable_time_step(model)
    end_time = 0.2 * YEAR

    pressure = run_to_end(model, PARALLEL_SOLVERS[solver_name](model, dt), end_time)

    stored = np.sum(model.storage * (pressure - PARAMS.initial_pressure))
    injected = well.volume_rate(0.0, PARAMS.co2_density) * number_of_steps(end_time, dt) * dt
    assert stored == pytest.approx(injected, rel=1e-8)


def test_parallel_solver_refuses_an_unstable_time_step():
    model = Aquifer1D(PARAMS, 10e3, 1e3, 50, wells=[])
    with pytest.raises(ValueError):
        ExplicitEulerNumba(model, 1.01 * max_stable_time_step(model))
