"""
Tests for the fixes made after the progress review:

1. pressure inside the borehole (Peaceman correction, wellbore.py)
2. radial 1D model (model_radial.py)
3. growing padding cells, so the model's edge is far away (model_2d.py)
4. injection averaged over each time step (wells.py, solvers.py)

Run from the project folder:   python -m pytest
"""

import numpy as np
import pytest

from co2sim.analytical import overpressure_theis
from co2sim.model_1d import Aquifer1D
from co2sim.model_2d import Aquifer2D
from co2sim.model_radial import AquiferRadial
from co2sim.parameters import MPA, SECONDS_PER_YEAR, AquiferParameters
from co2sim.solvers import SOLVERS, make_solver, pick_time_step, run_to_end
from co2sim.wells import Well

PARAMS = AquiferParameters()
YEAR = SECONDS_PER_YEAR
FULL_RATE = Well(x=0.0).full_volume_rate(PARAMS.co2_density)  # 1 Mt/yr as m³/s


def random_rock(shape, seed=0):
    """Permeability that varies randomly between 10 and 1000 mD."""
    rng = np.random.default_rng(seed)
    return PARAMS.permeability * 10 ** rng.uniform(-1, 1, size=shape)


def run(model, dt, end_time, method="implicit"):
    """Final pressure [Pa] after end_time."""
    return run_to_end(model, make_solver(method, model, dt), end_time)


# --------------------------------------------------------------------------
# 4. Injection averaged over each time step
# --------------------------------------------------------------------------
def test_average_rate_counts_only_the_part_of_the_step_with_the_pump_on():
    well = Well(x=0.0, start_year=1.0, stop_year=2.0)
    assert well.average_volume_rate(0.0, 0.5 * YEAR, 700.0) == 0.0  # before
    assert well.average_volume_rate(1.2 * YEAR, 1.4 * YEAR, 700.0) == pytest.approx(FULL_RATE)  # during
    assert well.average_volume_rate(1.9 * YEAR, 2.1 * YEAR, 700.0) == pytest.approx(FULL_RATE / 2)  # stops halfway
    assert well.average_volume_rate(2.0 * YEAR, 2.5 * YEAR, 700.0) == 0.0  # after


@pytest.mark.parametrize("method", list(SOLVERS))
def test_well_stopping_mid_step_injects_exactly_its_volume(method):
    """The well stops after 0.13 years, which is not a whole number of time
    steps. In a closed aquifer every injected m³ stays, so the stored volume
    must equal rate × 0.13 years exactly. (Before the fix, backward Euler lost
    the whole step in which the well stopped.)"""
    well = Well(x=5e3, y=5e3, stop_year=0.13)
    model = Aquifer2D(PARAMS, 10e3, 10e3, 11, 11, [well], boundary="closed")
    dt = pick_time_step(method, model, implicit_dt=0.02 * YEAR)

    overpressure = run(model, dt, 0.3 * YEAR, method) - PARAMS.initial_pressure

    stored = np.sum(model.storage * overpressure)
    assert stored == pytest.approx(FULL_RATE * 0.13 * YEAR, rel=1e-8)


# --------------------------------------------------------------------------
# 2. Radial model
# --------------------------------------------------------------------------
@pytest.mark.parametrize("boundary", ["open", "closed"])
def test_radial_flow_matrix_matches_net_inflow(boundary):
    model = AquiferRadial(PARAMS, Well(x=0.0), 50e3, 40, permeability=random_rock(40), boundary=boundary)
    overpressure = np.random.default_rng(1).random(40) * MPA
    assert np.allclose(model.flow_matrix() @ overpressure, -model.net_inflow(overpressure))


def test_closed_radial_compartment_keeps_all_injected_fluid():
    model = AquiferRadial(PARAMS, Well(x=0.0), 5e3, 60, permeability=random_rock(60), boundary="closed")
    overpressure = run(model, 0.01 * YEAR, 0.5 * YEAR) - PARAMS.initial_pressure
    assert np.sum(model.storage * overpressure) == pytest.approx(FULL_RATE * 0.5 * YEAR, rel=1e-8)


def test_radial_model_matches_theis_in_the_rock_and_in_the_borehole():
    well = Well(x=0.0)
    model = AquiferRadial(PARAMS, well, 200e3, 200)
    end = 2 * YEAR
    pressure = run(model, 0.01 * YEAR, end)

    # in the rock, from 10 m to 20 km
    compare = (model.x > 10) & (model.x < 20e3)
    exact = overpressure_theis(model.x[compare], end, FULL_RATE, PARAMS)
    assert pressure[compare] - PARAMS.initial_pressure == pytest.approx(exact, rel=2e-3, abs=1e-3 * exact.max())

    # in the borehole (just before the end, so the well is still on)
    borehole = model.well_pressures(pressure, end - 1.0)[0]
    exact_borehole = PARAMS.initial_pressure + overpressure_theis(well.radius, end, FULL_RATE, PARAMS)
    assert borehole == pytest.approx(exact_borehole, rel=1e-3)


# --------------------------------------------------------------------------
# 3. Padding cells
# --------------------------------------------------------------------------
def test_padding_widths_grow():
    model = Aquifer2D(PARAMS, 10e3, 10e3, 10, 10, [], padding_cells=3, padding_growth=2.0)
    assert list(model.cell_dx) == [8e3, 4e3, 2e3] + [1e3] * 10 + [2e3, 4e3, 8e3]
    assert model.outer_extent == (-14e3, 24e3, -14e3, 24e3)
    assert model.x[model.core[1]][0] == pytest.approx(500.0)  # the core still starts at x = 0


@pytest.mark.parametrize("boundary", ["open", "closed"])
def test_padded_flow_matrix_matches_net_inflow(boundary):
    model = Aquifer2D(PARAMS, 10e3, 8e3, 13, 9, wells=[], permeability=random_rock((9, 13)),
                      boundary=boundary, padding_cells=4)
    overpressure = np.random.default_rng(1).random(model.shape) * MPA
    assert np.allclose(model.flow_matrix() @ overpressure.ravel(), -model.net_inflow(overpressure).ravel())


def test_closed_padded_aquifer_keeps_all_injected_fluid():
    well = Well(x=3e3, y=4e3)
    model = Aquifer2D(PARAMS, 10e3, 10e3, 15, 15, [well], permeability=random_rock((15, 15)),
                      boundary="closed", padding_cells=5)
    overpressure = run(model, 0.01 * YEAR, 0.2 * YEAR) - PARAMS.initial_pressure
    assert np.sum(model.storage * overpressure) == pytest.approx(FULL_RATE * 0.2 * YEAR, rel=1e-8)


def test_padded_grid_with_centred_well_stays_symmetric():
    model = Aquifer2D(PARAMS, 10e3, 10e3, 21, 21, [Well(x=5e3, y=5e3)], padding_cells=6)
    overpressure = run(model, 0.02 * YEAR, 1 * YEAR) - PARAMS.initial_pressure
    assert np.allclose(overpressure, overpressure[::-1, :])
    assert np.allclose(overpressure, overpressure[:, ::-1])
    assert np.allclose(overpressure, overpressure.T)


def test_without_padding_the_grid_is_unchanged():
    """padding_cells=0 must give exactly the old uniform grid (same faces, same storage)."""
    model = Aquifer2D(PARAMS, 10e3, 8e3, 13, 9, wells=[], permeability=random_rock((9, 13)))
    assert model.shape == (9, 13)
    assert np.allclose(model.cell_dx, 10e3 / 13)
    assert np.allclose(model.storage, PARAMS.porosity * PARAMS.total_compressibility * (10e3 / 13) * (8e3 / 9)
                       * PARAMS.thickness)


# --------------------------------------------------------------------------
# 1. Pressure inside the borehole
# --------------------------------------------------------------------------
def test_borehole_pressure_matches_theis_at_the_well_radius():
    well = Well(x=20e3, y=20e3)
    model = Aquifer2D(PARAMS, 40e3, 40e3, 81, 81, [well], padding_cells=16)
    end = 2 * YEAR
    pressure = run(model, 0.02 * YEAR, end)

    borehole = model.well_pressures(pressure, end - 1.0)[0]
    exact = PARAMS.initial_pressure + overpressure_theis(well.radius, end, FULL_RATE, PARAMS)
    assert borehole == pytest.approx(exact, rel=2e-3)


def test_borehole_pressure_does_not_depend_on_the_grid():
    """The cell value rises when the grid is refined; the borehole pressure must not."""
    cell_values, borehole_values = [], []
    for n_cells in (41, 81):
        well = Well(x=20e3, y=20e3)
        model = Aquifer2D(PARAMS, 40e3, 40e3, n_cells, n_cells, [well], padding_cells=16)
        pressure = run(model, 0.02 * YEAR, 1 * YEAR)
        cell_values.append(pressure[model.well_cells[0]])
        borehole_values.append(model.well_pressures(pressure, 1 * YEAR - 1.0)[0])

    assert cell_values[1] - cell_values[0] > 0.1 * MPA  # the cell value moves ...
    assert borehole_values[1] == pytest.approx(borehole_values[0], abs=0.01 * MPA)  # ... the borehole does not


def test_safety_check_uses_the_borehole_pressure():
    well = Well(x=5e3, y=5e3)
    model = Aquifer2D(PARAMS, 10e3, 10e3, 21, 21, [well])
    pressure = run(model, 0.02 * YEAR, 0.5 * YEAR)
    assert model.highest_pressure(pressure, 0.5 * YEAR - 1.0) > pressure.max() + 1.0 * MPA


def test_no_correction_when_the_well_is_off():
    well = Well(x=5e3, y=5e3, stop_year=0.2)
    model = Aquifer2D(PARAMS, 10e3, 10e3, 21, 21, [well])
    pressure = run(model, 0.02 * YEAR, 0.5 * YEAR)
    assert model.well_pressures(pressure, 0.5 * YEAR)[0] == pressure[model.well_cells[0]]


def test_straight_strip_has_no_borehole_correction():
    model = Aquifer1D(PARAMS, 10e3, 1e3, 51, [Well(x=5e3)])
    pressure = run(model, 0.01 * YEAR, 0.5 * YEAR)
    assert model.highest_pressure(pressure, 0.5 * YEAR) == pressure.max()
