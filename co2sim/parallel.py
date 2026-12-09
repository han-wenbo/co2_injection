"""
Parallel time stepping on the CPU: the explicit Euler step on several cores.

Why the explicit step can run in parallel
-----------------------------------------
In one time step every cell is updated with

    new = old + dt / storage · (flow in from the neighbours + well)

Every cell only READS old pressures and only WRITES its own new value. Within
one step the cells do not depend on each other, so several cores can update
different cells at the same time and the result is exactly the same.

This holds for any grid of the 2D model: the loops below never use a cell
size. Everything that depends on the grid (equal core cells, growing padding
cells, the rock) is already inside the arrays the model provides, one
transmissibility per face and one storage per cell.

The time steps themselves cannot run in parallel: step n+1 needs the result
of step n.

How it is done
--------------
The update is written below as plain loops over the cells. Numba compiles
these loops to machine code. Every loop is compiled twice from the same
Python function:

    *_sequential    one core
    *_parallel      `prange` shares the outer loop between the cores

Same code, same result, different number of cores: a fair comparison.
(The original solver, `solvers.ExplicitEuler`, uses NumPy array operations
instead of loops. It also runs on one core.)
"""

import numpy as np
from numba import njit, prange

from .solvers import max_stable_time_step


# --------------------------------------------------------------------------
# One explicit Euler step, written cell by cell
# --------------------------------------------------------------------------
def _explicit_step_1d(old, new, face_t, boundary_t, storage, source, dt):
    """new[i] = old[i] + dt · (net inflow + well) / storage, for a row of cells.

    face_t[i] is the transmissibility of the face between cell i and cell i+1.
    """
    n = old.shape[0]
    for i in prange(n):  # the cores share these iterations
        p = old[i]
        inflow = -boundary_t[i] * p  # through an open end (0 for all other cells)
        if i > 0:
            inflow += face_t[i - 1] * (old[i - 1] - p)  # from the left neighbour
        if i < n - 1:
            inflow += face_t[i] * (old[i + 1] - p)  # from the right neighbour
        new[i] = p + dt * (inflow + source[i]) / storage[i]


def _explicit_step_2d(old, new, t_x, t_y, boundary_t, storage, source, dt):
    """The same for a grid of cells; every cell has up to four neighbours.

    t_x[j, i] : face between cell (j, i) and its right neighbour (j, i+1)
    t_y[j, i] : face between cell (j, i) and the cell above it  (j+1, i)
    """
    ny, nx = old.shape
    for j in prange(ny):  # the cores share the rows ...
        for i in range(nx):  # ... and each core walks along its rows
            p = old[j, i]
            inflow = -boundary_t[j, i] * p  # through an open edge
            if i > 0:
                inflow += t_x[j, i - 1] * (old[j, i - 1] - p)  # from the left
            if i < nx - 1:
                inflow += t_x[j, i] * (old[j, i + 1] - p)  # from the right
            if j > 0:
                inflow += t_y[j - 1, i] * (old[j - 1, i] - p)  # from below
            if j < ny - 1:
                inflow += t_y[j, i] * (old[j + 1, i] - p)  # from above
            new[j, i] = p + dt * (inflow + source[j, i]) / storage[j, i]


# Compile each loop twice. Without parallel=True, `prange` is an ordinary `range`.
explicit_step_1d_sequential = njit(_explicit_step_1d)
explicit_step_1d_parallel = njit(parallel=True)(_explicit_step_1d)
explicit_step_2d_sequential = njit(_explicit_step_2d)
explicit_step_2d_parallel = njit(parallel=True)(_explicit_step_2d)


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------
def step_arguments(model):
    """The constant arrays a step needs, in the order of the step functions."""
    if len(model.shape) == 1:
        arrays = (model.face_transmissibility, model.boundary_transmissibility, model.storage)
    else:
        arrays = (model.transmissibility_x, model.transmissibility_y,
                  model.boundary_transmissibility, model.storage)
    return tuple(np.ascontiguousarray(a, dtype=np.float64) for a in arrays)


class CachedSource:
    """model.average_source(t_start, t_end), rebuilt only when the injection changes.

    The injection is averaged over the time step, exactly as in
    solvers.ExplicitEuler (see Well.average_volume_rate). model.average_source()
    fills a whole new array on every call. The injection changes only in the
    few steps in which a well is switched on or off, so we keep the last array
    and reuse it.
    """

    def __init__(self, model):
        self.model = model
        self._rates = None
        self._array = None

    def get(self, t_start, t_end):
        density = self.model.params.co2_density
        rates = [well.average_volume_rate(t_start, t_end, density) for well in self.model.wells]
        if rates != self._rates:  # a well was switched on or off during or before this step
            self._rates = rates
            self._array = self.model.average_source(t_start, t_end)
        return self._array


def check_stability(model, dt):
    dt_max = max_stable_time_step(model)
    if dt > dt_max:
        raise ValueError(f"dt = {dt:.4g} s is too large for explicit Euler; the stability limit is {dt_max:.4g} s")


# --------------------------------------------------------------------------
# The solver
# --------------------------------------------------------------------------
class ExplicitEulerNumba:
    """Explicit Euler with the cell loops above. Same interface as solvers.ExplicitEuler.

    parallel=False : one core
    parallel=True  : all cores; numba.set_num_threads(n) limits them to n
    """

    def __init__(self, model, dt, parallel=True):
        check_stability(model, dt)
        self.model = model
        self.dt = dt
        self.name = "explicit Euler (Numba, " + ("parallel)" if parallel else "one core)")

        if len(model.shape) == 1:
            self._step = explicit_step_1d_parallel if parallel else explicit_step_1d_sequential
        else:
            self._step = explicit_step_2d_parallel if parallel else explicit_step_2d_sequential
        self._arguments = step_arguments(model)
        self._source = CachedSource(model)

        # "old" and "new" pressures live in two arrays that swap roles every step
        self._buffers = [np.empty(model.shape), np.empty(model.shape)]

    def step(self, overpressure, time):
        """Return the overpressure one time step later.

        The returned array is reused two steps later: copy it if you need to keep it.
        """
        new = self._buffers[1] if overpressure is self._buffers[0] else self._buffers[0]
        source = self._source.get(time, time + self.dt)
        self._step(overpressure, new, *self._arguments, source, self.dt)
        return new
