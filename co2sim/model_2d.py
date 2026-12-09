"""
2D model: the aquifer seen from above (map view), cut into cells.

    y ↑
      | (0,ny-1)  ...  (nx-1,ny-1) |
      |   ...      ★ well    ...   |
      | (0,0)     ...    (nx-1,0)  |
      +----------------------------→ x

Arrays have shape (rows, columns): `array[j, i]` is the cell at (x[i], y[j]).
Row j is the y-direction, column i the x-direction (the layout that
matplotlib's imshow uses).

Compared with 1D, every cell now has up to four neighbours (left, right,
below, above), so fluid can spread out in all directions.

The grid: a uniform "core" plus growing padding cells
-----------------------------------------------------
The area we look at (the core, size_x × size_y) is cut into nx × ny equal
cells. Around it, `padding_cells` extra rings of cells can be added, each
`padding_growth` times wider than the previous one:

    | big | bigger | ... | core: equal cells ... | ... | bigger | big |

Why: after 20 years the pressure signal travels ~70 km, so a 50 km area with
p = p0 fixed at its edges lets the pressure escape too easily (about 5 % too
low at the well). A few padding cells push the edges hundreds of km away for
the price of a few dozen extra columns and rows. The plots only show the core.
"""

import numpy as np

from .finite_volume import assemble_flow_matrix
from .wellbore import near_well_rise, peaceman_radius


def padding_widths(first_width, n_cells, growth):
    """Widths of `n_cells` padding cells, the first one `growth` times `first_width` [m]."""
    widths = []
    width = first_width
    for _ in range(n_cells):
        width = width * growth
        widths.append(width)
    return np.array(widths)


class Aquifer2D:
    def __init__(self, params, size_x, size_y, nx, ny, wells, permeability=None, boundary="open",
                 padding_cells=0, padding_growth=1.3):
        """
        Parameters
        ----------
        params : AquiferParameters
        size_x, size_y : size of the core area [m] (the part that is plotted)
        nx, ny : number of equal cells in the core, in x and y
        wells : list of Well (they must lie inside the core)
        permeability : k of every core cell [m²], array of shape (ny, nx).
            None means "params.permeability everywhere". The padding cells
            always get params.permeability: faults and other features exist
            only where the map shows them (a fault reaching the edge of the
            core ends there, and the rock beyond is ordinary sandstone).
        boundary : "open"   – beyond the outer edge the pressure stays at p0
                   "closed" – the outer edge is sealed: no fluid can leave
        padding_cells : number of growing cells added on each side (0 = none)
        padding_growth : each padding cell is this many times wider than the previous one
        """
        if boundary not in ("open", "closed"):
            raise ValueError(f"boundary must be 'open' or 'closed', not {boundary!r}")

        self.params = params
        self.wells = list(wells)
        self.boundary = boundary
        self.size_x, self.size_y = size_x, size_y
        self.padding_cells = padding_cells

        # ---- grid: widths of all columns and rows (padding + core + padding) ----
        self.dx = size_x / nx  # core cell size [m]
        self.dy = size_y / ny
        pad_x = padding_widths(self.dx, padding_cells, padding_growth)
        pad_y = padding_widths(self.dy, padding_cells, padding_growth)
        self.cell_dx = np.concatenate([pad_x[::-1], np.full(nx, self.dx), pad_x])  # [m]
        self.cell_dy = np.concatenate([pad_y[::-1], np.full(ny, self.dy), pad_y])

        # cell centres; the core starts at x = 0, padding cells have x < 0 or x > size_x
        x_faces = np.concatenate([[0.0], np.cumsum(self.cell_dx)]) - pad_x.sum()
        y_faces = np.concatenate([[0.0], np.cumsum(self.cell_dy)]) - pad_y.sum()
        self.x = (x_faces[:-1] + x_faces[1:]) / 2  # [m]
        self.y = (y_faces[:-1] + y_faces[1:]) / 2
        self.outer_extent = (x_faces[0], x_faces[-1], y_faces[0], y_faces[-1])  # [m]

        self.shape = (len(self.cell_dy), len(self.cell_dx))
        n = padding_cells
        self.core = (slice(n, n + ny), slice(n, n + nx))  # array[self.core] = the core cells only

        # ---- permeability of every cell ----
        if permeability is None:
            permeability = np.full((ny, nx), params.permeability)
        permeability = np.asarray(permeability, dtype=float)
        if permeability.shape != (ny, nx):
            raise ValueError(f"permeability must have the core shape {(ny, nx)}")
        k = self.permeability = np.pad(permeability, n, mode="constant", constant_values=params.permeability)

        H, mu = params.thickness, params.viscosity
        width_x = self.cell_dx[np.newaxis, :]  # shape (1, columns): broadcasts over the rows
        width_y = self.cell_dy[:, np.newaxis]  # shape (rows, 1): broadcasts over the columns

        # ---- storage of every cell: φ · c_t · volume [m³/Pa] ----
        self.storage = params.porosity * params.total_compressibility * width_x * width_y * H

        # ---- faces between left/right neighbours: shape (rows, columns-1) ----
        # Fluid crosses an area (cell height dy) × H. On its way from one cell
        # centre to the next it passes half of each cell; the two halves act like
        # two resistances in a row:  1/T = (dx_a/2)/(k_a·A/μ) + (dx_b/2)/(k_b·A/μ).
        # For equal cells this is the usual "harmonic mean of k, divided by dx".
        half_resistance_x = width_x / 2 / k  # [s/m] per unit of (area/μ)
        self.transmissibility_x = (width_y * H / mu) / (half_resistance_x[:, :-1] + half_resistance_x[:, 1:])

        # ---- faces between lower/upper neighbours: shape (rows-1, columns) ----
        half_resistance_y = width_y / 2 / k
        self.transmissibility_y = (width_x * H / mu) / (half_resistance_y[:-1, :] + half_resistance_y[1:, :])

        # ---- open edges: a face to the outside, half a cell away from the centre ----
        self.boundary_transmissibility = np.zeros(self.shape)
        if boundary == "open":
            to_left_right = k * (width_y * H) / mu / (width_x / 2)
            to_bottom_top = k * (width_x * H) / mu / (width_y / 2)
            self.boundary_transmissibility[:, 0] += to_left_right[:, 0]  # left edge
            self.boundary_transmissibility[:, -1] += to_left_right[:, -1]  # right edge
            self.boundary_transmissibility[0, :] += to_bottom_top[0, :]  # bottom edge
            self.boundary_transmissibility[-1, :] += to_bottom_top[-1, :]  # top edge

        # ---- which cell contains each well ----
        self.well_cells = []
        for well in self.wells:
            self.well_cells.append(self.cell_index(well.x, well.y))

    def cell_index(self, x, y):
        """(row j, column i) of the core cell that contains the point (x, y) [m]."""
        if not (0 <= x <= self.size_x and 0 <= y <= self.size_y):
            raise ValueError(f"point ({x}, {y}) m is outside the core area")
        core_rows, core_columns = self.core
        ny = core_rows.stop - core_rows.start
        nx = core_columns.stop - core_columns.start
        i = min(int(x // self.dx), nx - 1)
        j = min(int(y // self.dy), ny - 1)
        return j + self.padding_cells, i + self.padding_cells

    def net_inflow(self, overpressure):
        """Net volume of fluid flowing INTO each cell from its neighbours [m³/s].

        2D version of the term ∂/∂x( k/μ ∂p/∂x ) + ∂/∂y( k/μ ∂p/∂y ),
        multiplied by the cell volume.
        """
        dp = overpressure

        # flow through the faces, positive = towards +x (right) or +y (up)
        flow_right = self.transmissibility_x * (dp[:, :-1] - dp[:, 1:])
        flow_up = self.transmissibility_y * (dp[:-1, :] - dp[1:, :])

        inflow = np.zeros_like(dp)
        inflow[:, :-1] -= flow_right  # cell left of a face loses ...
        inflow[:, 1:] += flow_right  # ... cell right of it gains
        inflow[:-1, :] -= flow_up  # cell below a face loses ...
        inflow[1:, :] += flow_up  # ... cell above it gains

        # through open edges, fluid leaves towards the outside, where Δp = 0
        inflow -= self.boundary_transmissibility * dp
        return inflow

    def source(self, time):
        """Volume injected into each cell by the wells [m³/s] at the moment `time` [s]."""
        q = np.zeros(self.shape)
        for well, cell in zip(self.wells, self.well_cells):
            q[cell] += well.volume_rate(time, self.params.co2_density)
        return q

    def average_source(self, t_start, t_end):
        """Volume injected into each cell [m³/s], averaged over the step t_start → t_end.

        This is what the solvers use (see Well.average_volume_rate)."""
        q = np.zeros(self.shape)
        for well, cell in zip(self.wells, self.well_cells):
            q[cell] += well.average_volume_rate(t_start, t_end, self.params.co2_density)
        return q

    def flow_matrix(self):
        """Sparse matrix L with  L @ Δp.ravel() == -net_inflow(Δp).ravel()."""
        rows, columns = self.shape
        index = np.arange(rows * columns).reshape(self.shape)  # cell (j, i) has number index[j, i]

        # every face connects cell_a with cell_b
        cell_a = np.concatenate([index[:, :-1].ravel(), index[:-1, :].ravel()])
        cell_b = np.concatenate([index[:, 1:].ravel(), index[1:, :].ravel()])
        transmissibility = np.concatenate([self.transmissibility_x.ravel(), self.transmissibility_y.ravel()])

        return assemble_flow_matrix(
            rows * columns, cell_a, cell_b, transmissibility, self.boundary_transmissibility.ravel()
        )

    # ---- pressure in the boreholes and the safety check ----------------------
    def well_pressures(self, pressure, time):
        """Pressure INSIDE each borehole [Pa], one value per well (see wellbore.py).

        pressure : the cell pressures [Pa] at `time` [s]
        """
        r_eq = peaceman_radius(self.dx, self.dy)
        result = []
        for well, cell in zip(self.wells, self.well_cells):
            rate = well.volume_rate(time, self.params.co2_density)
            extra = near_well_rise(rate, self.permeability[cell], self.params, r_far=r_eq, r_near=well.radius)
            result.append(pressure[cell] + extra)
        return result

    def highest_pressure(self, pressure, time):
        """The highest pressure the rock sees [Pa]: in a cell or inside a borehole.

        This is the number to compare with the safety limit."""
        highest = float(pressure.max())
        for p_well in self.well_pressures(pressure, time):
            highest = max(highest, p_well)
        return highest
