"""
Radial 1D model: one well in the centre, the aquifer cut into rings around it.

    seen from above:        ( ( ( ★ ) ) )      ★ = well, rings = cells

Pressure only changes with the distance r from the well. This is the right
geometry for a single well in uniform rock: fluid spreads out in circles,
exactly as in the Theis solution. (The straight 1D strip in model_1d.py is
not: its answer depends on how wide we assume the strip to be.)

The grid
--------
Close to the well the pressure changes very fast (like log r), far away
slowly. So the rings are thin near the well and thick far away: the ring
edges are spaced evenly on a log scale, from the borehole wall (r = 0.1 m)
to the outer radius (e.g. 300 km). The first ring starts at the borehole
wall, so the model gives the pressure in the borehole directly.

Flow between two rings
----------------------
For steady flow through a ring between radii r_a < r_b (Darcy's law in a
cylinder of height H):

    flow = 2 π k H / μ · (Δp_a − Δp_b) / ln(r_b / r_a)

so the transmissibility between two ring centres is 2 π k H / (μ ln(r_b/r_a)).
With different k in the two rings, the two halves act like two resistances
in a row (same idea as the harmonic mean in the straight models).
"""

import math

import numpy as np

from .finite_volume import assemble_flow_matrix
from .wellbore import near_well_rise


class AquiferRadial:
    axis_label = "distance from the well r [km] (log scale)"
    title = "radial 1D aquifer (one well in the centre)"
    log_axis = True  # rings span 0.1 m to hundreds of km: plot r on a log scale

    def __init__(self, params, well, outer_radius, n_cells, permeability=None, boundary="open"):
        """
        Parameters
        ----------
        params : AquiferParameters
        well : the Well in the centre (its x and y are ignored); well.radius is the inner edge
        outer_radius : radius of the modelled area [m]
        n_cells : number of rings
        permeability : k of every ring [m²], array of length n_cells.
            None means "params.permeability everywhere".
        boundary : "open"   – beyond the outer radius the pressure stays at p0
                   "closed" – the outer edge is sealed: a closed, round compartment
        """
        if boundary not in ("open", "closed"):
            raise ValueError(f"boundary must be 'open' or 'closed', not {boundary!r}")
        if outer_radius <= well.radius:
            raise ValueError("outer_radius must be larger than the well radius")

        self.params = params
        self.wells = [well]
        self.boundary = boundary
        self.length = outer_radius
        self.shape = (n_cells,)

        # ---- grid: ring edges evenly spaced on a log scale ----
        self.r_faces = np.geomspace(well.radius, outer_radius, n_cells + 1)  # [m]
        self.faces = self.r_faces  # same name as in the straight 1D model
        inner, outer = self.r_faces[:-1], self.r_faces[1:]
        self.x = np.sqrt(inner * outer)  # ring "centres" (geometric mean) [m]
        self.cell_widths = outer - inner  # [m]

        if permeability is None:
            permeability = np.full(n_cells, params.permeability)
        self.permeability = np.asarray(permeability, dtype=float)
        if self.permeability.shape != self.shape:
            raise ValueError(f"permeability must have shape {self.shape}")

        H, mu, k = params.thickness, params.viscosity, self.permeability

        # ---- storage of every ring: φ · c_t · volume [m³/Pa] ----
        ring_volume = math.pi * (outer**2 - inner**2) * H
        self.storage = params.porosity * params.total_compressibility * ring_volume

        # ---- transmissibility between ring i and ring i+1 ----
        # from the centre of ring i out to the edge between them, then on to the centre of ring i+1
        edge = self.r_faces[1:-1]
        resistance_inside = np.log(edge / self.x[:-1]) / k[:-1]
        resistance_outside = np.log(self.x[1:] / edge) / k[1:]
        self.face_transmissibility = 2 * math.pi * H / mu / (resistance_inside + resistance_outside)

        # ---- open outer edge: from the centre of the last ring out to r = outer_radius ----
        self.boundary_transmissibility = np.zeros(n_cells)
        if boundary == "open":
            last = n_cells - 1
            self.boundary_transmissibility[last] = (
                2 * math.pi * k[last] * H / mu / math.log(outer_radius / self.x[last])
            )

        self.well_cells = [0]  # the well injects into the innermost ring

    def net_inflow(self, overpressure):
        """Net volume of fluid flowing INTO each ring from its neighbours [m³/s]."""
        dp = overpressure
        flow_out = self.face_transmissibility * (dp[:-1] - dp[1:])  # from ring i to ring i+1

        inflow = np.zeros_like(dp)
        inflow[:-1] -= flow_out
        inflow[1:] += flow_out
        inflow -= self.boundary_transmissibility * dp  # through the open outer edge
        return inflow

    def source(self, time):
        """Volume injected into each ring by the well [m³/s] at the moment `time` [s]."""
        q = np.zeros(self.shape)
        q[0] = self.wells[0].volume_rate(time, self.params.co2_density)
        return q

    def average_source(self, t_start, t_end):
        """Volume injected into each ring [m³/s], averaged over the step t_start → t_end."""
        q = np.zeros(self.shape)
        q[0] = self.wells[0].average_volume_rate(t_start, t_end, self.params.co2_density)
        return q

    def flow_matrix(self):
        """Sparse matrix L with  L @ Δp == -net_inflow(Δp)  (for implicit solvers)."""
        n = self.shape[0]
        inner_ring = np.arange(n - 1)
        outer_ring = inner_ring + 1
        return assemble_flow_matrix(n, inner_ring, outer_ring, self.face_transmissibility,
                                    self.boundary_transmissibility)

    # ---- pressure in the borehole and the safety check -----------------------
    def well_pressures(self, pressure, time):
        """Pressure INSIDE the borehole [Pa] (a list with one value).

        The first ring starts at the borehole wall, so we only need the small
        steady-flow step from the ring's centre in to the wall."""
        well = self.wells[0]
        rate = well.volume_rate(time, self.params.co2_density)
        extra = near_well_rise(rate, self.permeability[0], self.params, r_far=self.x[0], r_near=well.radius)
        return [pressure[0] + extra]

    def highest_pressure(self, pressure, time):
        """The highest pressure the rock sees [Pa] (compare this with the safety limit)."""
        return max(float(pressure.max()), self.well_pressures(pressure, time)[0])
