"""
Pressure inside the borehole, not just in the grid cell around it.

Why this is needed
------------------
A grid cell is hundreds of metres wide, but a borehole is only about 20 cm
across. The pressure a cell stores is an AVERAGE over the whole cell. Close
to the well, the pressure climbs steeply (like log(1/r)), so the pressure in
the borehole is much higher than that average. The safety limit applies to
the borehole pressure (the highest pressure the rock sees), so comparing the
cell average with the limit is too optimistic. It also makes the answer
depend on the grid: a finer grid gives a higher cell value.

The correction (Peaceman 1978)
------------------------------
Near a well, the flow is radial and almost steady, so between two distances
r_far and r_near from the well the pressure difference is (Darcy's law
in a cylinder of height H):

    Δp(r_near) − Δp(r_far) = Q μ / (2 π k H) · ln(r_far / r_near)

Peaceman showed that the value of a square grid cell equals the true
pressure at the distance

    r_eq = 0.14 · sqrt(dx² + dy²)        (≈ 0.2 · dx when dx = dy)

from the well. So the borehole pressure is

    Δp_well = Δp_cell + Q μ / (2 π k H) · ln(r_eq / r_well)

Assumptions: single fluid (brine), so near the well, where CO2 has really
replaced the brine and flows more easily, this OVERestimates the pressure,
which is the safe side. One well per cell, roughly in the cell's middle.
"""

import math


def peaceman_radius(dx, dy):
    """Distance from the well [m] at which the true pressure equals the cell value."""
    return 0.14 * math.sqrt(dx**2 + dy**2)


def near_well_rise(volume_rate, permeability, params, r_far, r_near):
    """Extra pressure [Pa] between r_far and r_near (< r_far) for steady radial flow
    of `volume_rate` [m³/s] into rock of permeability `permeability` [m²]."""
    if volume_rate == 0.0:
        return 0.0
    scale = volume_rate * params.viscosity / (2 * math.pi * permeability * params.thickness)
    return scale * math.log(r_far / r_near)
