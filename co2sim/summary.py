"""Print the key numbers of a simulation before it starts."""

import math

from .parameters import MPA, MILLIDARCY, SECONDS_PER_YEAR
from .solvers import max_stable_time_step


def print_summary(model, solver, end_time):
    p = model.params
    if hasattr(model, "r_faces"):  # radial model
        grid = (f"{model.shape[0]} rings from r = {model.r_faces[0]:.2f} m to {model.r_faces[-1] / 1e3:.0f} km "
                f"(log-spaced)")
    elif len(model.shape) == 1:
        grid = f"{model.shape[0]} cells, dx = {model.dx:.0f} m"
    else:
        rows, columns = model.shape
        grid = f"{columns} × {rows} cells, core dx = {model.dx:.0f} m, dy = {model.dy:.0f} m"
        if model.padding_cells > 0:
            x_min, x_max, _, _ = model.outer_extent
            grid += (f", plus {model.padding_cells} growing cells per side "
                     f"(outer edge {(x_max - x_min) / 2e3:.0f} km from the centre)")
    total_rate = 0.0
    for well in model.wells:
        total_rate += well.rate_mt_per_year

    print("-" * 66)
    print(f"grid                 : {grid}, {model.boundary} boundary")
    print(f"rock                 : φ = {p.porosity}, k = {p.permeability / MILLIDARCY:.0f} mD, H = {p.thickness:.0f} m")
    print(f"fluid                : μ = {p.viscosity * 1e3:.2f} mPa·s, c_t = {p.total_compressibility:.1e} 1/Pa")
    print(f"wells                : {len(model.wells)}, total {total_rate:.2f} Mt CO2 per year")
    print(f"natural pressure p0  : {p.initial_pressure / MPA:.2f} MPa (at {p.depth:.0f} m depth)")
    print(f"safety limit         : {p.max_safe_pressure / MPA:.2f} MPa "
          f"({p.safety_factor:.0%} of fracture pressure {p.fracture_pressure / MPA:.1f} MPa)")
    print(f"diffusivity D        : {p.diffusivity:.2f} m²/s -> pressure footprint sqrt(8Dt) "
          f"~{math.sqrt(8 * p.diffusivity * SECONDS_PER_YEAR) / 1e3:.0f} km after 1 year")
    dt_limit = max_stable_time_step(model)
    if dt_limit < 60:  # e.g. the radial model: its innermost rings are millimetres thin
        limit_text = f"{dt_limit:.2g} seconds"
    else:
        limit_text = f"{dt_limit / 86400:.3f} days"
    print(f"time stepping        : {solver.name}, dt = {solver.dt / 86400:.2f} days "
          f"(explicit stability limit: {limit_text})")
    print(f"simulated time       : {end_time / SECONDS_PER_YEAR:.0f} years "
          f"= {math.ceil(end_time / solver.dt)} time steps")
    print("-" * 66)
