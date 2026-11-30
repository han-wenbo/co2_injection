"""
Radial 1D simulation: one CO2 injection well in the centre of a round aquifer.
This is our 1D toy model.

Run from the project folder:

    python run_1d.py                            interactive window: play, pause, replay,
                                                change the speed and the parameters
    python run_1d.py --boundary closed --radius 10
                                                a sealed, round compartment of radius 10 km
    python run_1d.py --save results/1d.gif      save an animation file instead (no window)

Why radial and not a straight strip? For a single well the fluid spreads out
in circles, so the pressure only depends on the distance r from the well. A
straight 1D strip gives an answer that depends on how wide we assume the
strip to be (see model_1d.py), so it cannot tell us whether a rate is safe.

The command-line options only set the starting values; in the window
everything can be changed.
"""

import argparse
from dataclasses import dataclass, replace

from co2sim.animation import save_animation_1d
from co2sim.interactive import ChoiceControl, NumberControl, open_viewer_1d
from co2sim.model_radial import AquiferRadial
from co2sim.parameters import MILLIDARCY, SECONDS_PER_YEAR, AquiferParameters
from co2sim.solvers import count_snapshots, make_solver, simulate
from co2sim.summary import print_summary
from co2sim.wells import Well

# --------------------------------------------------------------------------
# Fixed settings (edit here)
# --------------------------------------------------------------------------
N_RINGS = 300  # rings from the borehole wall (0.1 m) to the outer radius, log-spaced
SIMULATED_YEARS = 40

IMPLICIT_DT_YEARS = 0.05  # time step [years] (~18 days)
YEARS_PER_FRAME = 0.25  # saved animations: one frame every 3 months

# Only the implicit methods: the rings next to the borehole are a few millimetres
# thin, so explicit Euler would need time steps of a fraction of a second
# (40 years = billions of steps). That is exactly why implicit methods exist.
METHODS = ("implicit", "crank-nicolson")


# --------------------------------------------------------------------------
# Settings that can be changed in the window
# --------------------------------------------------------------------------
@dataclass
class Settings:
    boundary: str = "open"  # open: the aquifer continues; closed: a sealed round compartment
    method: str = "implicit"
    rate: float = 1.0  # injection rate [Mt CO2 per year] (Sleipner, Norway: about 1)
    injection_years: float = 20  # the well is switched off after this many years
    permeability_md: float = 100.0  # permeability of the rock [mD]
    porosity: float = 0.20
    radius_km: float = 300.0  # outer radius of the modelled area [km]


NUMBER_CONTROLS = [
    NumberControl("rate", "injection rate [Mt/yr]", 0.1, 5.0, step=0.1),
    NumberControl("injection_years", "injection time [years]", 1, 35, step=1),
    NumberControl("permeability_md", "permeability k [mD]", 10, 1000, log_scale=True),
    NumberControl("porosity", "porosity φ", 0.05, 0.35, step=0.01),
    NumberControl("radius_km", "outer radius [km]", 2, 300, log_scale=True),
]
CHOICE_CONTROLS = [
    ChoiceControl("boundary", "boundary", ("open", "closed")),
    ChoiceControl("method", "method", METHODS),
]


def build_simulation(settings):
    """Create the model and the solver for the given settings: (model, solver, end_time)."""
    params = replace(AquiferParameters(), permeability=settings.permeability_md * MILLIDARCY,
                     porosity=settings.porosity)
    well = Well(x=0.0, rate_mt_per_year=settings.rate, stop_year=settings.injection_years)
    aquifer = AquiferRadial(params, well, settings.radius_km * 1e3, N_RINGS, boundary=settings.boundary)

    solver = make_solver(settings.method, aquifer, IMPLICIT_DT_YEARS * SECONDS_PER_YEAR)
    end_time = SIMULATED_YEARS * SECONDS_PER_YEAR

    print_summary(aquifer, solver, end_time)
    return aquifer, solver, end_time


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--boundary", choices=["open", "closed"], default="open",
                        help="open: aquifer continues beyond the outer radius; closed: sealed compartment")
    parser.add_argument("--radius", type=float, default=300.0, help="outer radius [km]")
    parser.add_argument("--method", choices=list(METHODS), default="implicit", help="time-stepping method")
    parser.add_argument("--rate", type=float, default=1.0, help="injection rate [Mt CO2 per year]")
    parser.add_argument("--save", metavar="FILE", help="save an animation (.gif or .mp4) instead of opening the window")
    return parser.parse_args()


def main():
    args = parse_arguments()
    settings = Settings(boundary=args.boundary, method=args.method, rate=args.rate, radius_km=args.radius)

    if args.save:
        aquifer, solver, end_time = build_simulation(settings)
        frame_interval = YEARS_PER_FRAME * SECONDS_PER_YEAR
        save_animation_1d(
            aquifer,
            make_snapshots=lambda: simulate(aquifer, solver, end_time, frame_interval),
            n_frames=count_snapshots(end_time, solver.dt, frame_interval),
            path=args.save,
            end_time=end_time,
        )
    else:
        open_viewer_1d(settings, build_simulation, NUMBER_CONTROLS, CHOICE_CONTROLS)


if __name__ == "__main__":
    main()
