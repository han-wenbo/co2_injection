"""
Sequential vs. parallel: how fast is the explicit Euler step?

Run from the project folder:

    python benchmark.py                     NumPy, the compiled loop on one core and on several cores
    python benchmark.py --quick             small and short: only checks that everything runs
    python benchmark.py --label laptop      name of the output files

    other options:  --sizes 201 801 1601    2D grids to test (core cells per side)
                    --threads 1 2 4 8       numbers of cores for the parallel solver
                    --padding 0             2D grids without padding cells (default: 20 per side)

The 2D grid is the one of run_2d.py: equal cells in the 50 km × 50 km core and
growing padding cells around it (see model_2d.py).

The solvers that are compared

    NumPy              the original solver (solvers.ExplicitEuler): array operations, one core
    loop               the same update written as a loop over the cells and compiled (parallel.py)
    parallel, n cores  the same loop, compiled so that n cores share the cells    (parallel.py)

What is measured

    1. The real simulation: the 2D grid of run_2d.py, 30 years. Also with the implicit
       method, to see what the choice of method is worth compared with more cores.
    2. Time per time step on grids of growing size, in 1D and in 2D.
       Every solver must give the same pressures as NumPy ("max diff" column).

"speed-up" always compares with the fastest run on ONE core of the compiled
loop ("loop" or "parallel, 1 core", whichever is faster), so that it only
shows what the extra cores are worth.

Close other programs first: anything else that uses the processor makes the
timings jump around.

Output: results/benchmark_<label>.txt, .csv and .png
"""

import argparse
import csv
import os
import platform
import subprocess
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # only save the figure, never open a window
import matplotlib.pyplot as plt
import numba
import numpy as np

from co2sim.model_1d import Aquifer1D
from co2sim.model_2d import Aquifer2D
from co2sim.parallel import ExplicitEulerNumba, explicit_step_1d_parallel
from co2sim.parameters import SECONDS_PER_YEAR, AquiferParameters
from co2sim.solvers import BackwardEuler, ExplicitEuler, max_stable_time_step, number_of_steps, run_to_end
from co2sim.wells import Well

PARAMS = AquiferParameters()
RESULTS = Path("results")
YEAR = SECONDS_PER_YEAR

SIZE = 50e3  # the 1D strip is 50 km long; the core of the 2D grid is 50 km × 50 km, as in run_2d.py
WIDTH_1D = 5e3
PADDING_CELLS = 20  # 2D: growing cells around the core, per side, as in run_2d.py
PADDING_GROWTH = 1.3

# 1D is the straight strip of model_1d.py. (run_1d.py runs the radial model, which needs an
# implicit solver: its innermost rings are millimetres thin, so explicit steps would be ~1e-5 s.)
SIZES_1D = [251, 1_000_001]  # the large one only makes sense as a speed test
SIZES_2D = [201, 401, 801, 1601, 3201]  # core cells per side; 201 is the grid of run_2d.py

CHECK_STEPS = 50  # every solver runs this many steps and is compared with NumPy
MIN_SECONDS = 0.5  # a timing run lasts at least this long ...
REPEATS = 5  # ... and the fastest of this many runs counts (the least disturbed one)


# --------------------------------------------------------------------------
# The solvers to compare
# --------------------------------------------------------------------------
class Candidate:
    """One row of the comparison: a name, how many cores it uses, how to create the solver."""

    def __init__(self, name, threads, create):
        self.name = name
        self.threads = threads
        self._create = create

    def solver(self, model, dt):
        numba.set_num_threads(self.threads)
        return self._create(model, dt)


def candidates(thread_counts):
    rows = [
        Candidate("NumPy", 1, ExplicitEuler),
        Candidate("loop", 1, lambda model, dt: ExplicitEulerNumba(model, dt, parallel=False)),
    ]
    for n in thread_counts:
        name = f"parallel, {n} core" + ("s" if n > 1 else "")
        rows.append(Candidate(name, n, lambda model, dt: ExplicitEulerNumba(model, dt, parallel=True)))
    return rows


def is_compiled_loop(name):
    return name != "NumPy"


def default_thread_counts():
    """1, 2, 4, 8, ... up to the number of cores this program may use."""
    available = numba.config.NUMBA_NUM_THREADS
    return [n for n in (1, 2, 4, 8, 16, 32, 64) if n < available] + [available]


# --------------------------------------------------------------------------
# The test problems
# --------------------------------------------------------------------------
def aquifer_1d(n_cells):
    return Aquifer1D(PARAMS, SIZE, WIDTH_1D, n_cells, [Well(x=SIZE / 2)])


def aquifer_2d(n_cells, padding_cells, stop_year=float("inf")):
    """n_cells × n_cells equal cells in the core, `padding_cells` growing cells around it per side."""
    well = Well(x=SIZE / 2, y=SIZE / 2, stop_year=stop_year)
    return Aquifer2D(PARAMS, SIZE, SIZE, n_cells, n_cells, [well],
                     padding_cells=padding_cells, padding_growth=PADDING_GROWTH)


def describe_grid_2d(n_cells, model, padding_cells):
    rows, columns = model.shape
    if padding_cells == 0:
        return f"{n_cells} × {n_cells} = {rows * columns} cells"
    return (f"{n_cells} × {n_cells} core cells + {padding_cells} padding cells per side "
            f"= {columns} × {rows} = {rows * columns} cells")


# --------------------------------------------------------------------------
# Timing
# --------------------------------------------------------------------------
def run_steps(solver, model, steps):
    """Do `steps` time steps, starting from the natural pressure.

    Returns (seconds, final overpressure).
    """
    overpressure = np.zeros(model.shape)

    start = time.perf_counter()
    for step in range(steps):
        overpressure = solver.step(overpressure, step * solver.dt)
    seconds = time.perf_counter() - start
    return seconds, overpressure.copy()  # copy: the Numba solver reuses its arrays


def seconds_per_step(solver, model, min_seconds):
    """Time of one step [s]: the fastest of REPEATS runs that each last at least `min_seconds`."""
    steps = 10
    seconds, _ = run_steps(solver, model, steps)
    while seconds < min_seconds:
        steps = int(steps * min(100, max(2, 1.2 * min_seconds / seconds)))
        seconds, _ = run_steps(solver, model, steps)
    for _ in range(REPEATS - 1):
        seconds = min(seconds, run_steps(solver, model, steps)[0])
    return seconds / steps, steps


def relative_difference(result, reference):
    return float(np.max(np.abs(result - reference)) / np.max(np.abs(reference)))


# --------------------------------------------------------------------------
# Part 1: the real simulation
# --------------------------------------------------------------------------
def real_simulation(rows, years, padding_cells, report):
    model = aquifer_2d(201, padding_cells, stop_year=20)
    report(f"\n1) The real simulation: 2D, {describe_grid_2d(201, model, padding_cells)}, "
           f"one well (1 Mt/yr for 20 years), {years} years")
    end_time = years * YEAR
    dt_explicit = 0.9 * max_stable_time_step(model)
    dt_implicit = 0.05 * YEAR

    report(f"   {'solver':28s} {'time steps':>10s} {'run time [s]':>13s} {'max diff':>10s}")
    reference = None
    for row in rows:
        solver = row.solver(model, dt_explicit)
        run_steps(solver, model, 3)  # warm-up: compile the loop, start the threads
        start = time.perf_counter()
        pressure = run_to_end(model, solver, end_time)
        seconds = time.perf_counter() - start
        overpressure = pressure - PARAMS.initial_pressure
        if reference is None:
            reference = overpressure
        report(f"   {'explicit, ' + row.name:28s} {number_of_steps(end_time, dt_explicit):10d} {seconds:13.2f} "
               f"{relative_difference(overpressure, reference):10.1e}")

    start = time.perf_counter()
    pressure = run_to_end(model, BackwardEuler(model, dt_implicit), end_time)  # includes the LU factorisation
    seconds = time.perf_counter() - start
    report(f"   {'implicit (1 core)':28s} {number_of_steps(end_time, dt_implicit):10d} {seconds:13.2f} "
           f"{relative_difference(pressure - PARAMS.initial_pressure, reference):10.1e}")
    report("   max diff = largest difference to the first row, relative to the largest pressure rise.\n"
           "   The implicit method takes much larger steps, so it differs a little more.")


# --------------------------------------------------------------------------
# Part 2: time per step on growing grids
# --------------------------------------------------------------------------
def step_timings(rows, sizes_1d, sizes_2d, padding_cells, min_seconds, report):
    report("\n2) Time per time step")
    measurements = []
    problems = [("1D", n) for n in sizes_1d] + [("2D", n) for n in sizes_2d]

    for dimension, n in problems:
        model = aquifer_1d(n) if dimension == "1D" else aquifer_2d(n, padding_cells)
        cells = int(np.prod(model.shape))
        dt = 0.9 * max_stable_time_step(model)
        grid = f"{n} cells" if dimension == "1D" else describe_grid_2d(n, model, padding_cells)
        report(f"\n   {dimension}, {grid}")
        # first measure every solver ...
        reference = None
        timed = []
        for row in rows:
            solver = row.solver(model, dt)
            _, result = run_steps(solver, model, CHECK_STEPS)  # also the warm-up
            if reference is None:
                reference = result
            step_seconds, steps = seconds_per_step(solver, model, min_seconds)
            timed.append((row, step_seconds, steps, relative_difference(result, reference)))

        # ... then compare with NumPy and with the fastest one-core run of the compiled loop
        numpy_seconds = timed[0][1]
        one_core_seconds = min(seconds for row, seconds, _, _ in timed
                               if is_compiled_loop(row.name) and row.threads == 1)

        report(f"   {'solver':19s} {'time per step':>14s} {'cells per second':>17s} "
               f"{'vs NumPy':>9s} {'speed-up':>9s} {'max diff':>9s}")
        for row, step_seconds, steps, difference in timed:
            speedup = one_core_seconds / step_seconds
            shown = f"{speedup:8.1f}×" if is_compiled_loop(row.name) else f"{'':9s}"
            report(f"   {row.name:19s} {format_seconds(step_seconds):>14s} {cells / step_seconds / 1e6:15.0f} M "
                   f"{numpy_seconds / step_seconds:8.1f}× {shown} {difference:9.0e}")
            measurements.append({
                "dimension": dimension, "cells_per_side": n, "cells": cells, "solver": row.name,
                "threads": row.threads, "steps": steps, "seconds_per_step": step_seconds,
                "cells_per_second": cells / step_seconds, "speedup_vs_numpy": numpy_seconds / step_seconds,
                "speedup_vs_one_core": speedup, "max_relative_difference": difference,
            })
    return measurements


def format_seconds(seconds):
    if seconds < 1e-3:
        return f"{seconds * 1e6:.1f} µs"
    return f"{seconds * 1e3:.2f} ms"


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------
def processor_name():
    """Name of the processor, e.g. "Apple M3" (best effort)."""
    try:
        if platform.system() == "Darwin":
            command = ["sysctl", "-n", "machdep.cpu.brand_string"]
            return subprocess.run(command, capture_output=True, text=True).stdout.strip()
        with open("/proc/cpuinfo") as file:
            for line in file:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


def describe_machine(report):
    # Numba only knows how it runs threads after a parallel function has run once
    empty = np.zeros(4)
    explicit_step_1d_parallel(empty, empty.copy(), np.zeros(3), empty, np.ones(4), empty, 1.0)

    report(f"processor    : {processor_name()}, {os.cpu_count()} cores "
           f"({numba.config.NUMBA_NUM_THREADS} usable by this program)")
    report(f"software     : Python {platform.python_version()}, NumPy {np.__version__}, "
           f"Numba {numba.__version__} (threads: {numba.threading_layer()})")


def save_csv(measurements, path):
    with open(path, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(measurements[0]))
        writer.writeheader()
        writer.writerows(measurements)


def save_figure(measurements, path, title):
    """Left: time per step against grid size. Right: speed-up against the number of cores."""
    in_2d = [m for m in measurements if m["dimension"] == "2D"]
    fig, (ax_time, ax_speedup) = plt.subplots(1, 2, figsize=(12, 4.8))

    for solver in dict.fromkeys(m["solver"] for m in in_2d):  # keeps the order, no duplicates
        points = [m for m in in_2d if m["solver"] == solver]
        ax_time.loglog([m["cells"] for m in points], [m["seconds_per_step"] * 1e3 for m in points], "o-", label=solver)
    ax_time.set_xlabel("number of cells (2D grid)")
    ax_time.set_ylabel("time per time step [ms]")
    ax_time.set_title("time per step (lower is better)")
    ax_time.grid(True, which="both", alpha=0.3)
    ax_time.legend(fontsize=8)

    most_threads = 1
    for n in dict.fromkeys(m["cells_per_side"] for m in in_2d):
        points = [m for m in in_2d if m["cells_per_side"] == n and m["solver"].startswith("parallel")]
        threads = [m["threads"] for m in points]
        ax_speedup.plot(threads, [m["speedup_vs_one_core"] for m in points], "o-", label=f"{n} × {n} cells")
        most_threads = max(most_threads, *threads)
    ax_speedup.plot([1, most_threads], [1, most_threads], "k--", label="ideal")
    ax_speedup.set_xlabel("number of cores")
    ax_speedup.set_ylabel("speed-up compared with the fastest one-core run")
    ax_speedup.set_title("speed-up of the parallel loop (higher is better)")
    ax_speedup.grid(True, alpha=0.3)
    ax_speedup.legend(fontsize=8)

    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--quick", action="store_true", help="small grids and short runs: a test, not a measurement")
    parser.add_argument("--label", default="laptop", help="name used in the output files (default: laptop)")
    parser.add_argument("--sizes", type=int, nargs="+", default=SIZES_2D, help="2D grid sizes (core cells per side)")
    parser.add_argument("--padding", type=int, default=PADDING_CELLS,
                        help=f"2D: padding cells per side (default: {PADDING_CELLS}, as in run_2d.py; 0 = none)")
    parser.add_argument("--threads", type=int, nargs="+", default=default_thread_counts(),
                        help="numbers of cores for the parallel solver")
    return parser.parse_args()


def main():
    args = parse_arguments()
    RESULTS.mkdir(exist_ok=True)
    lines = []

    def report(line):
        print(line, flush=True)
        lines.append(line)

    sizes_1d, sizes_2d, years, min_seconds = SIZES_1D, args.sizes, 30, MIN_SECONDS
    if args.quick:
        sizes_1d, sizes_2d, years, min_seconds = [251], [51, 101], 1, 0.02

    describe_machine(report)
    rows = candidates(args.threads)

    real_simulation(rows, years, args.padding, report)
    measurements = step_timings(rows, sizes_1d, sizes_2d, args.padding, min_seconds, report)

    base = RESULTS / f"benchmark_{args.label}"
    save_csv(measurements, base.with_suffix(".csv"))
    save_figure(measurements, base.with_suffix(".png"), f"explicit Euler step, sequential vs. parallel ({args.label})")
    base.with_suffix(".txt").write_text("\n".join(lines) + "\n")
    print(f"\nsaved {base}.txt, .csv and .png")


if __name__ == "__main__":
    main()
