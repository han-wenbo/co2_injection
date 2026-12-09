# Project 1 – Underground storage of CO₂

When CO₂ is pumped into a deep saline aquifer, the pores are already full of
brine, so the pressure rises around the well and spreads outwards. If it gets
too high anywhere, the caprock can fracture. This code simulates that pressure,
in 1D and in 2D (map view), and shows it as a live animation.

It solves the equation from the project slides,

```
φ c_t ∂p/∂t = ∇·( k/μ ∇p ) + q
```

with the finite-volume method and three time-stepping schemes (explicit Euler,
backward Euler, Crank–Nicolson). The explicit scheme also exists in a
**parallel (multi-core)** version; `benchmark.py` compares it with the
sequential one (see [Sequential vs. parallel](#sequential-vs-parallel)).

## How to run

### 1. Requirements

Python 3.10 or newer (developed with 3.12). Check your version with

```bash
python3 --version
```

### 2. Download the code

```bash
git clone git@github.com:han-wenbo/co2_injection.git
cd co2_injection
```

### 3. Install the packages (only the first time)

This creates a private Python environment in the folder `.venv` and installs
NumPy, SciPy, Matplotlib, Pillow, pytest and Numba into it.

macOS / Linux:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Windows (PowerShell):

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

Every time you open a **new terminal**, activate the environment again
(`source .venv/bin/activate` on macOS / Linux, `.venv\Scripts\Activate.ps1` on
Windows). Your prompt then starts with `(.venv)`.

### 4. Run

| command | what happens |
|---|---|
| `python run_1d.py` | opens the 1D window |
| `python run_2d.py` | opens the 2D window |
| `python run_2d.py --scenario channel` | opens the 2D window with another starting scenario |
| `python run_2d.py --save results/2d.gif` | no window: writes an animation file (`.gif` or `.mp4`) |
| `python run_1d.py --help` | lists all options |
| `python validate.py` | compares with exact solutions, saves figures to `results/` |
| `python benchmark.py` | times the sequential and the parallel solver, saves a table and a figure to `results/` (a few minutes) |
| `python -m pytest` | runs the automatic tests (takes about a second) |

The window opens **paused at year 0: press Play**. The terminal prints the key
numbers of the simulation (grid, time step, pressure limit) every time it
starts or restarts.

### The interactive window

| control | what it does |
|---|---|
| Play / Pause | start or stop the animation; at the end, Play replays it |
| Restart | back to year 0 |
| year slider | drag to jump to any moment (computed years are kept in memory, so going back is instant) |
| speed slider | 0.1 to 10 simulated years per second |
| injection rate, injection time, permeability, porosity | sliders; the simulation restarts with the new value |
| scenario / fault, boundary, method | radio buttons; the simulation restarts |
| map shows (2D) | pressure rise on a log scale, pressure on a linear scale, or the rock permeability |

Command-line options only set the starting values, e.g.
`run_2d.py --scenario channel` or `run_1d.py --boundary closed --fault`.
Add `--save results/name.gif` (or `.mp4`) to write an animation file instead of
opening the window. Fixed settings (grid size, area, simulated years) are at the
top of each run script.

| scenario | what you see |
|---|---|
| 1D, no fault | one well in a 50 km long aquifer strip |
| 1D, closed boundary | both ends sealed: the pressure has nowhere to go |
| 1D, sealing fault | a fault 5 km from the well traps the pressure on one side |
| 2D single | one well, 50 km × 50 km area |
| 2D fault | a sealing fault 2 km from the well |
| 2D channel | the well sits between two parallel faults (4 km apart) |
| 2D heterogeneous | rock whose permeability varies randomly |
| 2D multi-well | four wells 4 km apart: their pressures add up |

Peak pressures with the defaults (1 Mt/yr per well for 20 years, safety limit 22.95 MPa):

| case | peak pressure | safe? |
|---|---|---|
| 1D open / closed / fault | 20.8 / 23.0 / 25.0 MPa | yes / **no** (just above) / **no** |
| 2D single / fault / channel | 17.8 / 18.4 / 23.5 MPa | yes / yes / **no** |
| 2D heterogeneous / multi-well | 16.7 / 19.7 MPa | yes / yes |

Same injection rate, very different outcomes: whether the pressure can escape
(open or sealed boundaries, faults) decides whether the injection is safe.

## Project structure

```
co2sim/                 the simulation library
  parameters.py         rock, fluid and safety-limit values (all physical numbers live here)
  wells.py              wells: the source term q
  finite_volume.py      shared building blocks: transmissibility, harmonic mean, flow matrix
  model_1d.py           the aquifer as a row of cells
  model_2d.py           the aquifer as a grid of cells (map view)
  permeability.py       faults and heterogeneous rock
  solvers.py            time stepping: explicit Euler, backward Euler, Crank–Nicolson
  parallel.py           the explicit Euler step as a loop over the cells, on one or on several cores (Numba)
  analytical.py         exact solutions (1D line source, Theis) for validation
  plots.py              draws the 1D and 2D pictures
  interactive.py        the interactive window (play, pause, replay, speed, parameters)
  animation.py          saves an animation file (.gif / .mp4)
  summary.py            prints the key numbers before a run
run_1d.py, run_2d.py    start the window or save an animation (fixed settings at the top)
validate.py             accuracy and convergence checks, saves figures to results/
benchmark.py            sequential vs. parallel: run times, saves a table and a figure to results/
hpc/iris_cpu.sh         job script that runs the benchmark on a 28-core node of the iris cluster
tests/                  automatic tests (pytest)
notes/parameters.md     every parameter: value used, literature range, source
notes/derivation.md     step-by-step derivation from the pressure equation to the code
notes/presentation_guide.md  everything for the talk: equations, parameters, solvers, safe-injection study, 1D vs. 2D
notes/safety_limit_*.png  slides: how the safety limit (red line) is derived and checked
```

## How the code works

**Finite volumes.** The aquifer is cut into cells. Each cell stores its
*overpressure* Δp = p − p0 (pressure above the natural pressure). Between two
neighbouring cells fluid flows from high to low pressure (Darcy's law):

```
flow from cell a to cell b = T_ab · (Δp_a − Δp_b)        T = (k/μ) · face area / distance
```

The face permeability is the harmonic mean of the two cells, so a thin
almost-impermeable fault blocks the flow. Each cell then obeys

```
storage · dΔp/dt = net_inflow(Δp) + source(t)        storage = φ · c_t · cell volume
```

| equation term | code |
|---|---|
| φ c_t ∂p/∂t | `model.storage` × rate of change of Δp |
| ∂/∂x( k/μ ∂p/∂x ) | `model.net_inflow(Δp)` (or `-model.flow_matrix() @ Δp`) |
| q | `model.source(t)` from the wells |

**Time stepping** (`solvers.py`):

* *explicit Euler*: `Δp_new = Δp + dt · (net_inflow + source) / storage`. One line, but
  only stable if `dt ≤ storage / (sum of face transmissibilities)` for every cell
  (`dx²/2D` in 1D, `dx²/4D` in 2D).
* *backward Euler* and *Crank–Nicolson*: solve `(S/dt + θL) Δp_new = (S/dt − (1−θ)L) Δp_old + q`
  (θ = 1 or ½) with a sparse LU factorisation that is computed once and reused.
  Stable for any `dt`.

**Boundaries.** `open`: the aquifer continues beyond the model edge, where the
pressure stays at p0. `closed`: no flow through the edge (a sealed compartment).

## Default parameters

Typical values for a deep sandstone aquifer, not one specific site (see `parameters.py`).
[notes/parameters.md](notes/parameters.md) lists, for every value, the literature range and
the source (USGS report SIR 2011–5083 given in the lecture, Zhou et al. 2008, Zhou & Birkholzer 2011).

| symbol | meaning | value |
|---|---|---|
| φ | porosity | 0.20 |
| k | permeability | 100 mD ≈ 1e-13 m² |
| H | aquifer thickness | 100 m |
| μ | brine viscosity | 0.5 mPa·s |
| c_t | total compressibility (rock + brine) | 1e-9 1/Pa |
| p0 | natural pressure at 1500 m depth | 15.45 MPa |
| limit | 90 % of fracture pressure (17 kPa/m × 1500 m) | 22.95 MPa |
| D = k/(φμc_t) | pressure diffusivity | ≈ 1 m²/s (pressure footprint √(8Dt) ≈ 16 km after a year, 70 km after 20 years) |
| injection | per well, CO₂ density 700 kg/m³ | 1 Mt/yr ≈ 0.045 m³/s |

## Validation (`validate.py`)

| check | result |
|---|---|
| 1D well vs. exact solution (1, 5, 10 years) | relative error 1e-3 … 1e-4 |
| 2D well vs. Theis solution, 1–15 km from the well | relative error ≈ 1e-3 |
| refine the grid (dx 800 → 50 m) | error ∝ dx², observed order 2.00 |
| refine the time step, backward Euler | error ∝ dt, observed order 1.00 |
| refine the time step, Crank–Nicolson | error ∝ dt², observed order 2.00 |

Crank–Nicolson is the most accurate per step, but it can oscillate near the
well when `dt ≫ dx²/D`, because the well is switched on suddenly. The run
scripts therefore use backward Euler by default.

## Sequential vs. parallel

**What runs in parallel.** In one explicit Euler step every cell only *reads*
old pressures and only *writes* its own new value. Within a step the cells do
not depend on each other, so several cores can update different rows of cells
at the same time and get exactly the same result. The time steps themselves
stay sequential (step n+1 needs step n). The implicit methods are not
parallelised: they solve one linear system for all cells together.

`co2sim/parallel.py` writes the step as a loop over the cells and lets
[Numba](https://numba.pydata.org) compile it twice from the same function: once
for one core and once with `prange`, which shares the rows between the cores.

```python
for j in prange(ny):          # the cores share the rows
    for i in range(nx):
        ...                   # read old[...] of the four neighbours
        new[j, i] = p + dt * (inflow + source[j, i]) / storage[j, i]
```

**How to reproduce.** `python benchmark.py` on a laptop. On the iris cluster,
copy the project there and run `mkdir -p logs; sbatch hpc/iris_cpu.sh` in the
project folder (one full node, 28 cores, about 6 minutes).
Tables, CSV files and figures are saved as `results/benchmark_<label>.*`.

| | laptop | iris node |
|---|---|---|
| processor | Apple M3: 4 fast + 4 slow cores | 2 × Intel Xeon Gold 6132: 28 cores |
| threads run by | Numba workqueue | OpenMP |

### The real simulation

2D default grid (201 × 201 cells), 30 simulated years. Run time in seconds:

| solver | cores | laptop | iris node |
|---|---|---|---|
| explicit, NumPy (the original solver) | 1 | 16.9 | 38.0 |
| explicit, compiled loop | 1 | 6.6 | 15.5 |
| explicit, parallel loop | 1 | 9.3 | 9.3 |
| | 2 | 6.1 | 4.0 |
| | 4 | 5.1 | 2.1 |
| | 8 | 6.0 | 1.7 |
| | 16 | – | 1.6 |
| | 28 | – | 2.2 |
| implicit (backward Euler) | 1 | 1.3 | 3.9 |

The explicit runs take 100 663 time steps, the implicit run 600. All explicit
solvers give the same pressures (largest relative difference 5e-14).

### Speed-up of one time step

Speed-up compared with the fastest run of the compiled loop on **one** core,
so it only shows what the extra cores are worth.

iris node:

| 2D grid | 2 cores | 4 | 8 | 16 | 28 |
|---|---|---|---|---|---|
| 201 × 201 | 2.5 | 4.5 | 6.0 | 5.9 | 4.3 |
| 401 × 401 | 2.0 | 3.6 | 8.4 | 13.5 | 14.0 |
| 801 × 801 | 1.9 | 3.8 | 8.4 | 16.0 | 22.1 |
| 1601 × 1601 | 1.9 | 2.7 | 4.1 | 4.2 | 4.7 |
| 3201 × 3201 | 1.9 | 2.4 | 3.6 | 5.3 | 5.3 |

laptop:

| 2D grid | 2 cores | 4 | 8 |
|---|---|---|---|
| 201 × 201 | 1.1 | 1.3 | 1.1 |
| 401 × 401 | 1.7 | 2.6 | 2.4 |
| 801 × 801 | 1.8 | 2.2 | 2.6 |
| 1601 × 1601 | 1.8 | 2.1 | 2.4 |
| 3201 × 3201 | 1.7 | 2.0 | 2.2 |

1D, time of one step:

| 1D grid | machine | one core | parallel |
|---|---|---|---|
| 251 cells (grid of `run_1d.py`) | laptop | 0.9 µs | 25 µs (1 core) … 41 µs (8 cores): **slower** |
| | iris node | 2.0 µs | 5 µs (1 core) … 17 µs (28 cores): **slower** |
| 1 000 001 cells (speed test only) | laptop | 1.14 ms | 0.62 ms on 8 cores: 1.8× |
| | iris node | 2.35 ms | 0.36 ms on 28 cores: 6.5× |

![time per step and speed-up on the iris node](results/benchmark_iris.png)

### What the numbers say

* **Same result.** The parallel solver gives the same pressures as the
  sequential one; `tests/test_parallel.py` checks this.
* **Small problems do not get faster.** Starting the threads costs a fixed
  time for every step (about 25 µs on the laptop, 5 µs on iris). With 251 cells
  the whole step takes 1–2 µs, so the parallel version is slower.
* **Medium grids scale best.** 801 × 801 cells: 22× on 28 cores.
* **Large grids stop at about 5×** on iris and 2–2.5× on the laptop. The
  likely reason: every cell update reads seven arrays and writes one, and all
  cores share the same connection to the memory. Once the arrays no longer fit
  into the processor's caches, moving the data is the bottleneck, not computing.
* **Sometimes slightly more than the number of cores** (for example 2.5× on
  2 cores). The likely reason: every core brings its own cache, so with more
  cores a larger part of the data fits into the caches.
* **The method matters as much as the cores.** On the laptop the implicit
  method on one core (1.3 s) beats the best explicit run (5.1 s on 4 cores).
  On the iris node the explicit method on 16 cores (1.6 s) is faster than the
  implicit method on one core (3.9 s).
* **Compiling the loop already helps on one core**: 2.4–5.5× faster than the
  NumPy version in 2D.

The laptop has four fast and four slow cores and was not completely idle
during the measurement, so its numbers vary more from run to run than those
of the cluster node.

## Assumptions and limitations

* One fluid (single phase): we model the pressure, not where the CO₂ plume is.
* Constant rock and fluid properties in time, horizontal aquifer of constant thickness, no gravity.
* The value in a well's cell is the average over the cell, not the pressure
  inside the borehole (which is higher; see the Peaceman well model).
* The 1D model is Cartesian (a strip). A radial 1D model would match a single well more closely.
