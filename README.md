# Project 1 – Underground storage of CO₂

When CO₂ is pumped into a deep saline aquifer, the pores are already full of
brine, so the pressure rises around the well and spreads outwards. If it gets
too high anywhere, the caprock can fracture. This code simulates that pressure,
for one well in radial 1D and for several wells in 2D (map view), and shows it as
a live animation. The safety check uses the pressure **inside the borehole**,
the highest pressure the rock sees.

It solves the equation from the project slides,

```
φ c_t ∂p/∂t = ∇·( k/μ ∇p ) + q
```

with the finite-volume method and three time-stepping schemes (explicit Euler,
backward Euler, Crank–Nicolson). This is the **sequential (single-core)**
version; the parallel version will be compared against it.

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
NumPy, SciPy, Matplotlib, Pillow and pytest into it.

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
| `python run_1d.py` | opens the radial 1D window (one well, our toy model) |
| `python run_2d.py` | opens the 2D window |
| `python run_2d.py --scenario channel` | opens the 2D window with another starting scenario |
| `python run_2d.py --save results/2d.gif` | no window: writes an animation file (`.gif` or `.mp4`) |
| `python run_1d.py --boundary closed --radius 10` | radial: a sealed round compartment of radius 10 km |
| `python run_1d.py --help` | lists all options |
| `python validate.py` | compares with exact solutions, saves figures to `results/` (about a minute) |
| `python phase3.py` | phase 3: maximum safe injection rates, saves figures to `results/` (about 5 minutes) |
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
| injection rate, injection time, permeability, porosity (radial: also outer radius) | sliders; the simulation restarts with the new value |
| scenario, boundary, method | radio buttons; the simulation restarts |
| map shows (2D) | pressure rise on a log scale, pressure on a linear scale, or the rock permeability |

Command-line options only set the starting values, e.g.
`run_2d.py --scenario channel` or `run_1d.py --boundary closed --radius 10`.
Add `--save results/name.gif` (or `.mp4`) to write an animation file instead of
opening the window. Fixed settings (grid size, area, simulated years) are at the
top of each run script.

| scenario | what you see |
|---|---|
| radial, open | one well; the aquifer extends 300 km (log-scale axis, the borehole is the red dot) |
| radial, closed | one well in a sealed round compartment (choose the radius) |
| 2D single | one well, 50 km × 50 km area shown (the model's edge is ~230 km away) |
| 2D fault | a sealing fault 2 km from the well |
| 2D channel | the well sits between two parallel faults (4 km apart) |
| 2D heterogeneous | rock whose permeability varies randomly |
| 2D multi-well | four wells 4 km apart: their pressures add up |

Peak pressures with the defaults (1 Mt/yr per well for 20 years, safety limit 22.95 MPa),
**inside the borehole** (the "old" column is the first version: grid-cell average, model edge 25 km from the well):

| case | old | now | safe? |
|---|---|---|---|
| radial, open (300 km) | – | 20.13 MPa | yes |
| radial, closed compartment r = 20 km / 10 km | – | 20.77 / 23.92 MPa | yes / **no** |
| 2D single | 17.75 | 20.13 MPa | yes |
| 2D fault (2 km from the well) | 18.43 | 20.85 MPa | yes |
| 2D channel (4 km wide, 50 km long) | 23.46 | 26.17 MPa | **no** |
| 2D heterogeneous | 16.71 | 17.52 MPa | yes |
| 2D multi-well (4 wells, 4 km apart) | 19.71 | 22.46 MPa | yes, but only 0.5 MPa below the limit |

Same injection rate, very different outcomes: whether the pressure can escape
(open or sealed boundaries, faults) decides whether the injection is safe. The
borehole pressure is about 2.3 MPa above the cell value (less where the rock at
the well is more permeable), so the margins are much smaller than the cell
values suggested. (The 1D strip is no longer used for safety results: its
pressure depends on the assumed strip width.)

## Project structure

```
co2sim/                 the simulation library
  parameters.py         rock, fluid and safety-limit values (all physical numbers live here)
  wells.py              wells: the source term q
  finite_volume.py      shared building blocks: transmissibility, harmonic mean, flow matrix
  model_1d.py           the aquifer as a straight row of cells (validation only)
  model_radial.py       one well in the centre, rings of cells around it (the 1D toy model)
  model_2d.py           the aquifer as a grid of cells (map view), with growing padding cells
  wellbore.py           pressure inside the borehole (Peaceman correction)
  injectivity.py        phase 3: maximum safe rate (one run + linear scaling)
  permeability.py       faults and heterogeneous rock
  solvers.py            time stepping: explicit Euler, backward Euler, Crank–Nicolson
  analytical.py         exact solutions (1D line source, Theis) for validation
  plots.py              draws the 1D and 2D pictures
  interactive.py        the interactive window (play, pause, replay, speed, parameters)
  animation.py          saves an animation file (.gif / .mp4)
  summary.py            prints the key numbers before a run
run_1d.py, run_2d.py    start the window or save an animation (fixed settings at the top)
validate.py             accuracy and convergence checks, saves figures to results/
phase3.py               phase 3 study: safe rates per scenario, vs. time, vs. spacing, Monte Carlo
tests/                  automatic tests (pytest)
notes/parameters.md     every parameter: value used, literature range, source
notes/derivation.md     step-by-step derivation from the pressure equation to the code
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
In 2D, 20 padding cells per side (each 1.3 × wider than the previous one) move
the edge ~230 km from the well; they are not plotted, and they always contain
ordinary rock (faults end where the map shows them).

**Borehole pressure.** A grid cell is 250 m wide, a borehole 0.2 m. The cell
stores an average, so the pressure in the borehole is higher:
`Δp_well = Δp_cell + Q μ / (2π k H) · ln(r_eq / r_well)` with `r_eq ≈ 0.2 dx`
(Peaceman). The safety check (`model.highest_pressure`) uses this value. In the
radial model the first ring starts at the borehole wall, so it is (almost) direct.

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
| limit | 90 % of fracture pressure (17 kPa/m × 1500 m); our assumption: the EU CCS Directive leaves the limit to each storage permit | 22.95 MPa |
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

## Sequential performance (baseline for the parallel comparison)

2D default grid (201 × 201 cells), 30 simulated years, one core:

| method | time steps | run time |
|---|---|---|
| explicit Euler | 100 663 | ≈ 16 s |
| backward Euler | 600 | ≈ 1.1 s |
| Crank–Nicolson | 600 | ≈ 1.2 s |

(measured on the development laptop; run `validate.py` for the 1D numbers)

## Assumptions and limitations

* One fluid (single phase): we model the pressure, not where the CO₂ plume is.
* Constant rock and fluid properties in time, horizontal aquifer of constant thickness, no gravity.
* The value in a well's cell is the average over the cell, not the pressure
  inside the borehole (which is higher; see the Peaceman well model).
* The 1D model is Cartesian (a strip). A radial 1D model would match a single well more closely.
| radial model vs. Theis, 1 / 5 / 20 years (rock 10 m–50 km) | relative error 4e-4 / 9e-5 / 3e-5 |
| radial model, borehole pressure vs. Theis at r = 0.1 m | 19.587 vs. 19.588, 20.134 vs. 20.135 MPa |
| 2D single well, 20 years, rise in the well cell | old 50 km domain 2.297, with padding 2.420, Theis 2.421 MPa |
| 2D borehole pressure, dx = 980 / 495 / 249 / 125 m | 19.712 MPa on every grid (Theis 19.714); the cell value drifts 16.95 → 17.70 |

`results/well_pressure.png` shows the radial model against Theis and the grid
independence of the borehole pressure.

## Phase 3: maximum safe injection rate (`phase3.py`)

The model is linear, so **one** simulation at 1 Mt/yr per well gives the highest
pressure rise Δp₁ (inside the wells), and the maximum safe rate follows by scaling:
`rate_max = 1 Mt/yr × 7.5 MPa / Δp₁` (`co2sim/injectivity.py`). Check: re-running the
single well at its safe rate, 1.601 Mt/yr, gives a peak of exactly 22.9500 MPa.

**A. Per scenario** (all wells at the same constant rate for 20 years):

| scenario | rise at 1 Mt/yr | safe rate per well | all wells | stored in 20 years |
|---|---|---|---|---|
| single | 4.68 MPa | 1.60 Mt/yr | 1.60 Mt/yr | 32 Mt |
| fault 2 km away | 5.40 MPa | 1.39 Mt/yr | 1.39 Mt/yr | 28 Mt |
| channel 4 km wide | 10.72 MPa | 0.70 Mt/yr | 0.70 Mt/yr | 14 Mt |
| heterogeneous (one random field) | 2.07 MPa | 3.61 Mt/yr | 3.61 Mt/yr | 72 Mt |
| four wells, 4 km apart | 7.02 MPa | 1.07 Mt/yr | 4.28 Mt/yr | 86 Mt |

**B. Injection time, open vs. closed** (one well, radial model): safe rate / total stored

| case | 5 yr | 10 yr | 20 yr | 40 yr | capacity bound |
|---|---|---|---|---|---|
| open aquifer | 1.69 / 8 Mt | 1.65 / 16 Mt | 1.60 / 32 Mt | 1.56 / 62 Mt | – |
| closed, r = 20 km | 1.68 / 8 Mt | 1.58 / 16 Mt | 1.41 / 28 Mt | 1.16 / 46 Mt | 132 Mt |
| closed, r = 10 km | 1.48 / 7 Mt | 1.21 / 12 Mt | 0.88 / 18 Mt | 0.58 / 23 Mt | 33 Mt |
| closed, r = 5 km | 0.91 / 5 Mt | 0.59 / 6 Mt | 0.34 / 7 Mt | 0.19 / 7 Mt | 8 Mt |

In an open aquifer the safe rate falls only slowly (the pressure grows like log t), so
the total stored keeps growing almost linearly. A sealed compartment fills up: the
total approaches its capacity bound φ·c_t·V·Δp_allowed (the whole compartment raised by
the allowed rise), however slowly we inject.

**C. Well spacing** (four wells on a square, 20 years, open aquifer): one well alone 1.60 Mt/yr.

| spacing | 1 km | 2 km | 4 km | 8 km | 12 km | 16 km | 20 km |
|---|---|---|---|---|---|---|---|
| all four wells [Mt/yr] | 3.52 | 3.86 | 4.28 | 4.78 | 5.13 | 5.39 | 5.60 |
| vs. 4 independent wells | 55 % | 60 % | 67 % | 75 % | 80 % | 84 % | 87 % |

Pressure interference costs a lot: even 20 km apart the four wells only reach 87 %
of four isolated wells. (The EU CCS Directive requires that storage sites sharing a
hydraulic unit can meet its requirements simultaneously; this is that effect.)

**D. Uncertain rock (Monte Carlo):** the same well in 40 equally plausible random
permeability fields. The safe rate ranges from **0.21 to 5.34 Mt/yr** (median 1.78);
the rate that is safe in **90 % of the fields is 0.57 Mt/yr**. The permeability right
at the well decides most of it. So the single "heterogeneous" number in A is just
one lucky draw (the well sits in 321 mD rock, four times the median). The 40 runs take
~230 s on one core, each one independent: this is the natural workload for the
parallel version (phase 4).

## Changes after the progress review

| issue | fix | where |
|---|---|---|
| The safety check used the 250 m cell average, which also rose whenever the grid was refined | pressure inside the borehole (Peaceman correction); the check, titles and history lines use it | `wellbore.py`, `model.well_pressures`, `model.highest_pressure`, `plots.py` |
| The 1D strip's peak depended on the arbitrary strip width (1 / 5 / 20 km → 42 / 21 / 17 MPa) | new radial 1D model, now behind `run_1d.py`; the strip stays for validation | `model_radial.py`, `run_1d.py` |
| Open edges 25 km from the well made the 20-year rise ~5 % too low | 20 growing padding cells per side (edge ~230 km away), only the 50 km area is plotted; validation extended to 20 years | `model_2d.py`, `run_2d.py`, `validate.py` 5–7 |
| Implicit solvers switched a well off one time step early (~0.25 % of the volume) | injection averaged over each step: exact volume for any switch-on/off time | `Well.average_volume_rate`, `solvers.py` |
| Safety factor cited only the US EPA rule | 90 % is now documented as our assumption; EU CCS Directive 2009/31/EC leaves the limit to each storage permit | `parameters.py`, notes |

Tests: 17 → 36 (`tests/test_fixes.py`), all passing. Results 1–4 of `validate.py` are unchanged.
Phase 3 added `co2sim/injectivity.py`, `phase3.py` and 7 more tests (`tests/test_injectivity.py`): 43 in total.
