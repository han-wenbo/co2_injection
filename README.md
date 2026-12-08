# fixes, safe-injection study and uncertainty study

This branch starts from `main` at commit `72d3df4` (the sequential 1D/2D simulator
with the interactive viewer).

## Status

| | slides said | now |
|---|---|---|
| Phase 2: realistic 2D model | needs fixes | **fixed** (section 1) |
| Phase 3: safe-injection study | not started | **done** (section 2) |
| Uncertain rock (extension of phase 3) | – | **done** (section 3) |
| Phase 4: sequential vs. parallel | baseline done | open: the only remaining phase |

Work packages on the "proposed split" slide: **A** (well correction, radial 1D model)
and **B** (safe-injection study) are done on this branch; **C** (parallelisation and
benchmarks) is open.

## Main results in five lines

1. The pressure that matters is the one **inside the borehole**, about 2.3 MPa above the
   250 m grid-cell value the first version checked. All safety margins shrink accordingly.
2. One well in uniform rock can safely inject **1.60 Mt CO₂/yr** for 20 years; a well in a
   4 km channel between two faults only **0.70 Mt/yr**.
3. Four wells interfere: even 20 km apart they reach only **87 %** of four isolated wells.
4. With realistic uncertainty about the rock, the rate that is safe in 95 % of
   plausible geologies is **0.37 Mt/yr**, and injecting the uniform-rock rate would
   exceed the limit in **53 %** of them.
5. Measuring the permeability at the well (a well test) shrinks that uncertainty from
   a factor **8.0** to a factor **1.18**.

## How to run (on this branch)

Install as in `README.md` (sections 1–3), then:

| command | what happens |
|---|---|
| `python run_1d.py` | **radial** 1D window: one well in the centre (log-scale axis; the red dot is the pressure inside the borehole) |
| `python run_1d.py --boundary closed --radius 10` | radial: a sealed round compartment of radius 10 km |
| `python run_2d.py` | 2D window (unchanged controls; the safety check now uses the borehole pressure) |
| `python validate.py` | checks 1–4 as on `main`, plus new checks 5–7 (about a minute) |
| `python phase3.py` | phase 3 study, figures `results/phase3_*.png` (about 3 minutes) |
| `python uncertainty_study.py` | uncertainty study, figures `results/uncertainty_*.png` (seconds: the 1000 simulations are cached in `results/monte_carlo/`; ~20 min if the cache is deleted) |
| `python -m pytest` | 49 tests (17 on `main`), about a second |

`run_1d.py --fault` no longer exists: the straight 1D strip is kept only for validation
(see fix 2).

---

## 1. Fixes before trusting the numbers

A review of `main` found three issues that change the safety results, plus one small bug.

| issue on `main` | fix | where |
|---|---|---|
| **Well pressure.** The safety check used the average pressure of the 250 m grid cell, not the pressure in the 0.2 m borehole. The cell value also rose whenever the grid was refined, so the "peak pressure" depended on the grid. | Peaceman correction: `Δp_well = Δp_cell + Q μ / (2π k H) · ln(r_eq / r_well)` with `r_eq ≈ 0.2 dx`. The check, the window titles and the history line all use it. | `co2sim/wellbore.py`, `model.well_pressures()`, `model.highest_pressure()`, `plots.py` |
| **1D strip width.** The straight 1D model's pressure depends on the assumed strip width: 1 / 5 / 20 km give 42 / 21 / 17 MPa for the same injection. | New **radial** 1D model: rings from the borehole wall (0.1 m) to 300 km, log-spaced. Now behind `run_1d.py`; the strip stays for validation only. | `co2sim/model_radial.py`, `run_1d.py` |
| **Domain size.** Open edges 25 km from the well let the pressure escape too easily: the 20-year rise came out ~5 % too low (2.30 instead of 2.42 MPa). | 20 padding cells per side, each 1.3× wider than the last, push the edge ~230 km away (+50 % cells). Only the 50 km area is plotted. Padding cells contain ordinary rock. | `co2sim/model_2d.py`, `run_2d.py` |
| **Minor:** the implicit solvers switched a well off one time step early (~0.25 % of the injected volume). | Injection is averaged over each time step, so the volume is exact for any switch-on/off time. | `Well.average_volume_rate()`, `solvers.py` |
| Safety factor cited only the US EPA rule. | 90 % is documented as **our assumption**: the EU CCS Directive 2009/31/EC (Art. 9) leaves the pressure limit to each storage permit. | `parameters.py`, notes |

**Effect on the results** (1 Mt/yr per well for 20 years, limit 22.95 MPa):

| case | `main` (cell value) | this branch (in the borehole) | safe? |
|---|---|---|---|
| radial, open | – | 20.13 MPa | yes |
| radial, closed compartment r = 20 / 10 km | – | 20.77 / 23.92 MPa | yes / **no** |
| 2D single well | 17.75 | 20.13 MPa | yes |
| 2D fault 2 km away | 18.43 | 20.85 MPa | yes |
| 2D channel 4 km wide | 23.46 | 26.17 MPa | **no** |
| 2D heterogeneous (one random field) | 16.71 | 17.52 MPa | yes |
| 2D four wells, 4 km apart | 19.71 | 22.46 MPa | yes, only 0.5 MPa below the limit |

**Checks** (new in `validate.py`):

| check | result |
|---|---|
| 5. radial model vs. Theis, 1 / 5 / 20 years, rock 10 m–50 km | relative error 4·10⁻⁴ / 9·10⁻⁵ / 3·10⁻⁵ |
| 5. radial model, borehole pressure vs. Theis at r = 0.1 m | 19.587 vs. 19.588 MPa (1 yr), 20.134 vs. 20.135 MPa (20 yr) |
| 6. 2D single well, 20 years, rise in the well cell | `main`'s domain 2.297, with padding 2.420, Theis 2.421 MPa |
| 7. 2D borehole pressure on grids dx = 980 / 495 / 249 / 125 m | 19.712 MPa on every grid (Theis 19.714); the cell value drifts 16.95 → 17.70 |

Checks 1–4 of `main` give identical results.

![Radial model vs. Theis, and grid independence of the borehole pressure](results/well_pressure.png)

A side result for the HPC part: on the radial grid the innermost rings are millimetres
thin, so explicit Euler would need time steps of about 10⁻⁵ s (about 10¹⁴ steps for
40 years). Implicit time stepping is not optional here.

---

## 2. Phase 3: maximum safe injection rate (`phase3.py`)

**Method.** The pressure equation is linear, so if every well injects α times more, the
pressure rise is α times higher everywhere, including inside the boreholes. One
simulation at 1 Mt/yr per well gives the highest rise Δp₁, and

    rate_max = 1 Mt/yr × Δp_allowed / Δp₁,     Δp_allowed = 22.95 − 15.45 = 7.5 MPa

While the wells inject at a constant rate the pressure only rises, so the same run gives
the safe rate for every injection duration up to its end. Check: re-running the single
well at its computed safe rate (1.601 Mt/yr) gives a peak of exactly 22.9500 MPa.
Code: `co2sim/injectivity.py`.

**A. Safe rate per scenario** (constant rate, 20 years):

| scenario | rise at 1 Mt/yr | safe rate per well | all wells | stored in 20 yr |
|---|---|---|---|---|
| single well | 4.68 MPa | 1.60 Mt/yr | 1.60 Mt/yr | 32 Mt |
| fault 2 km away | 5.40 MPa | 1.39 Mt/yr | 1.39 Mt/yr | 28 Mt |
| channel 4 km wide | 10.72 MPa | 0.70 Mt/yr | 0.70 Mt/yr | 14 Mt |
| heterogeneous (one random field) | 2.07 MPa | 3.61 Mt/yr | 3.61 Mt/yr | 72 Mt |
| four wells, 4 km apart | 7.02 MPa | 1.07 Mt/yr | 4.28 Mt/yr | 86 Mt |

The heterogeneous number is one lucky draw (the well sits in rock four times more
permeable than the median); section 3 shows the full picture.

**B. Open aquifer vs. sealed compartments** (one well, radial model), safe rate / total stored:

| case | 5 yr | 10 yr | 20 yr | 40 yr | capacity bound |
|---|---|---|---|---|---|
| open aquifer | 1.69 / 8 Mt | 1.65 / 16 Mt | 1.60 / 32 Mt | 1.56 / 62 Mt | – |
| closed, r = 20 km | 1.68 / 8 Mt | 1.58 / 16 Mt | 1.41 / 28 Mt | 1.16 / 46 Mt | 132 Mt |
| closed, r = 10 km | 1.48 / 7 Mt | 1.21 / 12 Mt | 0.88 / 18 Mt | 0.58 / 23 Mt | 33 Mt |
| closed, r = 5 km | 0.91 / 5 Mt | 0.59 / 6 Mt | 0.34 / 7 Mt | 0.19 / 7 Mt | 8 Mt |

In an open aquifer the total stored keeps growing almost linearly. A sealed compartment
fills up and approaches its capacity bound φ·c_t·V·Δp_allowed however slowly we inject:
the pressure-limited capacity of Szulczewski et al. (2012), reproduced with our model.

![Safe rate and total stored vs. injection time](results/phase3_duration.png)

**C. Well spacing** (four wells on a square, 20 years, open aquifer; one well alone 1.60 Mt/yr):

| spacing | 1 km | 2 km | 4 km | 8 km | 12 km | 16 km | 20 km |
|---|---|---|---|---|---|---|---|
| all four wells [Mt/yr] | 3.52 | 3.86 | 4.28 | 4.78 | 5.13 | 5.39 | 5.60 |
| vs. 4 independent wells | 55 % | 60 % | 67 % | 75 % | 80 % | 84 % | 87 % |

Pressure interference reaches far: even 20 km apart, four wells lose 13 %. This is the
effect behind the EU Directive's requirement that storage sites in one hydraulic unit
can meet its requirements simultaneously.

**D.** A first Monte Carlo look (40 random rock fields). Superseded by section 3, which
uses the same fields and 960 more.

---

## 3. Uncertain rock (`uncertainty_study.py`)

**Method.** The permeability is never known everywhere, so we compute the safe rate for
one well (20 years) in many random rock fields that are all equally plausible:
log₁₀k = log₁₀(100 mD) + σ · smooth noise with patches of size ℓ (base case σ = 0.5
decades, i.e. k typically ×/÷ 3, and ℓ ≈ 2 km). "Safe in 90 %" is the 10th percentile of
the safe rates (P10), "safe in 95 %" the 5th (P5). Brackets are 90 % bootstrap confidence
intervals. 1000 simulations in total, cached in `results/monte_carlo/*.csv`.
Code: `co2sim/uncertainty.py`; method: `notes/derivation.md`, step 19.

**1. How many random fields are enough?** At least ~100:

| fields N | 10 | 20 | 50 | 100 | 200 |
|---|---|---|---|---|---|
| safe in 90 % (P10) [Mt/yr] | 0.83 [0.21–1.22] | 0.81 [0.21–1.22] | 0.57 [0.38–0.89] | 0.47 [0.39–0.72] | 0.47 [0.42–0.64] |
| safe in 95 % (P5) [Mt/yr] | 0.52 [0.21–1.07] | 0.70 [0.21–0.91] | 0.39 [0.28–0.72] | 0.38 [0.28–0.47] | 0.37 [0.30–0.45] |

**2. Which safety level?** (base case, 200 fields)

| | safe rate | vs. uniform rock |
|---|---|---|
| uniform rock (no uncertainty) | 1.60 Mt/yr | 100 % |
| median field | 1.48 Mt/yr | 93 % |
| safe in 90 % of fields (P10) | 0.47 Mt/yr [0.42–0.64] | 29 % |
| safe in 95 % of fields (P5) | 0.37 Mt/yr [0.30–0.45] | 23 % |

Injecting the uniform-rock rate would exceed the limit in **53 %** of the fields:
ignoring the uncertainty is not a conservative simplification.

**3. Sensitivity** — safe in 90 % (P10) / median [Mt/yr], 100 fields each:

| variability σ \ patch size ℓ | 0.5 km | 2 km | 8 km |
|---|---|---|---|
| 0.25 decades (k ×/÷ 1.8) | 0.99 / 1.70 | 0.88 / 1.45 | 0.85 / 1.57 |
| 0.5 decades (k ×/÷ 3.2) | 0.59 / 1.81 | 0.47 / 1.32 | 0.46 / 1.54 |
| 1.0 decade (k ×/÷ 10) | 0.18 / 2.17 | 0.12 / 1.11 | 0.13 / 1.52 |

How variable the rock is matters far more than the size of its patches.

**4. Value of a well test.** The rise at the well follows
`rise(1 Mt/yr) ≈ 361 MPa·mD / k_well + 1.03 MPa`: a near-well part proportional to
1/k_well plus a far-field part. Without a well test 80 % of fields lie within a factor
8.0 of each other; with the permeability at the well measured, within a factor 1.18.

| measured k at the well | 20 mD | 50 mD | 100 mD | 200 mD | 500 mD |
|---|---|---|---|---|---|
| safe in 90 % of fields | 0.37 | 0.86 | 1.53 | 2.50 | 4.05 Mt/yr |

(Checked per range: 4 % / 15 % / 6 % of fields fall below this rate for k < 50 / 50–200 /
> 200 mD. A simple power law k^b was tried first and missed ~20 % at both ends.)

![Safe rate vs. permeability at the well](results/uncertainty_well_test.png)

---

## 4. Files

New:

    co2sim/wellbore.py            pressure inside the borehole (Peaceman)
    co2sim/model_radial.py        radial 1D model (one well in the centre)
    co2sim/injectivity.py         maximum safe rate: one run + linear scaling
    co2sim/uncertainty.py         Monte Carlo, bootstrap intervals, well-test model
    phase3.py                     phase 3 study (A–D)
    uncertainty_study.py          uncertainty study (1–4)
    tests/test_fixes.py           19 tests for the fixes
    tests/test_injectivity.py     7 tests for phase 3
    tests/test_uncertainty.py     6 tests for the uncertainty tools
    results/well_pressure.png, results/phase3_*.png, results/uncertainty_*.png
    results/monte_carlo/*.csv     cached Monte Carlo results (seed, safe rate, k at the well)
    README_diogo.md               this file

Changed: `co2sim/` `wells.py`, `solvers.py`, `model_1d.py`, `model_2d.py`, `parameters.py`,
`plots.py`, `interactive.py`, `animation.py`, `summary.py`; `run_1d.py`, `run_2d.py`,
`validate.py`; `notes/derivation.md` (steps 16–19 and the step-averaged injection) and
`notes/parameters.md` (domain, strip width, EU safety limit, references).

Commits on this branch:

| commit | content |
|---|---|
| Fix 1-3: Peaceman well pressure, graded padding, step-averaged injection | core model fixes |
| Fix 2: radial 1D model replaces the straight strip in run_1d.py | radial model |
| Update viewer, plots and animation for the fixes | GUI and plots |
| Tests and validation for the fixes | 17 → 36 tests, `validate.py` 5–7 |
| Phase 3: maximum safe injection rate study | `injectivity.py`, `phase3.py`, 43 tests |
| Update README, derivation and parameter notes | docs |
| Package B: uncertainty study of the maximum safe rate | `uncertainty.py`, `uncertainty_study.py`, 49 tests |
| Branch report | this file; `README.md` back to `main`'s version |

## 5. Assumptions and limitations (updated)

* Single fluid (brine): the model gives the pressure, not where the CO₂ plume goes. Near
  the well, where CO₂ has displaced the brine and flows more easily, the borehole pressure
  is therefore **overestimated**, the safe side.
* Rock and fluid properties constant in time; horizontal aquifer of constant thickness;
  no gravity; caprock and base perfectly sealed (real seals leak a little, which relieves
  pressure: also the safe side).
* The 90 % safety factor is our modelling assumption; under the EU Directive each storage
  permit sets its own limit.
* "Safe rate" means one constant rate for all wells over the whole injection period.
* Faults end where the 50 km map ends (the channel is 50 km long). Letting them run into
  the padding gives 27.2 instead of 26.2 MPa for the channel.

## 6. Open decisions for the team

* **90 % or 95 %** as the headline safety level for uncertain rock (suggestion: 95 %, with
  90 % shown alongside).
* **Channel length** (see the last limitation): state the choice on the slide.
* The **progress-update slides** still show phase 3 as "not started" and the old peak
  pressures (17.75 / 18.43 / 23.46 / 19.71 MPa).

## 7. Next: phase 4 (sequential vs. parallel)

The baseline for one 2D run is about 1 s on one core (backward Euler), so a single run
leaves little to parallelise. The natural parallel workload is what sections 2–3
produced: hundreds of **independent** simulations (one per random field or well layout).

1. **Many simulations in parallel** with `mpi4py`: distribute the seeds of
   `run_monte_carlo` over ranks, gather the safe rates on rank 0; measure strong scaling
   (fixed 1000 fields, 1 → N cores) and weak scaling (fields per core fixed) on the HPC cluster.
2. **Parallel explicit stencil** (domain decomposition with halo exchange) against the
   sequential explicit baseline of ~16 s.
3. **Iterative solver** (e.g. conjugate gradient with a preconditioner) for much finer 2D
   grids, where the direct LU factorisation stops scaling.
