"""
Phase 3: the safe-injection study. How fast can we inject CO2 without the
pressure (inside the boreholes) exceeding the safety limit?

    python phase3.py

Prints the results and saves three figures in results/:

A. Maximum safe rate for each 2D scenario (20 years)       -> phase3_scenarios.png
B. How much CO2 fits in, depending on how long we inject:
   open aquifer vs. sealed compartments (radial model)      -> phase3_duration.png
C. How far apart should four wells be? (2D)                 -> phase3_spacing.png
D. Uncertain rock: the same well in many random
   permeability fields (Monte Carlo)                        -> phase3_monte_carlo.png

Every number comes from ONE simulation per case at 1 Mt/yr per well, scaled
with the linearity of the model (see co2sim/injectivity.py). Check A also
re-runs one case at the computed rate to show that it hits the limit exactly.
"""

import math
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # only save figures, never open a window
import matplotlib.pyplot as plt
import numpy as np

import run_2d
from co2sim.injectivity import (
    closed_compartment_capacity,
    max_safe_rate,
    max_safe_rate_over_time,
    rise_history,
)
from co2sim.model_2d import Aquifer2D
from co2sim.model_radial import AquiferRadial
from co2sim.parameters import MILLIDARCY, MPA, AquiferParameters
from co2sim.permeability import random_heterogeneous_2d
from co2sim.wells import Well

PARAMS = AquiferParameters()
RESULTS = Path("results")
INJECTION_YEARS = 20  # A and C: inject for 20 years
LONGEST_YEARS = 40  # B: every duration up to 40 years
N_RANDOM_FIELDS = 40  # D: number of random permeability fields (more = smoother statistics, longer run)
ALLOWED_RISE = PARAMS.max_safe_pressure - PARAMS.initial_pressure  # 7.5 MPa


# --------------------------------------------------------------------------
# Model builders: model(rate) with every well injecting `rate` Mt/yr, non-stop
# --------------------------------------------------------------------------
def aquifer_2d(wells, permeability=None):
    """The 2D grid of run_2d.py: 50 km × 50 km shown, padding cells around it."""
    return Aquifer2D(PARAMS, run_2d.SIZE, run_2d.SIZE, run_2d.N_CELLS, run_2d.N_CELLS, wells, permeability,
                     padding_cells=run_2d.PADDING_CELLS, padding_growth=run_2d.PADDING_GROWTH)


def scenario_builder(scenario):
    def make_model(rate):
        wells, permeability = run_2d.build_scenario(scenario, PARAMS, rate, injection_years=math.inf)
        return aquifer_2d(wells, permeability)
    return make_model


def square_of_four_wells_builder(spacing):
    """Four wells on the corners of a square with side `spacing` [m], centred in the area."""
    def make_model(rate):
        centre = run_2d.SIZE / 2
        half = spacing / 2
        wells = []
        for dx, dy in [(-half, -half), (half, -half), (-half, half), (half, half)]:
            wells.append(Well(x=centre + dx, y=centre + dy, rate_mt_per_year=rate))
        return aquifer_2d(wells)
    return make_model


def random_rock_builder(seed):
    """One well in the centre of a random (heterogeneous) permeability field."""
    rock = random_heterogeneous_2d((run_2d.N_CELLS, run_2d.N_CELLS), mean=PARAMS.permeability, seed=seed)

    def make_model(rate):
        centre = run_2d.SIZE / 2
        return aquifer_2d([Well(x=centre, y=centre, rate_mt_per_year=rate)], rock)
    return make_model, rock


def radial_builder(radius, boundary):
    def make_model(rate):
        return AquiferRadial(PARAMS, Well(x=0.0, rate_mt_per_year=rate), radius, 300, boundary=boundary)
    return make_model


# --------------------------------------------------------------------------
# A. Maximum safe rate for each 2D scenario
# --------------------------------------------------------------------------
def study_scenarios():
    print(f"\nA) maximum safe rate per scenario ({INJECTION_YEARS} years of injection, "
          f"allowed rise {ALLOWED_RISE / MPA:.1f} MPa inside the wells)")
    print(f"   {'scenario':14s} {'wells':>5s} {'rise at 1 Mt/yr':>16s} {'safe rate per well':>19s} "
          f"{'all wells':>11s} {'stored in 20 yr':>16s}")

    names, per_well, totals = [], [], []
    for scenario in run_2d.SCENARIOS:
        make_model = scenario_builder(scenario)
        rate, rise = max_safe_rate(make_model, INJECTION_YEARS)
        n_wells = len(make_model(1.0).wells)
        total = rate * n_wells
        print(f"   {scenario:14s} {n_wells:5d} {rise / MPA:12.2f} MPa {rate:12.2f} Mt/yr "
              f"{total:6.2f} Mt/yr {total * INJECTION_YEARS:11.0f} Mt")
        names.append(scenario)
        per_well.append(rate)
        totals.append(total)
    print("   (heterogeneous = ONE random rock field, in which the well happens to sit in good rock; see D)")

    # check the linearity: run the single well again AT the safe rate
    single_rate = per_well[0]
    _, rises = rise_history(scenario_builder("single")(single_rate), INJECTION_YEARS)
    peak = PARAMS.initial_pressure + max(rises)
    print(f"   check: single well re-run at {single_rate:.3f} Mt/yr -> peak {peak / MPA:.4f} MPa "
          f"(limit {PARAMS.max_safe_pressure / MPA:.4f} MPa)")

    fig, ax = plt.subplots(figsize=(9, 4.5))
    positions = np.arange(len(names))
    ax.bar(positions - 0.2, per_well, width=0.4, label="per well")
    ax.bar(positions + 0.2, totals, width=0.4, label="all wells together")
    for position, value in zip(positions, per_well):
        ax.annotate(f"{value:.2f}", (position - 0.2, value), ha="center", va="bottom", fontsize=8)
    for position, value in zip(positions, totals):
        ax.annotate(f"{value:.2f}", (position + 0.2, value), ha="center", va="bottom", fontsize=8)
    ax.axhline(1.0, color="gray", ls=":", label="Sleipner, for scale (~1 Mt/yr)")
    labels = []
    for name in names:
        labels.append("heterogeneous\n(one random field)" if name == "heterogeneous" else name)
    ax.set_xticks(positions, labels)
    ax.set_ylabel("maximum safe rate [Mt CO₂ per year]")
    ax.set_title(f"Maximum safe injection rate, {INJECTION_YEARS} years (pressure inside the wells ≤ "
                 f"{PARAMS.max_safe_pressure / MPA:.2f} MPa)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS / "phase3_scenarios.png", dpi=120)


# --------------------------------------------------------------------------
# B. Injection time: open aquifer vs. sealed compartments
# --------------------------------------------------------------------------
def study_duration():
    print("\nB) one well, safe rate and total CO2 stored vs. injection time (radial model)")
    cases = [("open aquifer", 300e3, "open")]
    for radius_km in (50, 20, 10, 5):
        cases.append((f"closed, r = {radius_km} km", radius_km * 1e3, "closed"))

    print(f"   {'case':20s}" + "".join(f"{f'{y} yr':>15s}" for y in (5, 10, 20, 30, 40))
          + f"{'capacity bound':>16s}")
    fig, (ax_rate, ax_total) = plt.subplots(1, 2, figsize=(12, 4.5))
    highest_stored = 0.0
    bounds = []  # (bound, colour) of the closed compartments, drawn at the end
    for label, radius, boundary in cases:
        years, rates = max_safe_rate_over_time(radial_builder(radius, boundary), LONGEST_YEARS)
        years = np.array(years)
        rates = np.array(rates)
        stored = rates * years  # [Mt]

        row = f"   {label:20s}"
        for target in (5, 10, 20, 30, 40):
            i = int(np.argmin(np.abs(years - target)))
            row += f"{rates[i]:6.2f} /{stored[i]:5.0f} Mt"
        if boundary == "closed":
            volume = math.pi * radius**2 * PARAMS.thickness
            bound = closed_compartment_capacity(PARAMS, volume)
            row += f"{bound:12.0f} Mt"
        print(row)

        if boundary == "open":
            style = dict(color="black", ls="--", lw=2, zorder=3)  # dashed, so it shows on top of r = 50 km
        else:
            style = dict(lw=1.5)
        (line,) = ax_rate.plot(years, rates, label=label, **style)
        ax_total.plot(years, stored, label=label, **style)
        highest_stored = max(highest_stored, stored.max())
        if boundary == "closed":
            bounds.append((bound, line.get_color()))
    print("   (each entry: safe rate in Mt/yr / total stored in Mt; capacity bound = the whole\n"
          "    compartment raised by the allowed rise, an upper limit that no injection can reach)")

    ax_rate.set_yscale("log")
    ax_rate.set_xlabel("injection time [years]")
    ax_rate.set_ylabel("maximum safe rate [Mt CO₂ per year]")
    ax_rate.set_title("safe rate: the longer we inject, the slower")
    ax_rate.legend(fontsize=8)
    top = 1.3 * highest_stored
    for bound, colour in bounds:
        if bound < top:  # the bounds of the big compartments are far off the chart
            ax_total.axhline(bound, color=colour, ls=":", lw=1)
    ax_total.set_ylim(0, top)
    ax_total.set_xlabel("injection time [years]")
    ax_total.set_ylabel("CO₂ stored at the safe rate [Mt]")
    ax_total.set_title("total stored (dotted: capacity bound of a compartment)")
    ax_total.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS / "phase3_duration.png", dpi=120)


# --------------------------------------------------------------------------
# C. Well spacing
# --------------------------------------------------------------------------
def study_spacing():
    print(f"\nC) four wells on a square: safe rate vs. spacing ({INJECTION_YEARS} years, open aquifer)")
    single_rate, _ = max_safe_rate(scenario_builder("single"), INJECTION_YEARS)
    print(f"   one well alone: {single_rate:.2f} Mt/yr")
    print(f"   {'spacing':>8s} {'per well':>12s} {'all four':>12s} {'vs. 4 independent wells':>25s}")

    spacings_km = [1, 2, 4, 8, 12, 16, 20]
    per_well, totals = [], []
    for spacing_km in spacings_km:
        rate, _ = max_safe_rate(square_of_four_wells_builder(spacing_km * 1e3), INJECTION_YEARS)
        per_well.append(rate)
        totals.append(4 * rate)
        print(f"   {spacing_km:5d} km {rate:7.2f} Mt/yr {4 * rate:7.2f} Mt/yr {4 * rate / (4 * single_rate):24.0%}")

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(spacings_km, totals, "o-", label="all four wells together")
    ax.axhline(4 * single_rate, color="gray", ls="--", label="4 × one well alone (no interference)")
    ax.axhline(single_rate, color="gray", ls=":", label="one well alone")
    ax.set_xlabel("distance between neighbouring wells [km]")
    ax.set_ylabel("maximum safe rate [Mt CO₂ per year]")
    ax.set_title(f"Four wells: pressure interference vs. spacing ({INJECTION_YEARS} years)")
    ax.set_ylim(0, 4.6 * single_rate)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS / "phase3_spacing.png", dpi=120)


# --------------------------------------------------------------------------
# D. Uncertain rock: Monte Carlo over random permeability fields
# --------------------------------------------------------------------------
def study_monte_carlo():
    print(f"\nD) one well in {N_RANDOM_FIELDS} random permeability fields ({INJECTION_YEARS} years, open aquifer)")
    start = time.perf_counter()
    safe_rates, k_at_well = [], []
    for seed in range(1, N_RANDOM_FIELDS + 1):
        make_model, rock = random_rock_builder(seed)
        rate, _ = max_safe_rate(make_model, INJECTION_YEARS)
        centre = run_2d.N_CELLS // 2
        safe_rates.append(rate)
        k_at_well.append(rock[centre, centre] / MILLIDARCY)
    seconds = time.perf_counter() - start

    safe_rates = np.array(safe_rates)
    # the rate that is safe in 90 % of the fields = the 10th percentile of the safe rates
    p10, p50, p90 = np.percentile(safe_rates, [10, 50, 90])
    print(f"   safe rate: lowest {safe_rates.min():.2f}, median {p50:.2f}, highest {safe_rates.max():.2f} Mt/yr")
    print(f"   safe in 90 % of the fields: {p10:.2f} Mt/yr   (in 10 % of them even {p90:.2f} Mt/yr would be safe)")
    print(f"   {N_RANDOM_FIELDS} simulations took {seconds:.0f} s on one core "
          f"({seconds / N_RANDOM_FIELDS:.1f} s each, all independent: the workload for the parallel version)")

    fig, (ax_hist, ax_k) = plt.subplots(1, 2, figsize=(12, 4.5))
    ax_hist.hist(safe_rates, bins=15, color="tab:blue", alpha=0.8)
    ax_hist.axvline(p10, color="red", ls="--", label=f"safe in 90 % of fields: {p10:.2f} Mt/yr")
    ax_hist.axvline(p50, color="black", ls=":", label=f"median: {p50:.2f} Mt/yr")
    ax_hist.set_xlabel("maximum safe rate [Mt CO₂ per year]")
    ax_hist.set_ylabel("number of random fields")
    ax_hist.set_title(f"same well, {N_RANDOM_FIELDS} equally plausible rock fields")
    ax_hist.legend(fontsize=8)

    ax_k.loglog(k_at_well, safe_rates, "o", ms=4)
    ax_k.set_xlabel("permeability of the rock at the well [mD]")
    ax_k.set_ylabel("maximum safe rate [Mt/yr]")
    ax_k.set_title("the rock right at the well decides most of it")
    fig.tight_layout()
    fig.savefig(RESULTS / "phase3_monte_carlo.png", dpi=120)


def main():
    RESULTS.mkdir(exist_ok=True)
    start = time.perf_counter()
    study_scenarios()
    study_duration()
    study_spacing()
    study_monte_carlo()
    print(f"\nfigures saved in {RESULTS}/  ({time.perf_counter() - start:.0f} s, sequential)")


if __name__ == "__main__":
    main()
