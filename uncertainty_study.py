"""
Uncertain rock: how sure are we about the maximum safe injection rate?

    python uncertainty_study.py

The permeability of the rock is never known everywhere, so we compute the
maximum safe rate (one well, 20 years, pressure inside the well ≤ 22.95 MPa)
in many random rock fields that are all equally plausible, and study the
spread of the answers (co2sim/uncertainty.py).

1. How many random fields are enough?            -> uncertainty_convergence.png
2. "Safe in 90 %" or "safe in 95 %" of fields?   (printed)
3. How do the answers depend on the rock:
   how variable it is and how big its patches are -> uncertainty_sensitivity.png
4. How much does a well test help, i.e. measuring
   the permeability at the well before injecting? -> uncertainty_well_test.png

About 1000 simulations: ~20 minutes on one core the first time. Every result
is saved in results/monte_carlo/*.csv as soon as it is computed, so the script
can be stopped and restarted, and a second run only redraws the figures.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # only save figures, never open a window
import matplotlib.pyplot as plt
import numpy as np

import run_2d
from co2sim.injectivity import max_safe_rate
from co2sim.model_2d import Aquifer2D
from co2sim.parameters import AquiferParameters
from co2sim.uncertainty import (
    fit_well_test_model,
    percentile_with_confidence,
    predict_safe_rate,
    run_monte_carlo,
)
from co2sim.wells import Well

PARAMS = AquiferParameters()
RESULTS = Path("results")
CACHE = RESULTS / "monte_carlo"
INJECTION_YEARS = 20

# the grid of run_2d.py: 50 km × 50 km, 201 × 201 cells of 249 m, 20 padding cells
SIZE, N_CELLS, PADDING = run_2d.SIZE, run_2d.N_CELLS, run_2d.PADDING_CELLS
CELL_KM = SIZE / N_CELLS / 1e3

# base case: log10(k) varies with a standard deviation of 0.5 (k typically ×/÷ 3),
# in patches of about 8 cells ≈ 2 km
BASE_SPREAD, BASE_CORRELATION = 0.5, 8
N_BASE = 200  # fields for the base case
N_SENSITIVITY = 100  # fields for each other kind of rock
SPREADS = (0.25, 0.5, 1.0)  # [decades]: k typically ×/÷ 1.8, 3, 10
CORRELATIONS = (2, 8, 32)  # [cells]: patches of about 0.5, 2 and 8 km


def monte_carlo(spread, correlation, n_fields):
    cache_file = CACHE / f"spread{spread:.2f}_corr{correlation}.csv"
    return run_monte_carlo(PARAMS, n_fields, spread, correlation, SIZE, N_CELLS, PADDING, INJECTION_YEARS,
                           cache_file=cache_file)


def uniform_rock_rate():
    """Safe rate for the same well in uniform rock (no uncertainty)."""
    def make_model(rate):
        well = Well(x=SIZE / 2, y=SIZE / 2, rate_mt_per_year=rate)
        return Aquifer2D(PARAMS, SIZE, SIZE, N_CELLS, N_CELLS, [well], padding_cells=PADDING)
    rate, _ = max_safe_rate(make_model, INJECTION_YEARS, dt_years=0.25)
    return rate


# --------------------------------------------------------------------------
# 1. How many fields are enough?
# --------------------------------------------------------------------------
def study_convergence(rates):
    print(f"\n1) how many random fields are enough? (base case, first N of {len(rates)} fields, "
          f"90 % bootstrap intervals)")
    print(f"   {'N':>5s}   {'safe in 90 % (P10)':>26s}   {'safe in 95 % (P5)':>26s}")
    counts = [10, 20, 50, 100, 200]
    p10, p5 = [], []
    for n in counts:
        p10.append(percentile_with_confidence(rates[:n], 10))
        p5.append(percentile_with_confidence(rates[:n], 5))
        print(f"   {n:5d}   {p10[-1][0]:5.2f} Mt/yr  [{p10[-1][1]:.2f} – {p10[-1][2]:.2f}]   "
              f"{p5[-1][0]:5.2f} Mt/yr  [{p5[-1][1]:.2f} – {p5[-1][2]:.2f}]")

    fig, ax = plt.subplots(figsize=(8, 4.5))
    for values, label, colour, shift in [(p10, "safe in 90 % of fields (P10)", "tab:blue", 0.97),
                                         (p5, "safe in 95 % of fields (P5)", "tab:red", 1.03)]:
        estimate, low, high = [], [], []
        for value in values:
            estimate.append(value[0])
            low.append(value[0] - value[1])
            high.append(value[2] - value[0])
        shifted = []
        for n in counts:
            shifted.append(n * shift)  # move the two series apart a little so the bars do not overlap
        ax.errorbar(shifted, estimate, yerr=[low, high], fmt="o-", capsize=4, color=colour, label=label)
    ax.set_xscale("log")
    ax.set_xticks(counts, [str(n) for n in counts])
    ax.minorticks_off()
    ax.set_xlabel("number of random fields N")
    ax.set_ylabel("maximum safe rate [Mt CO₂ per year]")
    ax.set_title("How many fields are enough? (bars: 90 % bootstrap interval)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS / "uncertainty_convergence.png", dpi=120)


# --------------------------------------------------------------------------
# 2. 90 % or 95 %?
# --------------------------------------------------------------------------
def study_safety_level(rates, uniform_rate):
    print(f"\n2) which safety level? (base case, {len(rates)} fields)")
    median = np.median(rates)
    p10, p10_low, p10_high = percentile_with_confidence(rates, 10)
    p5, p5_low, p5_high = percentile_with_confidence(rates, 5)
    unsafe_share = np.mean(rates < uniform_rate)
    print(f"   uniform rock (no uncertainty)      {uniform_rate:5.2f} Mt/yr")
    print(f"   median field                       {median:5.2f} Mt/yr")
    print(f"   safe in 90 % of fields (P10)       {p10:5.2f} Mt/yr  [{p10_low:.2f} – {p10_high:.2f}]  "
          f"= {p10 / uniform_rate:.0%} of the uniform-rock rate")
    print(f"   safe in 95 % of fields (P5)        {p5:5.2f} Mt/yr  [{p5_low:.2f} – {p5_high:.2f}]  "
          f"= {p5 / uniform_rate:.0%} of the uniform-rock rate")
    print(f"   injecting the uniform-rock rate would exceed the limit in {unsafe_share:.0%} of the fields")
    return p10, p5, unsafe_share


# --------------------------------------------------------------------------
# 3. Sensitivity to the kind of rock
# --------------------------------------------------------------------------
def study_sensitivity():
    print(f"\n3) sensitivity: safe in 90 % of fields (P10) and median [Mt/yr], {N_SENSITIVITY} fields each")
    header = "   spread \\ patches"
    for correlation in CORRELATIONS:
        header += f"{f'{correlation * CELL_KM:.1f} km':>18s}"
    print(header)

    p10_table = np.zeros((len(SPREADS), len(CORRELATIONS)))
    median_table = np.zeros_like(p10_table)
    for i, spread in enumerate(SPREADS):
        row = f"   {spread:.2f} decades (×{10 ** spread:.1f})"
        for j, correlation in enumerate(CORRELATIONS):
            rates, _ = monte_carlo(spread, correlation, N_SENSITIVITY)
            p10_table[i, j] = np.percentile(rates, 10)
            median_table[i, j] = np.median(rates)
            row += f"   {p10_table[i, j]:5.2f} / {median_table[i, j]:4.2f}"
        print(row)

    fig, (ax_p10, ax_median) = plt.subplots(1, 2, figsize=(12, 4.5))
    for ax, table, title in [(ax_p10, p10_table, "safe in 90 % of fields (P10)"),
                             (ax_median, median_table, "median field")]:
        image = ax.imshow(table, cmap="viridis", origin="lower", vmin=0, vmax=max(2.0, median_table.max()))
        for i in range(len(SPREADS)):
            for j in range(len(CORRELATIONS)):
                colour = "white" if table[i, j] < 0.6 * max(2.0, median_table.max()) else "black"
                ax.text(j, i, f"{table[i, j]:.2f}", ha="center", va="center", color=colour, fontsize=11)
        labels_x = []
        for correlation in CORRELATIONS:
            labels_x.append(f"{correlation * CELL_KM:.1f} km")
        labels_y = []
        for spread in SPREADS:
            labels_y.append(f"{spread} (×{10 ** spread:.1f})")
        ax.set_xticks(range(len(CORRELATIONS)), labels_x)
        ax.set_yticks(range(len(SPREADS)), labels_y)
        ax.set_xlabel("size of the rock patches (correlation length)")
        ax.set_ylabel("variability of log10(k) [decades]")
        ax.set_title(f"{title} [Mt/yr]")
        fig.colorbar(image, ax=ax, shrink=0.85)
    fig.tight_layout()
    fig.savefig(RESULTS / "uncertainty_sensitivity.png", dpi=120)


# --------------------------------------------------------------------------
# 4. Value of a well test
# --------------------------------------------------------------------------
def study_well_test(rates, k_at_well, uniform_rate):
    print("\n4) value of a well test: what if we measure the permeability at the well first?")
    allowed_rise = (PARAMS.max_safe_pressure - PARAMS.initial_pressure) / 1e6  # [MPa]
    c, d, ratios = fit_well_test_model(k_at_well, rates, allowed_rise)
    low_factor = np.percentile(ratios, 10)  # 90 % of fields allow at least this × the predicted rate
    high_factor = np.percentile(ratios, 90)
    print(f"   model: rise at 1 Mt/yr = {c:.0f} MPa·mD / k_well + {d:.2f} MPa   (k_well in mD)")
    print(f"   without a well test, 80 % of fields lie between P10 and P90: a factor "
          f"{np.percentile(rates, 90) / np.percentile(rates, 10):.1f}")
    print(f"   with a well test, 80 % of fields lie within a factor {high_factor / low_factor:.2f} "
          f"of the prediction (×{low_factor:.2f} to ×{high_factor:.2f})")

    # check that "safe in 90 %" holds for poor, average and good rock alike, not only on average
    for label, low, high in [("k < 50 mD", 0, 50), ("50–200 mD", 50, 200), ("k ≥ 200 mD", 200, np.inf)]:
        in_band = (k_at_well >= low) & (k_at_well < high)
        missed = np.mean(ratios[in_band] < low_factor)
        print(f"   {label:11s}: {np.sum(in_band):3d} fields, {missed:.0%} below the 'safe in 90 %' rate")

    for k in (20, 50, 100, 200, 500):
        safe = low_factor * predict_safe_rate(k, c, d, allowed_rise)
        print(f"   measured k = {k:3d} mD -> safe in 90 % of fields: {safe:5.2f} Mt/yr")

    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.loglog(k_at_well, rates, "o", ms=4, alpha=0.7, label=f"{len(rates)} random fields")
    k_line = np.geomspace(k_at_well.min(), k_at_well.max(), 100)
    predicted = predict_safe_rate(k_line, c, d, allowed_rise)
    ax.loglog(k_line, predicted, "k-", label=f"model: 7.5 MPa / ({c:.0f}/k + {d:.2f})")
    ax.loglog(k_line, low_factor * predicted, "r--", label="safe in 90 % of fields, k measured")
    ax.axhline(np.percentile(rates, 10), color="tab:blue", ls=":", label="safe in 90 % of fields, k unknown")
    ax.axhline(uniform_rate, color="gray", ls="-.", label="uniform rock")
    ax.set_xlabel("permeability of the rock at the well [mD]")
    ax.set_ylabel("maximum safe rate [Mt CO₂ per year]")
    ax.set_title("A well test removes most of the uncertainty")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RESULTS / "uncertainty_well_test.png", dpi=120)


def main():
    RESULTS.mkdir(exist_ok=True)
    print(f"grid: {N_CELLS} × {N_CELLS} cells of {CELL_KM * 1e3:.0f} m, {INJECTION_YEARS} years, "
          f"limit {PARAMS.max_safe_pressure / 1e6:.2f} MPa inside the well")
    uniform_rate = uniform_rock_rate()
    rates, k_at_well = monte_carlo(BASE_SPREAD, BASE_CORRELATION, N_BASE)
    study_convergence(rates)
    study_safety_level(rates, uniform_rate)
    study_sensitivity()
    study_well_test(rates, k_at_well, uniform_rate)
    print(f"\nfigures saved in {RESULTS}/, simulation results cached in {CACHE}/")


if __name__ == "__main__":
    main()
