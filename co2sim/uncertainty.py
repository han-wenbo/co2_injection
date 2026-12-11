"""
Uncertain rock: Monte Carlo over random permeability fields.

We never know the permeability of the rock everywhere. So instead of one
answer we compute the maximum safe rate in many random fields that are all
equally plausible (same average, same variability, same patch size) and look
at the spread of the answers.

Two kinds of numbers come out:

* percentiles of the safe rate, e.g. the 10th percentile = the rate that is
  safe in 90 % of the fields;
* how sure we are about such a percentile, given that we only ran N fields.
  For that we use the bootstrap: pretend the N results are the whole world,
  draw N of them at random (with replacement) many times, and see how much
  the percentile jumps around;
* how much a measurement of the permeability at the well (a well test)
  narrows the answer down (fit_well_test_model).
"""

import csv
from pathlib import Path

import numpy as np

from .injectivity import max_safe_rate
from .model_2d import Aquifer2D
from .parameters import MILLIDARCY
from .permeability import random_heterogeneous_2d
from .wells import Well


def safe_rate_in_random_field(params, seed, spread_decades, correlation_cells, size, n_cells,
                              padding_cells, injection_years, dt_years=0.25):
    """Maximum safe rate [Mt/yr] for one well in the centre of one random field.

    Returns (safe_rate, permeability at the well [mD]).
    dt_years = 0.25 changes the safe rate by less than 0.1 % compared with
    0.05 and is 3.5 times faster (checked in the study script).
    """
    rock = random_heterogeneous_2d((n_cells, n_cells), mean=params.permeability,
                                   spread_decades=spread_decades, correlation_cells=correlation_cells, seed=seed)

    def make_model(rate):
        well = Well(x=size / 2, y=size / 2, rate_mt_per_year=rate)
        return Aquifer2D(params, size, size, n_cells, n_cells, [well], rock, padding_cells=padding_cells)

    rate, _ = max_safe_rate(make_model, injection_years, dt_years)
    centre = n_cells // 2
    return rate, rock[centre, centre] / MILLIDARCY


def run_monte_carlo(params, n_fields, spread_decades, correlation_cells, size, n_cells, padding_cells,
                    injection_years, cache_file=None, first_seed=1):
    """Safe rate in n_fields random fields (seeds first_seed, first_seed+1, ...).

    If cache_file is given, results already in it are reused and new ones are
    appended right after each simulation, so a long run can be stopped and
    continued later without losing anything.

    Returns (safe_rates, k_at_well) as numpy arrays, in seed order.
    """
    done = {}  # seed -> (safe_rate, k_at_well)
    if cache_file is not None and Path(cache_file).exists():
        with open(cache_file, newline="") as file:
            for row in csv.DictReader(file):
                done[int(row["seed"])] = (float(row["safe_rate_mt_per_year"]), float(row["k_at_well_md"]))

    if cache_file is not None and not Path(cache_file).exists():
        Path(cache_file).parent.mkdir(parents=True, exist_ok=True)
        with open(cache_file, "w", newline="") as file:
            csv.writer(file).writerow(["seed", "safe_rate_mt_per_year", "k_at_well_md"])

    safe_rates, k_at_well = [], []
    for seed in range(first_seed, first_seed + n_fields):
        if seed not in done:
            rate, k = safe_rate_in_random_field(params, seed, spread_decades, correlation_cells, size, n_cells,
                                                padding_cells, injection_years)
            done[seed] = (rate, k)
            if cache_file is not None:
                with open(cache_file, "a", newline="") as file:
                    csv.writer(file).writerow([seed, rate, k])
        safe_rates.append(done[seed][0])
        k_at_well.append(done[seed][1])
    return np.array(safe_rates), np.array(k_at_well)


def percentile_with_confidence(values, percentile, n_resamples=2000, confidence=0.90, seed=0):
    """A percentile of `values` and a confidence interval for it (bootstrap).

    Example: percentile=10 gives the value below which 10 % of the results
    lie, i.e. the rate that is safe in 90 % of the fields.

    Returns (estimate, low, high): with the given confidence, the true
    percentile (of infinitely many fields) lies between low and high.
    """
    values = np.asarray(values)
    rng = np.random.default_rng(seed)
    resampled = []
    for _ in range(n_resamples):
        sample = rng.choice(values, size=len(values), replace=True)
        resampled.append(np.percentile(sample, percentile))
    tail = (1 - confidence) / 2 * 100
    low, high = np.percentile(resampled, [tail, 100 - tail])
    return float(np.percentile(values, percentile)), float(low), float(high)


def fit_well_test_model(k_at_well, safe_rates, allowed_rise):
    """Predict the safe rate from the permeability at the well.

    The pressure rise at the well (at 1 Mt/yr) has two parts:

        rise = c / k_well + d

    c / k_well: near the well, where the rock is (about) k_well, the rise is
                inversely proportional to k (Darcy's law, see wellbore.py);
    d:          the rise contributed by the rock further away, which does not
                depend on k_well.

    c and d are found by least squares (the model is linear in c and d), and
    the predicted safe rate is  allowed_rise / (c / k_well + d).

    k_at_well [mD], safe_rates [Mt/yr], allowed_rise in the same unit as the
    rises (e.g. MPa). Returns (c, d, ratios), ratios = safe rate / predicted.
    """
    k_at_well = np.asarray(k_at_well, dtype=float)
    safe_rates = np.asarray(safe_rates, dtype=float)
    rises = allowed_rise / safe_rates  # rise at 1 Mt/yr

    columns = np.column_stack([1 / k_at_well, np.ones_like(k_at_well)])
    (c, d), *_ = np.linalg.lstsq(columns, rises, rcond=None)
    ratios = safe_rates / predict_safe_rate(k_at_well, c, d, allowed_rise)
    return float(c), float(d), ratios


def predict_safe_rate(k_at_well, c, d, allowed_rise):
    """Safe rate [Mt/yr] predicted by fit_well_test_model for a measured k_at_well [mD]."""
    return allowed_rise / (c / np.asarray(k_at_well, dtype=float) + d)
