"""
Wells: the source term q of the pressure equation.

A well pushes fluid into the aquifer (injection, positive rate) or pulls it
out (extraction, negative rate). Everywhere else q = 0.
"""

import math
from dataclasses import dataclass

from .parameters import SECONDS_PER_YEAR


@dataclass(frozen=True)
class Well:
    # position [m]; the 1D models ignore y (and the radial model ignores x too:
    # its well is always at the centre)
    x: float
    y: float = 0.0

    # CO2 mass injected per year, in million tonnes (Mt).
    # For scale: the Sleipner project in Norway injects about 1 Mt per year.
    rate_mt_per_year: float = 1.0

    # the pump is switched on at start_year and off at stop_year
    start_year: float = 0.0
    stop_year: float = math.inf

    # radius of the borehole [m]. A typical injection well is about 20 cm
    # across. It is much smaller than a grid cell, so the pressure IN the
    # borehole is higher than the cell average (see wellbore.py).
    radius: float = 0.1

    def is_active(self, time: float) -> bool:
        """Is the pump running at `time` [s]?"""
        return self.start_year <= time / SECONDS_PER_YEAR < self.stop_year

    def full_volume_rate(self, co2_density: float) -> float:
        """Volume pushed into the aquifer per second while the pump runs [m³/s]."""
        kilograms_per_second = self.rate_mt_per_year * 1e9 / SECONDS_PER_YEAR
        return kilograms_per_second / co2_density

    def volume_rate(self, time: float, co2_density: float) -> float:
        """Volume pushed into the aquifer per second [m³/s] at the moment `time` [s]."""
        if not self.is_active(time):
            return 0.0
        return self.full_volume_rate(co2_density)

    def average_volume_rate(self, t_start: float, t_end: float, co2_density: float) -> float:
        """Average volume rate [m³/s] over the time step from t_start to t_end [s].

        The solvers use this instead of the rate at one moment. If the pump
        switches on or off in the middle of a step, only the part of the step
        during which it runs counts, so the total injected volume is exact.

        Example: a step of 10 days in which the pump runs for the first 4 days
        gives 40 % of the full rate.
        """
        pump_on = self.start_year * SECONDS_PER_YEAR
        pump_off = self.stop_year * SECONDS_PER_YEAR

        # the part of [t_start, t_end] during which the pump runs
        overlap = min(t_end, pump_off) - max(t_start, pump_on)
        if overlap <= 0:
            return 0.0
        fraction_of_step = overlap / (t_end - t_start)
        return fraction_of_step * self.full_volume_rate(co2_density)
