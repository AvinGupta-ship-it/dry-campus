"""Limits on chiller-free operation and on heat-rejection density, and the consolidation trade-off."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from .campus import campus_rise
from .errors import DomainError
from .intake import DOMAIN, IntakeClosure, default_closure, rise_table
from .types import Ambient, Array, Block, Campus
from .wake import Superposition, WakeClosure

HOURS_PER_YEAR = 8766.0


@dataclass(frozen=True)
class DryPlant:
    """Dry-cooled plant described by the coolant supply temperature and the approach at design load."""

    supply_c: float
    approach_k: float = 6.0

    @property
    def limit_c(self) -> float:
        """Highest intake temperature at which the supply temperature is met, T_b."""
        return self.supply_c - self.approach_k


@dataclass(frozen=True)
class DensityLimit:
    """Largest heat density that keeps exceedance within the allowance; ``None`` when the bound of the domain is reached."""

    heat_density_w_m2: float | None
    hours_at_limit: float
    hours_without_self_heating: float
    feasible: bool


def table_lookup(
    table: NDArray[np.float64], angles: NDArray[np.float64], speeds: NDArray[np.float64], angle: Any, speed: Any
) -> Any:
    """Bilinear interpolation of a rise table in angle and log speed, held constant outside the grid."""
    a = np.interp(angle, angles, np.arange(len(angles)))
    s = np.interp(np.log(np.maximum(speed, speeds[0])), np.log(speeds), np.arange(len(speeds)))
    i, j = np.minimum(a.astype(int), len(angles) - 2), np.minimum(s.astype(int), len(speeds) - 2)
    p, q = a - i, s - j
    return (1 - p) * ((1 - q) * table[i, j] + q * table[i, j + 1]) + p * (
        (1 - q) * table[i + 1, j] + q * table[i + 1, j + 1]
    )


ANGLES = np.array([0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0])
SPEEDS = np.geomspace(0.3, 25.0, 60)


def fold_angle(direction_deg: Any, bearing_deg: float) -> Any:
    """Angle between wind and array axis, folded to [0, 90] degrees."""
    angle = np.mod(np.asarray(direction_deg, dtype=float) - bearing_deg, 180.0)
    return np.minimum(angle, 180.0 - angle)


def hourly_rise(
    array: Array, hours: pd.DataFrame, bearing_deg: float = 0.0, closure: IntakeClosure | None = None
) -> NDArray[np.float64]:
    """Mean rise for every hour of a record with columns ``wind_m_s`` and ``direction_deg``."""
    table = rise_table(array, closure or default_closure(), ANGLES, SPEEDS)
    rise = table_lookup(
        table, ANGLES, SPEEDS, fold_angle(hours.direction_deg, bearing_deg), hours.wind_m_s.to_numpy(dtype=float)
    )
    return np.asarray(rise, dtype=float)


def exceedance_hours(temperature_c: Any, rise_k: Any, limit_c: float) -> float:
    """Mean annual hours with intake air above ``limit_c``."""
    hot = np.asarray(temperature_c, dtype=float) + rise_k > limit_c
    return float(hot.mean() * HOURS_PER_YEAR)


def chiller_free_density(
    plant: DryPlant,
    hours: pd.DataFrame,
    layout: Callable[[float], Array],
    hours_allowed: float,
    bearing_deg: float = 0.0,
    closure: IntakeClosure | None = None,
    bounds: tuple[float, float] = DOMAIN["heat_density"],
) -> DensityLimit:
    """Largest density for which annual exceedance stays within ``hours_allowed``.

    ``layout`` returns the array for a heat density in W m-2. Exceedance rises with density, so bisection applies.
    """
    record = hours.dropna(subset=["t_c", "wind_m_s", "direction_deg"])
    temperature = record.t_c.to_numpy(dtype=float)
    base = exceedance_hours(temperature, 0.0, plant.limit_c)

    def excess(q: float) -> float:
        return exceedance_hours(temperature, hourly_rise(layout(q), record, bearing_deg, closure), plant.limit_c)

    if base > hours_allowed:
        return DensityLimit(0.0, base, base, False)
    low, high = bounds
    if excess(high) <= hours_allowed:
        return DensityLimit(None, excess(high), base, True)
    if excess(low) > hours_allowed:
        return DensityLimit(low, excess(low), base, False)
    for _ in range(18):
        middle = float(np.sqrt(low * high))
        low, high = (middle, high) if excess(middle) <= hours_allowed else (low, middle)
    return DensityLimit(low, excess(low), base, True)


def hazard_rate(temperature_c: Any, limit_c: float, width_k: float = 1.0) -> float:
    """lambda(T_b) = -d ln S / dT of the temperature record, from the ratio of survival counts over ``width_k``."""
    t = np.asarray(temperature_c, dtype=float)
    above, below = np.count_nonzero(t > limit_c + width_k / 2), np.count_nonzero(t > limit_c - width_k / 2)
    if above == 0:
        raise DomainError("no observations above the limit")
    return float(np.log(below / above) / width_k)


def row_of_blocks(array: Array, count: int, spacing_m: float) -> Campus:
    """Blocks in a line along the wind from the north, with edge-to-edge spacing."""
    step = array.length_m + spacing_m
    return Campus(tuple(Block(array, 0.0, -n * step) for n in range(count)))


def consolidation_change(
    array: Array,
    count: int,
    spacing_m: float,
    wind_m_s: float,
    closure: IntakeClosure | None = None,
    wake: WakeClosure | None = None,
    superposition: Superposition = "pooled",
) -> dict[str, float]:
    """Change of heat-weighted rise when ``count`` blocks in line are merged, THEORY Eq. (17).

    The merged array has the same width, heat density and total heat, so its length is ``count`` times larger.
    Negative values favour consolidation.
    """
    ambient = Ambient(wind_m_s=wind_m_s)
    split = campus_rise(row_of_blocks(array, count, spacing_m), ambient, closure, wake, superposition)
    merged = replace(array, length_m=array.length_m * count, heat_w=array.heat_w * count)
    single = float(campus_rise(Campus((Block(array, 0.0, 0.0),)), ambient, closure, wake)[0])
    whole = float(campus_rise(Campus((Block(merged, 0.0, 0.0),)), ambient, closure, wake)[0])
    return {
        "dispersed_k": float(split.mean()),
        "merged_k": whole,
        "net_k": whole - float(split.mean()),
        "self_change_k": whole - single,
        "downwind_avoided_k": float(split.mean()) - single,
    }
