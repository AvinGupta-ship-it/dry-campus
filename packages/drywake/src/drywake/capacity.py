"""Usable IT power at a fixed site power limit, THEORY section 6."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

import numpy as np

from .errors import DomainError
from .plant import CoolingPlant


@dataclass(frozen=True)
class Site:
    """Electrical boundary of a campus.

    ``overhead`` is non-cooling electrical power per unit IT power; ``indoor_overhead`` is the part released indoors.
    ``array_heat_fraction`` is the share of site power that reaches the heat-rejection arrays.
    """

    power_w: float
    overhead: float = 0.08
    indoor_overhead: float = 0.04
    array_heat_fraction: float = 0.95

    def __post_init__(self) -> None:
        if not 0 <= self.indoor_overhead <= self.overhead:
            raise DomainError("indoor overhead must lie between zero and the total overhead")
        if not 0 < self.array_heat_fraction <= 1:
            raise DomainError("the array heat fraction must lie in (0, 1]")

    @property
    def array_heat_w(self) -> float:
        """Heat reaching the arrays when the electrical limit binds, Q_r = chi C."""
        return self.array_heat_fraction * self.power_w


@dataclass(frozen=True)
class CapacityResult:
    """Usable IT power and the constraint that sets it."""

    it_power_w: float
    cooling_power_w: float
    binding: Literal["site power", "cooling capacity"]
    pue: float


def _specific(plant: CoolingPlant, t_intake_k: Any, load_w: float) -> Any:
    return np.asarray(plant.power_w(load_w, t_intake_k), dtype=float) / load_w


def power_limited_it(site: Site, plant: CoolingPlant, t_intake_k: Any, load_hint_w: float | None = None) -> Any:
    """IT power at the electrical limit. Exact when cooling power is proportional to load, otherwise iterated."""
    load = load_hint_w or site.power_w * (1 + site.indoor_overhead) / 1.3
    omega = _specific(plant, t_intake_k, load)
    it = site.power_w / (1 + site.overhead + (1 + site.indoor_overhead) * omega)
    return it


def usable_it_power(site: Site, plant: CoolingPlant, t_intake_k: float) -> CapacityResult:
    """Largest IT power that satisfies the electrical limit and the thermal capacity limit."""
    it = float(power_limited_it(site, plant, t_intake_k))
    for _ in range(60):
        update = float(power_limited_it(site, plant, t_intake_k, it * (1 + site.indoor_overhead)))
        if abs(update - it) <= 1e-12 * it:
            break
        it = update
    thermal = float(plant.capacity_w(t_intake_k)) / (1 + site.indoor_overhead)
    binding: Literal["site power", "cooling capacity"] = "site power"
    if thermal < it:
        it, binding = thermal, "cooling capacity"
    cooling = float(plant.power_w(it * (1 + site.indoor_overhead), t_intake_k))
    return CapacityResult(it, cooling, binding, (it * (1 + site.overhead) + cooling) / it)


def capacity_loss(site: Site, plant: CoolingPlant, t_ambient_k: Any, rise_k: Any) -> Any:
    """Fractional loss of IT power at the electrical limit caused by an intake temperature rise, THEORY Eq. (14)."""
    base = power_limited_it(site, plant, t_ambient_k)
    return 1 - power_limited_it(site, plant, np.asarray(t_ambient_k) + rise_k) / base


def input_sensitivity(plant: CoolingPlant, t_intake_k: float, load_w: float = 1e6, step: float = 0.05) -> float:
    """s_E, the relative change of specific cooling power per kelvin of intake temperature."""
    a, b = (float(_specific(plant, t_intake_k + d, load_w)) for d in (-step, step))
    return float(np.log(b / a) / (2 * step))


def heat_balance(site: Site, plant: CoolingPlant, it_w: float, t_intake_k: float) -> dict[str, float]:
    """Electrical power in and heat out by route, W. The two sums are equal in steady state."""
    load = it_w * (1 + site.indoor_overhead)
    cooling = float(plant.power_w(load, t_intake_k))
    yard = it_w * (site.overhead - site.indoor_overhead)
    return {
        "it": it_w,
        "indoor_overhead": it_w * site.indoor_overhead,
        "yard_overhead": yard,
        "cooling": cooling,
        "electricity_in": it_w * (1 + site.overhead) + cooling,
        "heat_to_array": load + cooling,
        "heat_other": yard,
    }
