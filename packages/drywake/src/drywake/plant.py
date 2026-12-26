"""Cooling plants whose performance depends on intake temperature."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Protocol, runtime_checkable

import numpy as np

from .errors import DomainError

CP_WATER = 4186.0


@runtime_checkable
class CoolingPlant(Protocol):
    """Electrical power and capacity as functions of cooling load and intake temperature."""

    def power_w(self, load_w: float, t_intake_k: Any) -> Any: ...

    def capacity_w(self, t_intake_k: Any) -> Any: ...


def _curve(c: tuple[float, ...], x: Any, y: Any) -> Any:
    return c[0] + c[1] * x + c[2] * x**2 + c[3] * y + c[4] * y**2 + c[5] * x * y


CAPACITY_CURVE = (1.043383, 0.040707, 0.000451, -0.004151, -8.9e-05, -0.000347)
INPUT_CURVE = (0.596191, -0.00995, 0.000789, 0.000451, 0.000487, -0.000762)
"""Air-cooled chiller curves of ASHRAE 90.1 path A in OpenStudio Standards; both arguments in degrees Celsius."""


@dataclass(frozen=True)
class AirCooledChiller:
    """Group of identical air-cooled chillers at full load on the units in service.

    ``cop_rated`` is the coefficient of performance, condenser fans included, at 6.7 °C water and 35 °C air.
    ``slope`` scales the temperature dependence of the input curve about the rating point.
    """

    rated_capacity_w: float
    cop_rated: float = 3.0
    water_c: float = 18.0
    slope: float = 1.0
    pump_fraction: float = 0.01
    air_range_c: tuple[float, float] = (12.7, 51.7)

    def _air(self, t_intake_k: Any) -> Any:
        air = np.asarray(t_intake_k, dtype=float) - 273.15
        if np.any(air > self.air_range_c[1] + 1e-9):
            raise DomainError(f"intake air above {self.air_range_c[1]} °C is outside the chiller curves")
        return np.maximum(air, self.air_range_c[0])

    def specific_power(self, t_intake_k: Any) -> Any:
        """Electrical power per unit cooling load."""
        air = self._air(t_intake_k)
        reference = _curve(INPUT_CURVE, self.water_c, 35.0)
        ratio = reference + self.slope * (_curve(INPUT_CURVE, self.water_c, air) - reference)
        return ratio / self.cop_rated + self.pump_fraction

    def power_w(self, load_w: float, t_intake_k: Any) -> Any:
        return load_w * self.specific_power(t_intake_k)

    def capacity_w(self, t_intake_k: Any) -> Any:
        return self.rated_capacity_w * _curve(CAPACITY_CURVE, self.water_c, self._air(t_intake_k))

    @property
    def maximum_intake_k(self) -> float:
        return self.air_range_c[1] + 273.15


@dataclass(frozen=True)
class DryCooler:
    """Water-to-air coil with variable-speed fans, supplying ``supply_c`` at the design load.

    The coil is described by its approach at the design condition: at full fan speed and ``design_load_w`` it returns
    water ``approach_k`` above the intake air. Effectiveness follows the counterflow relation at constant conductance.
    """

    design_load_w: float
    supply_c: float = 40.0
    water_rise_k: float = 10.0
    approach_k: float = 6.0
    air_rise_k: float = 12.0
    fan_specific_power: float = 0.02
    minimum_speed: float = 0.3

    def __post_init__(self) -> None:
        if self.approach_k <= 0 or self.air_rise_k >= self.water_rise_k + self.approach_k:
            raise DomainError("the coil needs a positive approach and an air outlet below the water inlet")

    @property
    def _design(self) -> tuple[float, float]:
        """Water and air capacity rates."""
        return self.design_load_w / self.water_rise_k, self.design_load_w / self.air_rise_k

    @property
    def conductance_w_k(self) -> float:
        cold, hot = self.approach_k, self.water_rise_k + self.approach_k - self.air_rise_k
        mean = cold if abs(cold - hot) < 1e-9 else (cold - hot) / np.log(cold / hot)
        return self.design_load_w / float(mean)

    @property
    def limit_k(self) -> float:
        """Intake temperature above which the supply temperature cannot be held at the design load."""
        return self.supply_c - self.approach_k + 273.15

    def _heat(self, speed: Any, t_intake_k: Any, load_w: float) -> Any:
        water, air_full = self._design
        air = air_full * np.asarray(speed, dtype=float)
        low, high = np.minimum(water, air), np.maximum(water, air)
        ntu, ratio = self.conductance_w_k * np.asarray(speed, dtype=float) ** 0.4 / low, low / high
        exponent = np.exp(-ntu * (1 - ratio))
        with np.errstate(invalid="ignore", divide="ignore"):
            effectiveness = np.where(np.abs(1 - ratio) < 1e-6, ntu / (1 + ntu), (1 - exponent) / (1 - ratio * exponent))
        inlet = self.supply_c + 273.15 + load_w / water
        return effectiveness * low * np.maximum(inlet - np.asarray(t_intake_k, dtype=float), 0.0)

    def speed(self, load_w: float, t_intake_k: Any) -> Any:
        """Fan speed that delivers the load, limited to the range of the drive."""
        t = np.asarray(t_intake_k, dtype=float)
        low, high = np.full(t.shape, self.minimum_speed), np.ones(t.shape)
        for _ in range(40):
            middle = (low + high) / 2
            enough = self._heat(middle, t, load_w) >= load_w
            high, low = np.where(enough, middle, high), np.where(enough, low, middle)
        return high

    def power_w(self, load_w: float, t_intake_k: Any) -> Any:
        return self.design_load_w * self.fan_specific_power * self.speed(load_w, t_intake_k) ** 3

    def capacity_w(self, t_intake_k: Any) -> Any:
        """Largest load that can be cooled to the supply temperature at the design water flow."""
        t = np.asarray(t_intake_k, dtype=float)
        low, high = np.zeros(t.shape), np.full(t.shape, 5 * self.design_load_w)
        for _ in range(60):
            middle = (low + high) / 2
            enough = np.vectorize(lambda load, ti: float(self._heat(1.0, ti, load)) >= load)(middle, t)
            low, high = np.where(enough, middle, low), np.where(enough, high, middle)
        return low


@dataclass(frozen=True)
class HybridPlant:
    """Dry cooler followed by trim chillers that remove the load the coil cannot carry."""

    cooler: DryCooler
    trim: AirCooledChiller

    def split(self, load_w: float, t_intake_k: Any) -> tuple[Any, Any]:
        """Load carried by the coil and by the chillers."""
        coil = np.minimum(self.cooler._heat(1.0, t_intake_k, load_w), load_w)
        return coil, load_w - coil

    def power_w(self, load_w: float, t_intake_k: Any) -> Any:
        _, rest = self.split(load_w, t_intake_k)
        return self.cooler.power_w(load_w, t_intake_k) + rest * self.trim.specific_power(t_intake_k)

    def capacity_w(self, t_intake_k: Any) -> Any:
        return self.cooler.capacity_w(t_intake_k) + self.trim.capacity_w(t_intake_k)
