"""Data types shared by the models."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

from .units import require

RHO_CP = 1107.0
"""Volumetric heat capacity of air at 313 K and 100 kPa, J m-3 K-1."""
GRAVITY = 9.81
Mounting = Literal["yard", "roof"]
Regime = Literal["edge", "interior-buoyant", "interior-momentum", "passive"]


@dataclass(frozen=True)
class Array:
    """Rectangular heat-rejection array.

    ``length_m`` is measured along the wind when the wind direction relative to the array is zero.
    ``height_m`` is the height of the surface on which the units stand; it is zero for a yard.
    """

    length_m: float
    width_m: float
    heat_w: float
    air_rise_k: float = 12.0
    height_m: float = 0.0
    discharge_fraction: float = 0.5
    intake_height_m: float = 1.5
    lane_width_m: float = 4.5
    mounting: Mounting = "yard"

    def __post_init__(self) -> None:
        require("length_m", self.length_m, 5.0, 2000.0)
        require("width_m", self.width_m, 5.0, 2000.0)
        require("air_rise_k", self.air_rise_k, 2.0, 40.0)
        require("discharge_fraction", self.discharge_fraction, 0.05, 0.95)
        require("height_m", self.height_m, 0.0, 60.0)
        if self.heat_w:
            require(
                "heat density",
                self.heat_w / (self.length_m * self.width_m),
                200.0,
                2e5,
                "Heat must be given in watts and dimensions in metres.",
            )

    @property
    def area_m2(self) -> float:
        return self.length_m * self.width_m

    @property
    def heat_density(self) -> float:
        """Heat rate over plan area, W m-2."""
        return self.heat_w / self.area_m2

    @property
    def airflow_m3_s(self) -> float:
        return self.heat_w / (RHO_CP * self.air_rise_k)

    @property
    def demand_m_s(self) -> float:
        """Airflow per unit plan area."""
        return self.airflow_m3_s / self.area_m2

    @property
    def discharge_m_s(self) -> float:
        return self.demand_m_s / self.discharge_fraction


@dataclass(frozen=True)
class Ambient:
    """Undisturbed atmosphere. ``wind_m_s`` is the speed 10 m above the surface that carries the array."""

    temperature_k: float = 313.0
    wind_m_s: float = 5.0
    direction_deg: float = 0.0
    pressure_pa: float = 100_000.0
    inv_obukhov_1_m: float = 0.0
    roughness_m: float = 0.1

    def __post_init__(self) -> None:
        require("temperature_k", self.temperature_k, 220.0, 335.0, "Use kelvin.")
        require("wind_m_s", self.wind_m_s, 0.0, 40.0)
        require("pressure_pa", self.pressure_pa, 6e4, 1.1e5, "Use pascals.")


@dataclass(frozen=True)
class IntakeRise:
    """Temperature rise at the unit intakes above the undisturbed air."""

    mean_k: float
    worst_k: float
    std_k: float
    regime: Regime
    extrapolated: bool


@dataclass(frozen=True)
class Block:
    """Array placed on a site. Coordinates are of its centre; ``bearing_deg`` is the azimuth of its length axis."""

    array: Array
    east_m: float
    north_m: float
    bearing_deg: float = 0.0
    name: str = ""


@dataclass(frozen=True)
class Campus:
    """Set of blocks."""

    blocks: tuple[Block, ...] = field(default_factory=tuple)

    @property
    def heat_w(self) -> float:
        return sum(b.array.heat_w for b in self.blocks)
