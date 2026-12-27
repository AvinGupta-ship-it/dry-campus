"""Case definition and its text representation."""

from __future__ import annotations

import dataclasses
import hashlib
import json
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import numpy as np

from .errors import CaseError
from .geometry import RHO_CP, Building, Compound, SurfaceSource
from .grid import Grid

KAPPA = 0.4
GRAVITY = 9.81


@dataclass(frozen=True)
class Receptor:
    """Horizontal strip of cells, ``width_m`` across the wind, whose mean temperature rise is recorded."""

    name: str
    x_m: float
    y_m: float
    width_m: float
    z_m: float = 2.0


@dataclass(frozen=True)
class Case:
    """One simulation. Wind blows along +x; ``wind_m_s`` is the speed 10 m above ground."""

    name: str
    grid: Grid
    wind_m_s: float
    roughness_m: float = 0.1
    temperature_k: float = 313.0
    buildings: tuple[Building, ...] = ()
    arrays: tuple[Compound, ...] = ()
    releases: tuple[SurfaceSource, ...] = ()
    receptors: tuple[Receptor, ...] = ()
    buoyancy: bool = True
    closure: Literal["smagorinsky", "amd", "smagorinsky-plain"] = "amd"
    scalar_scheme: Literal["koren", "limited-central"] = "koren"
    prandtl_t: float = 0.5
    courant: float = 1.3
    spin_s: float | None = None
    average_s: float = 240.0
    fringe_fraction: float = 0.2
    surface_heat_flux_w_m2: float = 0.0
    mixed_layer_m: float = 1000.0
    inflow: Literal["turbulent", "smooth"] = "turbulent"
    seed: int = 1
    campaign: str = "V"
    split: str = "validation"

    def __post_init__(self) -> None:
        if self.wind_m_s <= 0:
            raise CaseError("wind speed must be positive; calm is approached with small values")
        if not 0 < self.roughness_m < self.grid.z[0]:
            raise CaseError("roughness length must be positive and below the first cell centre")
        if self.surface_heat_flux_w_m2 < 0:
            raise CaseError("only neutral and convective approach flows are supported")
        if self.surface_heat_flux_w_m2 and self.grid.height_m < 1.3 * self.mixed_layer_m:
            raise CaseError("the domain must extend 30 percent above the mixed layer")
        if self.average_s <= 0:
            raise CaseError("averaging time must be positive")
        for a in self.arrays:
            edge = a.x_m + a.length_m / 2
            if edge > self.grid.nx * self.grid.dx_m * (1 - self.fringe_fraction):
                raise CaseError("an array reaches the fringe zone")

    @property
    def gbeta(self) -> float:
        return GRAVITY / self.temperature_k if self.buoyancy else 0.0

    @property
    def friction_velocity(self) -> float:
        return KAPPA * self.wind_m_s / np.log(10.0 / self.roughness_m)

    def wind_profile(self, z: np.ndarray) -> np.ndarray:
        """Logarithmic mean wind."""
        return self.friction_velocity / KAPPA * np.log(np.maximum(z, 1.01 * self.roughness_m) / self.roughness_m)

    @property
    def surface_kinematic_flux(self) -> float:
        """Surface heat flux over rho c_p, K m s-1."""
        return self.surface_heat_flux_w_m2 / RHO_CP

    @property
    def spin_time(self) -> float:
        """Spin-up after insertion of the arrays: at least 1.3 domain transits at 10 m wind and 90 s."""
        if self.spin_s is not None:
            return self.spin_s
        length = self.grid.nx * self.grid.dx_m
        return float(np.clip(1.3 * length / self.wind_m_s, 90.0, 300.0))

    def to_dict(self) -> dict[str, Any]:
        out = dataclasses.asdict(self)
        grid = {f.name: getattr(self.grid, f.name) for f in dataclasses.fields(Grid) if f.init}
        out["grid"] = grid
        return json.loads(json.dumps(out))

    def digest(self) -> str:
        """SHA-256 of the canonical definition."""
        return hashlib.sha256(json.dumps(self.to_dict(), sort_keys=True).encode()).hexdigest()

    @staticmethod
    def from_dict(data: dict[str, Any]) -> Case:
        d = dict(data)
        kinds = {
            "buildings": Building,
            "arrays": Compound,
            "releases": SurfaceSource,
            "receptors": Receptor,
        }
        try:
            d["grid"] = Grid(**d["grid"])
            for key, kind in kinds.items():
                d[key] = tuple(kind(**item) for item in d.get(key, ()))
            return Case(**d)
        except (KeyError, TypeError) as error:
            raise CaseError(f"invalid case definition: {error}") from error

    @staticmethod
    def from_toml(path: str | Path) -> Case:
        with open(path, "rb") as handle:
            return Case.from_dict(tomllib.load(handle))


@dataclass
class Series:
    """Time series of group means, one column per group."""

    time_step_s: float
    values: np.ndarray
    names: list[str] = field(default_factory=list)
