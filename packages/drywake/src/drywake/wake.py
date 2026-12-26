"""Warming downwind of a heat-rejection array, THEORY sections 4 and 5."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
from scipy.special import erf

from .errors import DomainError
from .groups import GBETA
from .intake import _stored, oriented_extent
from .types import RHO_CP, Ambient, Array

Superposition = Literal["linear", "pooled"]


@dataclass(frozen=True)
class WakeClosure:
    """Constants of the wake response exp(-lift F**^power) / (near + growth (x/H)^2 + F**^2 (x/H)^4)^(1/3).

    ``spread`` is the growth rate of the lateral standard deviation; ``roughness_m`` sets the ambient dilution term.
    The defaults are the published fit of Hanna and Chang (1997).
    """

    lift: float = 6.0
    power: float = 0.4
    near: float = 0.037
    growth: float = 0.03
    spread: float = 0.10


PUBLISHED = WakeClosure()


def default_wake() -> WakeClosure:
    """Constants re-estimated from the simulations."""
    return WakeClosure(**_stored()["wake"]["median"])


def source_height(array: Array) -> float:
    """Height of the obstacle formed by the building and the units on it."""
    return array.height_m + 3.0


def response(f_star: Any, x_over_h: Any, closure: WakeClosure = PUBLISHED, *, lofting: bool = True) -> Any:
    """Normalized ground-level concentration C u R^2 / Q on the centreline."""
    f = np.asarray(f_star, dtype=float)
    x = np.asarray(x_over_h, dtype=float)
    lift = np.exp(-closure.lift * f**closure.power) if lofting else 1.0
    growth = f**2 * x**4 if lofting else 0.0
    return lift * (closure.near + closure.growth * np.minimum(x, 50.0) ** 2 + growth) ** (-1 / 3)


def lateral_factor(offset_m: Any, distance_m: Any, width_m: float, closure: WakeClosure) -> Any:
    """Reduction off the centreline for a source of finite width whose edges spread with distance."""
    sigma = np.sqrt(2) * (closure.spread * np.maximum(distance_m, 0.0) + 0.1 * width_m)
    half = width_m / 2
    profile = erf((half - np.abs(offset_m)) / sigma) + erf((half + np.abs(offset_m)) / sigma)
    return profile / (2 * erf(half / sigma))


def wake_rise(
    source: Array,
    ambient: Ambient,
    x_m: Any,
    y_m: Any = 0.0,
    closure: WakeClosure | None = None,
    *,
    buoyancy_scale: Any = 1.0,
    lofting: bool = True,
) -> Any:
    """Air temperature rise at distance ``x_m`` from the downwind edge and ``y_m`` from the centreline."""
    k = closure or default_wake()
    if ambient.wind_m_s <= 0:
        raise DomainError("the wake model needs a positive wind speed")
    x = np.asarray(x_m, dtype=float)
    _, across = oriented_extent(source, ambient.direction_deg)
    height = source_height(source)
    scale = height ** (4 / 3) * min(across, 8 * height) ** (2 / 3)
    f_star = GBETA * source.heat_w / RHO_CP / (np.pi * ambient.wind_m_s**3 * across) * buoyancy_scale
    base = source.heat_w / (RHO_CP * ambient.wind_m_s * scale)
    rise = base * response(f_star, np.maximum(x, 0.0) / height, k, lofting=lofting) * lateral_factor(y_m, x, across, k)
    return np.where(x >= 0, rise, 0.0)


def elasticity(f_star: Any, x_over_h: Any, closure: WakeClosure = PUBLISHED, step: float = 1e-4) -> Any:
    """e = d ln(rise) / d ln(heat) at fixed wind, THEORY Eq. (11)."""
    f = np.asarray(f_star, dtype=float)
    up, down = (np.log(response(f * np.exp(s), x_over_h, closure)) for s in (step, -step))
    return 1 + (up - down) / (2 * step)
