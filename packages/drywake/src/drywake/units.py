"""Conversions between interface units and SI, with checks on magnitude."""

from __future__ import annotations

from typing import Any

import numpy as np

from .errors import UnitError

ZERO_CELSIUS = 273.15
_FACTORS = {
    "W": 1.0,
    "kW": 1e3,
    "MW": 1e6,
    "GW": 1e9,
    "ton": 3516.853,
    "W/m2": 1.0,
    "kW/m2": 1e3,
    "m": 1.0,
    "ft": 0.3048,
    "m2": 1.0,
    "ha": 1e4,
    "acre": 4046.8564224,
    "m3/s": 1.0,
    "cfm": 4.719474432e-4,
    "m/s": 1.0,
    "mph": 0.44704,
    "knot": 0.514444444,
    "km/h": 1 / 3.6,
    "Pa": 1.0,
    "hPa": 100.0,
    "inHg": 3386.389,
}


def to_si(value: Any, unit: str) -> Any:
    """Convert to the SI unit of the same quantity. Temperatures use ``to_kelvin``."""
    try:
        return np.asarray(value, dtype=float) * _FACTORS[unit] if np.ndim(value) else float(value) * _FACTORS[unit]
    except KeyError as error:
        raise UnitError(f"unknown unit {unit!r}") from error


def from_si(value: Any, unit: str) -> Any:
    """Convert from SI to ``unit``."""
    try:
        return np.asarray(value, dtype=float) / _FACTORS[unit] if np.ndim(value) else float(value) / _FACTORS[unit]
    except KeyError as error:
        raise UnitError(f"unknown unit {unit!r}") from error


def to_kelvin(value: Any, unit: str = "C") -> Any:
    """Convert a temperature, not a temperature difference, to kelvin."""
    match unit:
        case "K":
            return value
        case "C":
            return value + ZERO_CELSIUS
        case "F":
            return (value - 32.0) / 1.8 + ZERO_CELSIUS
    raise UnitError(f"unknown temperature unit {unit!r}")


def from_kelvin(value: Any, unit: str = "C") -> Any:
    """Convert a temperature from kelvin."""
    match unit:
        case "K":
            return value
        case "C":
            return value - ZERO_CELSIUS
        case "F":
            return (value - ZERO_CELSIUS) * 1.8 + 32.0
    raise UnitError(f"unknown temperature unit {unit!r}")


def require(name: str, value: float, low: float, high: float, hint: str = "") -> float:
    """Reject a value whose magnitude is implausible for its SI unit."""
    if not np.isfinite(value) or not low <= value <= high:
        raise UnitError(f"{name} = {value:g} is outside [{low:g}, {high:g}] in SI units. {hint}".strip())
    return float(value)
