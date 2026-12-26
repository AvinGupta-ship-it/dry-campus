"""Dimensionless groups and scales of THEORY section 1."""

from __future__ import annotations

from typing import Any

import numpy as np

from .types import GRAVITY, RHO_CP, Array

REFERENCE_TEMPERATURE_K = 313.0
GBETA = GRAVITY / REFERENCE_TEMPERATURE_K


def buoyancy_velocity(array: Array, gbeta: float = GBETA) -> float:
    """u_B = (g beta sigma L)^(1/3)."""
    return float((gbeta * array.heat_density / RHO_CP * array.length_m) ** (1 / 3))


def buoyancy_ratio(array: Array, wind_m_s: Any) -> Any:
    """Lambda = u_B / U."""
    return buoyancy_velocity(array) / np.asarray(wind_m_s, dtype=float)


def wake_parameter(array: Array, wind_m_s: Any) -> Any:
    """F** = Lambda^3 / pi, the buoyancy flux of the array over pi U^3 W."""
    return buoyancy_ratio(array, wind_m_s) ** 3 / np.pi


def discharge_ratio(array: Array, wind_m_s: Any) -> Any:
    """K = U / w0."""
    return np.asarray(wind_m_s, dtype=float) / array.discharge_m_s


def array_froude(array: Array, gbeta: float = GBETA) -> float:
    """Fr_a = w0 / (g beta dT0 phi L)^(1/2)."""
    return float(array.discharge_m_s / np.sqrt(gbeta * array.air_rise_k * array.discharge_fraction * array.length_m))


def ventilation_number(array: Array, wind_m_s: Any) -> Any:
    """N_v = w_s L / (U h_c)."""
    return array.demand_m_s * array.length_m / (np.asarray(wind_m_s, dtype=float) * array.intake_height_m)


def buoyancy_temperature(array: Array) -> float:
    """theta_B = sigma L / (h_c u_B)."""
    sigma = array.heat_density / RHO_CP
    return sigma * array.length_m / (array.intake_height_m * buoyancy_velocity(array))
