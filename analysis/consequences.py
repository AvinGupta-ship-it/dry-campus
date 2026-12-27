"""Common inputs of experiments E17 to E22: climates, archetypes, posterior draws."""

from __future__ import annotations

import json
from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
import pandas as pd
from drywake.climate import fill_calms, transfer_wind
from drywake.intake import IntakeClosure, closure_samples, default_closure, rise_table
from drywake.limits import ANGLES, SPEEDS, fold_angle, table_lookup
from drywake.types import Array

from common import PROCESSED, RESULTS, STATIONS

BLOCK_WIDTH = 60.0


@dataclass(frozen=True)
class Case:
    """Representative campus. The published total fixes only the heat scale and the climate."""

    key: str
    title: str
    climate: str
    site_mw: float
    bearing_deg: float = 0.0


CASES = (
    Case("R1", "Sonoran colocation campus", "Phoenix", 220.0),
    Case("R2", "North-central Texas campus", "Waco", 400.0),
    Case("R3", "Central Illinois campus", "Springfield", 600.0),
)


def compound(q_w_m2: float, length: float = 63.0, width: float = 63.0, roof: float = 0.0, lane: float = 4.5, rise: float = 12.0,
             intake: float = 2.0) -> Array:  # fmt: skip
    """Array of the class simulated in campaign C1."""
    return Array(length, width, q_w_m2 * length * width, rise, roof, 4.5 / (4.5 + lane), intake, lane, "roof" if roof else "yard")


def climate(name: str, seed: int = 0) -> pd.DataFrame:
    """Hours with temperature and wind; calms are filled; wind is moved to a site of roughness 0.1 m."""
    hours = pd.read_parquet(PROCESSED / f"climate_{STATIONS[name]}.parquet").dropna(subset=["t_c", "wind_m_s"])
    hours = fill_calms(hours, np.random.default_rng(seed))
    hours["wind_station"] = hours.wind_m_s
    hours["wind_m_s"] = transfer_wind(hours.wind_m_s.to_numpy(), 10.0, 10.0, 0.03, 0.1)
    return hours


def summaries() -> dict[str, dict]:
    return {r["climate"]: r for r in json.loads((RESULTS / "climate_summary.json").read_text())}


def draws(n: int, seed: int = 0) -> Iterator[tuple[IntakeClosure, float]]:
    """Posterior draws of the closure, each with a log-normal model error common to all predictions of the draw.

    The size of the error is the one found on the runs that were set aside.
    """
    stored = closure_samples()
    rng = np.random.default_rng(seed)
    sd = prediction_sd()
    for k in rng.integers(0, len(stored), n):
        yield stored[int(k)], float(np.exp(sd * rng.standard_normal()))


def prediction_sd() -> float:
    from drywake.intake import prediction_error

    return prediction_error()


def lookup(array: Array, closure: IntakeClosure, hours: pd.DataFrame, bearing: float = 0.0) -> np.ndarray:
    table = rise_table(array, closure, ANGLES, SPEEDS)
    return np.asarray(table_lookup(table, ANGLES, SPEEDS, fold_angle(hours.direction_deg, bearing), hours.wind_m_s.to_numpy()))


__all__ = ["CASES", "Case", "climate", "compound", "default_closure", "draws", "lookup", "prediction_sd", "summaries"]
