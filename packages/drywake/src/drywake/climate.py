"""Hourly surface observations: reading, quality control, height transfer, stability, extremes, resampling."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from .errors import DomainError, ProvenanceError

GOOD_FLAGS = ("1", "5")
SUMMER = (6, 7, 8, 9)
CALM_LIMIT_M_S = 1.5
"""Speeds below the reporting threshold of the anemometers appear as zero."""


@dataclass(frozen=True)
class Climate:
    """Hourly record. Columns: ``t_c``, ``dew_c``, ``wind_m_s``, ``direction_deg``, ``ceiling_m``, ``calm``; UTC index."""

    station_id: str
    latitude: float
    longitude: float
    hours: pd.DataFrame

    @property
    def complete(self) -> pd.DataFrame:
        """Hours with temperature and wind speed."""
        return self.hours.dropna(subset=["t_c", "wind_m_s"])

    def years(self, minimum: float = 0.9) -> list[int]:
        """Years whose June, July, August and September each hold at least ``minimum`` of their hours."""
        good = self.complete
        count = good.groupby([good.index.year, good.index.month]).size()
        out = []
        for year in sorted(set(good.index.year)):
            share = [count.get((year, m), 0) / (24 * pd.Timestamp(year, m, 1).days_in_month) for m in SUMMER]
            if min(share) >= minimum:
                out.append(int(year))
        return out


def _split(column: pd.Series, width: int) -> pd.DataFrame:
    return column.fillna("").str.split(",", expand=True).reindex(columns=range(width)).fillna("")


def parse_isd(raw: pd.DataFrame) -> pd.DataFrame:
    """Convert NOAA Global Hourly rows to physical units, keeping values with quality flags 1 and 5 only."""
    needed = {"STATION", "DATE", "REPORT_TYPE", "TMP", "WND"}
    if not needed <= set(raw.columns):
        raise ProvenanceError(f"missing columns: {sorted(needed - set(raw.columns))}")
    raw = raw[raw.REPORT_TYPE.str.strip() == "FM-15"]
    tmp, wnd = _split(raw.TMP, 2), _split(raw.WND, 5)
    dew = _split(raw.DEW, 2) if "DEW" in raw else pd.DataFrame("", index=raw.index, columns=range(2))
    cig = _split(raw.CIG, 2) if "CIG" in raw else pd.DataFrame("", index=raw.index, columns=range(2))

    def number(value: pd.Series, flag: pd.Series | None, missing: float, scale: float) -> np.ndarray:
        x = pd.to_numeric(value, errors="coerce").to_numpy(dtype=float)
        bad = (np.abs(x) >= missing) | (~flag.isin(GOOD_FLAGS).to_numpy() if flag is not None else False)
        kept: np.ndarray = np.where(bad, np.nan, x / scale)
        return kept

    calm = (wnd[2] == "C").to_numpy()
    out = pd.DataFrame(
        {
            "t_c": number(tmp[0], tmp[1], 9999, 10.0),
            "dew_c": number(dew[0], dew[1], 9999, 10.0),
            "wind_m_s": number(wnd[3], wnd[4], 9999, 10.0),
            "direction_deg": number(wnd[0], wnd[1], 999, 1.0),
            "ceiling_m": number(cig[0], cig[1], 99999, 1.0),
            "calm": calm,
        },
        index=pd.DatetimeIndex(pd.to_datetime(raw.DATE.to_numpy()), tz="UTC"),
    )
    out.loc[out.calm, "direction_deg"] = np.nan
    out.loc[(out.t_c < -60) | (out.t_c > 60), "t_c"] = np.nan
    out.loc[out.wind_m_s > 60, "wind_m_s"] = np.nan
    return out


def to_hourly(observations: pd.DataFrame) -> pd.DataFrame:
    """One record per hour: the observation nearest to the hour, at most 30 minutes away. Gaps stay missing."""
    obs = observations[~observations.index.duplicated()].sort_index()
    hour = obs.index.round("h")
    distance = np.abs((obs.index - hour).total_seconds())
    order = np.lexsort((distance, hour.asi8))
    picked = obs.iloc[order]
    picked.index = hour[order]
    picked = picked[~picked.index.duplicated()]
    return picked.asfreq("h")


def read_isd(paths: Sequence[str | Path], latitude: float, longitude: float) -> Climate:
    """Read yearly files of one station."""
    frames = [pd.read_csv(p, dtype=str) for p in paths]
    if not frames:
        raise ProvenanceError("no files given")
    raw = pd.concat(frames, ignore_index=True)
    stations = raw.STATION.unique()
    if len(stations) != 1:
        raise ProvenanceError(f"files belong to several stations: {list(stations)}")
    return Climate(str(stations[0]), latitude, longitude, to_hourly(parse_isd(raw)))


def fill_calms(hours: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Replace calms by speeds uniform below the reporting threshold and random directions."""
    out = hours.copy()
    still = out.calm.fillna(False).astype(bool) | (out.wind_m_s < 0.2)
    out.loc[still, "wind_m_s"] = rng.uniform(0.1, CALM_LIMIT_M_S, int(still.sum()))
    lost = out.direction_deg.isna() & out.wind_m_s.notna()
    out.loc[lost, "direction_deg"] = rng.uniform(0, 360, int(lost.sum()))
    return out


def transfer_wind(
    speed: Any,
    from_m: float,
    to_m: float,
    roughness_from_m: float = 0.03,
    roughness_to_m: float = 0.1,
    blending_m: float = 60.0,
) -> Any:
    """Move a neutral logarithmic wind speed to another height and roughness through a common blending height."""
    if min(from_m, to_m) <= max(roughness_from_m, roughness_to_m):
        raise DomainError("heights must exceed the roughness length")
    aloft = np.asarray(speed) * np.log(blending_m / roughness_from_m) / np.log(from_m / roughness_from_m)
    return aloft * np.log(to_m / roughness_to_m) / np.log(blending_m / roughness_to_m)


def solar_elevation(times: pd.DatetimeIndex, latitude: float, longitude: float) -> np.ndarray:
    """Solar elevation in degrees (low-precision formula, error below 0.5 degrees)."""
    utc = times.tz_convert("UTC")
    hour = utc.hour + utc.minute / 60
    gamma = 2 * np.pi / 365.25 * (utc.day_of_year - 1 + (hour - 12) / 24)
    equation = 229.18 * (
        0.000075
        + 0.001868 * np.cos(gamma)
        - 0.032077 * np.sin(gamma)
        - 0.014615 * np.cos(2 * gamma)
        - 0.040849 * np.sin(2 * gamma)
    )
    declination = (
        0.006918
        - 0.399912 * np.cos(gamma)
        + 0.070257 * np.sin(gamma)
        - 0.006758 * np.cos(2 * gamma)
        + 0.000907 * np.sin(2 * gamma)
        - 0.002697 * np.cos(3 * gamma)
        + 0.00148 * np.sin(3 * gamma)
    )
    angle = np.deg2rad((hour * 60 + equation + 4 * longitude) / 4 - 180)
    phi = np.deg2rad(latitude)
    sine = np.sin(phi) * np.sin(declination) + np.cos(phi) * np.cos(declination) * np.cos(angle)
    return np.asarray(np.rad2deg(np.arcsin(np.clip(sine, -1, 1))))


def stability_class(hours: pd.DataFrame, elevation_deg: np.ndarray) -> np.ndarray:
    """Turner classes 1 (extremely unstable) to 7 (extremely stable) from wind, solar elevation and ceiling."""
    insolation = np.select([elevation_deg > 60, elevation_deg > 35, elevation_deg > 15, elevation_deg > 0], [4, 3, 2, 1], 0)
    ceiling = hours.ceiling_m.to_numpy(dtype=float)
    low = np.nan_to_num(ceiling, nan=22000.0) < 2134
    middle = (np.nan_to_num(ceiling, nan=22000.0) >= 2134) & (np.nan_to_num(ceiling, nan=22000.0) < 4877)
    net = np.where(elevation_deg > 0, np.clip(insolation - 2 * low - 1 * middle, 1, 4), np.where(low, 0, -2))
    net = np.where((elevation_deg > 0) & low & (np.nan_to_num(ceiling, nan=22000.0) < 1000) & (insolation <= 2), 0, net)
    knots = hours.wind_m_s.to_numpy(dtype=float) / 0.514444
    edges = np.array([1.5, 3.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5])
    row = np.searchsorted(edges, np.nan_to_num(knots, nan=10.0))
    table = {
        4: [1, 1, 1, 2, 2, 2, 3, 3, 3, 4],
        3: [1, 2, 2, 2, 2, 3, 3, 3, 3, 4],
        2: [2, 2, 2, 3, 3, 3, 3, 4, 4, 4],
        1: [3, 3, 3, 4, 4, 4, 4, 4, 4, 4],
        0: [4] * 10,
        -2: [7, 7, 6, 6, 5, 5, 4, 4, 4, 4],
    }
    out = np.full(len(row), 4)
    for index, values in table.items():
        mask = net == index
        out[mask] = np.asarray(values)[row[mask]]
    return out


@dataclass(frozen=True)
class ReturnValue:
    """Return value of annual maxima from a generalized extreme value fit."""

    value: float
    low: float
    high: float
    shape: float
    years: int


def return_value(maxima: Sequence[float], period: float = 20.0, level: float = 0.95) -> ReturnValue:
    """Return value with a profile-likelihood interval. The shape is limited to [-0.4, 0.2] (bounded to weakly heavy)."""
    x = np.asarray(maxima, dtype=float)
    if len(x) < 10:
        raise DomainError("at least ten annual maxima are needed")
    reduced = -np.log(-np.log(1 - 1 / period))

    def negative(params: np.ndarray, target: float) -> float:
        log_scale, xi = float(params[0]), float(params[1])
        if not -0.4 <= xi <= 0.2:
            return 1e6
        flat = abs(xi) < 1e-6
        quantile = reduced if flat else np.expm1(xi * reduced) / xi
        z = (x - target) * np.exp(-log_scale) + quantile
        if flat:
            y = z
        else:
            inner = 1 + xi * z
            if np.any(inner <= 0):
                return 1e6
            y = np.log(inner) / xi
        return float(len(x) * log_scale + np.sum((1 + xi) * y + np.exp(-y)))

    def profile(target: float) -> tuple[float, float]:
        fits = [
            minimize(negative, (np.log(x.std() * s), xi0), args=(target,), method="Nelder-Mead")
            for s in (0.6, 1.0)
            for xi0 in (-0.15, 0.0)
        ]
        best = min(fits, key=lambda f: f.fun)
        return float(best.fun), float(best.x[1])

    grid = np.linspace(np.quantile(x, 0.75), x.max() + 3 * x.std(), 70)
    curve = np.array([profile(z) for z in grid])
    i = int(np.argmin(curve[:, 0]))
    from scipy.stats import chi2

    inside = grid[curve[:, 0] <= curve[i, 0] + chi2.ppf(level, 1) / 2]
    return ReturnValue(float(grid[i]), float(inside.min()), float(inside.max()), float(curve[i, 1]), len(x))


def annual_maxima(climate: Climate, column: str = "t_c") -> pd.Series:
    """Annual maxima over years with complete summers."""
    keep = climate.complete[climate.complete.index.year.isin(climate.years())]
    return keep.groupby(keep.index.year)[column].max()


def year_resamples(years: Iterable[int], n: int, rng: np.random.Generator) -> np.ndarray:
    """Bootstrap samples of whole years, shape (n, number of years)."""
    values = np.asarray(list(years))
    return rng.choice(values, (n, len(values)))


def stationary_bootstrap(n: int, mean_block: float, rng: np.random.Generator) -> np.ndarray:
    """Index sequence of the stationary bootstrap (Politis and Romano, 1994) with geometric block lengths."""
    if not 1 <= mean_block <= n:
        raise DomainError("mean block length must lie between 1 and the series length")
    new = rng.random(n) < 1 / mean_block
    new[0] = True
    starts = rng.integers(0, n, n)
    block = np.maximum.accumulate(np.where(new, np.arange(n), 0))
    index: np.ndarray = (starts[block] + np.arange(n) - block) % n
    return index
