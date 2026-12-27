"""Pilot climate statistics from NOAA Global Hourly observations, 2021 to 2025.

For each station: wind in the hottest 0.4 percent of hours against all hours, and the factor by
which annual hours above a temperature threshold grow when intake air is 1, 2 or 3 K warmer.
"""

from __future__ import annotations

import sys
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
import pandas as pd

STATIONS = {
    "Phoenix": "72278023183",
    "Waco": "72256013959",
    "Springfield IL": "72439093822",
    "Dallas Fort Worth": "72259003927",
    "San Antonio": "72253012921",
    "Washington Dulles": "72403093738",
    "Chicago O'Hare": "72530094846",
    "Omaha": "72550014942",
    "Columbus": "72428014821",
}
YEARS = range(2021, 2026)
API = "https://www.ncei.noaa.gov/access/services/data/v1?"


def fetch(station: str, year: int, cache: Path) -> pd.DataFrame:
    path = cache / f"{station}_{year}.csv"
    if not path.exists():
        query = urlencode(
            {
                "dataset": "global-hourly",
                "stations": station,
                "startDate": f"{year}-01-01",
                "endDate": f"{year}-12-31",
                "dataTypes": "TMP,WND,DEW",
                "format": "csv",
            }
        )
        path.write_bytes(urlopen(API + query, timeout=300).read())
    return pd.read_csv(path, dtype=str)


def hourly(raw: pd.DataFrame) -> pd.DataFrame:
    raw = raw[raw.REPORT_TYPE.str.strip() == "FM-15"]
    tmp = raw.TMP.str.split(",", expand=True)
    wnd = raw.WND.str.split(",", expand=True)
    out = pd.DataFrame(
        {
            "time": pd.to_datetime(raw.DATE).to_numpy(),
            "t": np.where(tmp[1].isin(["1", "5"]), tmp[0].astype(float) / 10, np.nan),
            "u": np.where(wnd[4].isin(["1", "5"]), wnd[3].astype(float) / 10, np.nan),
            "dir": wnd[0].astype(float).to_numpy(),
        }
    )
    out.loc[out.t > 90, "t"] = np.nan
    out.loc[out.u > 90, "u"] = np.nan
    out.loc[out.dir > 360, "dir"] = np.nan
    return out.set_index("time").resample("1h").first().dropna(subset=["t", "u"])


def main(cache: Path) -> None:
    cache.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, station in STATIONS.items():
        h = hourly(pd.concat([fetch(station, y, cache) for y in YEARS]))
        years = len(h) / 8766
        hot = h[h.t >= h.t.quantile(0.996)]
        ang = np.deg2rad(hot.dir.dropna())
        steadiness = float(np.hypot(np.sin(ang).mean(), np.cos(ang).mean()))
        mean_dir = float(np.rad2deg(np.arctan2(np.sin(ang).mean(), np.cos(ang).mean())) % 360)
        row = {
            "station": name,
            "hours": len(h),
            "t_996_c": h.t.quantile(0.996),
            "t_max_c": h.t.max(),
            "u_median_all": h.u.median(),
            "u_median_hot": hot.u.median(),
            "u_p90_hot": hot.u.quantile(0.9),
            "hot_direction_deg": mean_dir,
            "hot_direction_steadiness": steadiness,
        }
        for tb in (34, 39):
            base = (h.t > tb).sum() / years
            row[f"hours_above_{tb}"] = base
            for d in (1, 2, 3):
                row[f"factor_{tb}_plus_{d}k"] = ((h.t + d > tb).sum() / years) / base if base >= 10 else np.nan
        rows.append(row)
    table = pd.DataFrame(rows).round(3)
    table.to_csv("climate_pilot.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "weather_cache"))
