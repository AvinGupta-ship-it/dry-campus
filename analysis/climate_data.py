"""Hourly records and design temperatures for the nine study climates."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from drywake.climate import annual_maxima, read_isd, return_value, solar_elevation, stability_class

from common import PROCESSED, RAW, STATIONS, save_json, write_manifest


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    folder = RAW / "isd"
    sums = folder / "checksums.json"
    known = json.loads(sums.read_text())
    rows = []
    for name, station in STATIONS.items():
        paths = sorted(folder.glob(f"{station}_*.csv"))
        if {p.name for p in paths} != {k for k in known if k.startswith(station)}:
            raise FileNotFoundError(f"incomplete files for {name}")
        first = json.loads((RAW / "stations.json").read_text())[station]
        climate = read_isd(paths, first["latitude"], first["longitude"])
        hours = climate.hours
        elevation = solar_elevation(hours.index, climate.latitude, climate.longitude)
        hours["solar_elevation_deg"] = elevation
        hours["stability"] = stability_class(hours, elevation)
        path = PROCESSED / f"climate_{station}.parquet"
        hours.to_parquet(path)
        write_manifest(path, [sums])
        good = climate.complete
        years = climate.years()
        extreme = return_value(annual_maxima(climate).to_numpy(), 20.0)
        rows.append(
            {
                "climate": name,
                "station_id": station,
                "hours": len(good),
                "complete_years": len(years),
                "missing_percent": 100 * (1 - len(good) / len(hours)),
                "calm_percent": 100 * float((good.wind_m_s < 0.2).mean()),
                "t996_c": float(good.t_c.quantile(0.996)),
                "t_max_c": float(good.t_c.max()),
                "tx20_c": extreme.value,
                "tx20_low_c": extreme.low,
                "tx20_high_c": extreme.high,
                "gev_shape": extreme.shape,
                "wind_median_m_s": float(good.wind_m_s.median()),
                "wind_median_hot_m_s": float(good.wind_m_s[good.t_c >= good.t_c.quantile(0.996)].median()),
            }
        )
        print(rows[-1], flush=True)
    table = pd.DataFrame(rows)
    save_json("climate_summary", json.loads(table.to_json(orient="records")), [sums])
    print(table.round(2).to_string(index=False))
    assert np.isfinite(table.tx20_c).all()


if __name__ == "__main__":
    main()
