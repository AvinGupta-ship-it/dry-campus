"""E17: self-heating in the hottest hours against the average hour."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from drywake.climate import year_resamples
from drywake.intake import worst_wind

from common import STATIONS, save_json
from consequences import climate, compound, default_closure, draws, lookup

SEED = 17


def omega(rise: np.ndarray, hot: np.ndarray) -> float:
    return float(rise[hot].mean() / rise.mean())


def main() -> None:
    rng = np.random.default_rng(SEED)
    closure = default_closure()
    payload: dict = {"climates": {}}
    for q in (10e3, 20e3):
        for name in STATIONS:
            hours = climate(name)
            temperature = hours.t_c.to_numpy()
            array = compound(q)
            hot = temperature >= np.quantile(temperature, 0.996)
            rise = lookup(array, closure, hours)
            years = np.asarray(hours.index.year)
            unique = np.unique(years)
            position = {y: np.flatnonzero(years == y) for y in unique}
            values = []
            for sample, (k, _) in zip(year_resamples(unique, 200, rng), draws(200, SEED), strict=True):
                index = np.concatenate([position[y] for y in sample])
                r = lookup(array, k, hours)[index] if len(values) < 60 else rise[index]
                t = temperature[index]
                values.append(omega(r, t >= np.quantile(t, 0.996)))
            month = hours.index.month.to_numpy()
            shuffled = hours.copy()
            for m in range(1, 13):
                pick = np.flatnonzero(month == m)
                order = rng.permutation(pick)
                shuffled.iloc[pick, shuffled.columns.get_indexer(["wind_m_s", "direction_deg"])] = hours.iloc[order][
                    ["wind_m_s", "direction_deg"]
                ].to_numpy()
            speed, top = worst_wind(array, closure)
            payload["climates"][f"{name}_q{q / 1e3:g}"] = {
                "omega": omega(rise, hot), "low": float(np.quantile(values, 0.025)), "high": float(np.quantile(values, 0.975)),
                "omega_shuffled_within_month": omega(lookup(array, closure, shuffled), hot),
                "mean_rise_k": float(rise.mean()), "hot_rise_k": float(rise[hot].mean()), "hot_rise_p10_k": float(np.quantile(rise[hot], 0.1)),
                "hot_rise_p90_k": float(np.quantile(rise[hot], 0.9)), "worst_wind_m_s": speed, "worst_rise_k": top,
                "share_of_worst": float(rise[hot].mean() / top), "wind_median": float(hours.wind_m_s.median()),
                "wind_median_hot": float(hours.wind_m_s[hot].median()),
            }  # fmt: skip
            print(name, q, payload["climates"][f"{name}_q{q / 1e3:g}"], flush=True)
    table = pd.DataFrame(payload["climates"]).T
    payload["H4"] = {
        f"q{q}": {"above_1.1": int((table[table.index.str.endswith(f"_q{q}")].low > 1.1).sum()),
                  "upper_below_1.0": int((table[table.index.str.endswith(f"_q{q}")].high < 1.0).sum())} for q in (10, 20)
    }  # fmt: skip
    save_json("e17", payload, seed=SEED)
    print(json.dumps(payload["H4"]))


if __name__ == "__main__":
    main()
