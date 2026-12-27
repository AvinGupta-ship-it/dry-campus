"""E19: hours of mechanical cooling of a dry plant, leverage of self-heating, and the density limit."""

from __future__ import annotations

import json

import numpy as np
from drywake.capacity import input_sensitivity
from drywake.climate import year_resamples
from drywake.limits import HOURS_PER_YEAR, DryPlant, chiller_free_density, exceedance_hours, hazard_rate
from drywake.plant import AirCooledChiller

from common import STATIONS, save_json
from consequences import climate, compound, default_closure, draws, lookup

SEED = 19
SUPPLY = (35.0, 40.0, 45.0)
APPROACH = 6.0
ALLOWED = (0.0, 1.0, 10.0, 100.0)


def main() -> None:
    rng = np.random.default_rng(SEED)
    closure = default_closure()
    payload: dict = {"leverage": {}, "hours": {}, "density_limit": {}}
    chiller = AirCooledChiller(1e15, 3.1, 17.0)
    for name in STATIONS:
        hours = climate(name)
        t = hours.t_c.to_numpy()
        years = np.asarray(hours.index.year)
        unique = np.unique(years)
        position = {y: np.flatnonzero(years == y) for y in unique}
        resamples = year_resamples(unique, 400, rng)
        for supply in SUPPLY:
            limit = supply - APPROACH
            base = exceedance_hours(t, 0.0, limit)
            key = f"{name}_{supply:g}"
            entry: dict = {"limit_c": limit, "hours_without_rise": base}
            if base >= 10:
                sensitivity = input_sensitivity(chiller, limit + 273.15)
                hazard = hazard_rate(t, limit)
                ratios = []
                for sample in resamples:
                    index = np.concatenate([position[y] for y in sample])
                    if np.count_nonzero(t[index] > limit + 0.5) > 5:
                        ratios.append(hazard_rate(t[index], limit) / sensitivity)
                entry |= {"hazard_per_k": hazard, "chiller_sensitivity_per_k": sensitivity, "leverage": hazard / sensitivity,
                          "leverage_low": float(np.quantile(ratios, 0.025)), "leverage_high": float(np.quantile(ratios, 0.975))}  # fmt: skip
            payload["leverage"][key] = entry
            for q in (5e3, 10e3, 20e3):
                array = compound(q)
                central = exceedance_hours(t, lookup(array, closure, hours), limit)
                spread = [exceedance_hours(t, e * lookup(array, k, hours), limit) for k, e in draws(60, SEED)]
                payload["hours"][f"{key}_q{q / 1e3:g}"] = {
                    "hours": central, "low": float(np.quantile(spread, 0.05)), "high": float(np.quantile(spread, 0.95)),
                    "factor": central / base if base >= 1 else None,
                }  # fmt: skip
            for allowed in ALLOWED:
                result = chiller_free_density(DryPlant(supply, APPROACH), hours, compound, allowed, closure=closure)
                bounds = [
                    chiller_free_density(DryPlant(supply, APPROACH), hours, compound, allowed, closure=k).heat_density_w_m2
                    for k, _ in draws(20, SEED)
                ]
                finite = [v if v is not None else np.inf for v in bounds]
                payload["density_limit"][f"{key}_a{allowed:g}"] = {
                    "q_max": result.heat_density_w_m2, "feasible": result.feasible, "hours_without_rise": result.hours_without_self_heating,
                    "low": float(np.min(np.quantile(finite, 0.05, method="lower"))), "high": float(np.quantile(finite, 0.95, method="higher")),
                }  # fmt: skip
        print(name, "done", flush=True)
    eligible = [e for e in payload["leverage"].values() if "leverage" in e]
    payload["H6"] = {"eligible": len(eligible), "low_bound_at_least_5": sum(e["leverage_low"] >= 5 for e in eligible),
                     "upper_below_2": sum(e["leverage_high"] < 2 for e in eligible), "hours_per_year": HOURS_PER_YEAR}  # fmt: skip
    save_json("e19", payload, seed=SEED)
    print(json.dumps(payload["H6"]))


if __name__ == "__main__":
    main()
