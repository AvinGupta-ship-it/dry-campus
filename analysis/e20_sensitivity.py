"""E20: Morris screening and Sobol indices of design-hour rise, capacity loss and downwind effect."""

from __future__ import annotations

import json

import numpy as np
from drywake.capacity import Site, capacity_loss
from drywake.intake import closure_samples, mean_rise
from drywake.limits import fold_angle
from drywake.plant import AirCooledChiller
from SALib.analyze import morris as morris_analyze
from SALib.analyze import sobol as sobol_analyze
from SALib.sample import morris as morris_sample
from SALib.sample import sobol as sobol_sample

from common import save_json
from consequences import climate, compound, residual_sd

SEED = 20
FACTORS = {
    "heat density": (15e3, 25e3), "length": (27.0, 126.0), "width": (30.0, 120.0), "roof mounting": (0.0, 1.0), "lane width": (3.0, 9.0),
    "air-side rise": (8.0, 12.5), "rated COP": (2.75, 4.1), "water temperature": (12.0, 22.0), "curve slope": (0.9, 1.1), "wind factor": (0.7, 1.2),
    "temperature offset": (-1.0, 1.0), "closure constants": (0.0, 1.0), "model error": (-1.645, 1.645), "hot hour": (0.0, 1.0),
}  # fmt: skip


def evaluate(x: np.ndarray, hot: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    stored = closure_samples()
    order = np.argsort([float(mean_rise(compound(20e3), 5.0, k)) for k in stored])
    sd = np.hypot(residual_sd(), 0.08)
    rise, loss = np.empty(len(x)), np.empty(len(x))
    site = Site(400e6)
    for i, r in enumerate(x):
        q, length, width, roof, lane, dt, cop, water, slope, factor, offset, constant, error, hour = r
        h = min(int(hour * len(hot["t"])), len(hot["t"]) - 1)
        closure = stored[order[min(int(constant * len(stored)), len(stored) - 1)]]
        array = compound(q, length, width, 12.0 if roof > 0.5 else 0.0, lane, dt)
        rise[i] = np.exp(sd * error) * float(mean_rise(array, hot["u"][h] * factor, closure, float(fold_angle(hot["d"][h], 0.0))))
        plant = AirCooledChiller(1e15, cop, water, slope)
        air = hot["t"][h] + 273.15 + offset
        loss[i] = float(capacity_loss(site, plant, air, min(rise[i], plant.maximum_intake_k - air)))
    return {"rise": rise, "loss": loss}


def main() -> None:
    names = list(FACTORS)
    problem = {"num_vars": len(names), "names": names, "bounds": [list(b) for b in FACTORS.values()]}
    payload: dict = {}
    for name in ("Phoenix", "Waco", "Springfield"):
        hours = climate(name)
        chosen = hours[hours.t_c >= hours.t_c.quantile(0.996)].sort_values("wind_m_s")
        hot = {"t": chosen.t_c.to_numpy(), "u": chosen.wind_m_s.to_numpy(), "d": chosen.direction_deg.to_numpy()}
        x = morris_sample.sample(problem, 20, num_levels=6, seed=SEED)
        y = evaluate(x, hot)
        screening = {k: morris_analyze.analyze(problem, x, v, num_levels=6, seed=SEED) for k, v in y.items()}
        keep = [n for n in names if any(s["mu_star"][names.index(n)] > 0.05 * s["mu_star"].max() for s in screening.values())]
        reduced = {"num_vars": len(keep), "names": keep, "bounds": [list(FACTORS[n]) for n in keep]}
        s = sobol_sample.sample(reduced, 1024, calc_second_order=False, seed=SEED)
        full = np.tile([np.mean(b) for b in FACTORS.values()], (len(s), 1))
        full[:, [names.index(n) for n in keep]] = s
        z = evaluate(full, hot)
        indices = {k: sobol_analyze.analyze(reduced, v, calc_second_order=False, num_resamples=1000, seed=SEED) for k, v in z.items()}
        payload[name] = {
            "morris": {k: dict(zip(names, map(float, v["mu_star"]), strict=True)) for k, v in screening.items()},
            "sobol": {k: {n: {"first": float(v["S1"][i]), "first_ci": float(v["S1_conf"][i]), "total": float(v["ST"][i]), "total_ci": float(v["ST_conf"][i])}
                          for i, n in enumerate(keep)} for k, v in indices.items()},
            "mean": {k: float(v.mean()) for k, v in z.items()}, "sd": {k: float(v.std()) for k, v in z.items()},
        }  # fmt: skip
        print(name, {n: round(v["total"], 2) for n, v in payload[name]["sobol"]["loss"].items()}, flush=True)
    save_json("e20", payload, seed=SEED)
    print(json.dumps({k: v["mean"] for k, v in payload.items()}))


if __name__ == "__main__":
    main()
