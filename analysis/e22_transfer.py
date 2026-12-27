"""E22: transfer to other climates and a 1 GW case, and the four negative controls."""

from __future__ import annotations

import json

import numpy as np
from drywake.capacity import Site, capacity_loss, usable_it_power
from drywake.groups import buoyancy_ratio, buoyancy_temperature
from drywake.intake import mean_rise, worst_wind
from drywake.plant import AirCooledChiller
from drywake.types import Array

from calibration import inputs, training
from common import RESULTS, STATIONS, save_json
from consequences import climate, compound, default_closure, lookup, summaries
from e08_scaling import crest
from les_table import load

SEED = 22


def collapse(t) -> float:
    """Share of the variance of ln(rise) left after a cubic in ln(ratio) is fitted to ln(rise / theta_B)."""
    arrays = [Array(r.along, r.across, r.q * r.along * r.across, r.air_rise, 0.0, r.fraction, r.intake) for r in t.itertuples()]
    scale = np.array([buoyancy_temperature(a) for a in arrays])
    x = np.log([float(buoyancy_ratio(a, r.wind)) for a, r in zip(arrays, t.itertuples(), strict=True)])
    y = np.log(t.theta.to_numpy())
    fit = np.polyfit(x, y - np.log(scale), 3)
    residual = y - np.log(scale) - np.polyval(fit, x)
    return float(residual.var() / y.var())


def main() -> None:
    rng = np.random.default_rng(SEED)
    closure = default_closure()
    design = summaries()
    transfer = {}
    for name in STATIONS:
        hours = climate(name)
        rise = lookup(compound(20e3), closure, hours)
        hot = hours.t_c.to_numpy() >= hours.t_c.quantile(0.996)
        site, plant = Site(1e9), AirCooledChiller(1e15, 3.1, 17.0)
        value = float(np.median(rise[hot]))
        air = design[name]["t996_c"] + 273.15
        loss = float(capacity_loss(site, plant, air, min(value, plant.maximum_intake_k - air)))
        transfer[name] = {"rise_k": value, "loss": loss, "mw_lost_per_gw_site": loss * usable_it_power(site, plant, air).it_power_w / 1e6}
    t = load("E08_*")
    passive = t[~t.buoyancy].sort_values("wind")
    reference = t[t.buoyancy & (t.q == 18e3) & t.name.str.match(r"E08_q")].sort_values("wind")
    base = t[t.buoyancy & t.name.str.match(r"E08_q")]
    shuffled = []
    for _ in range(200):
        copy = base.copy()
        copy["q"] = rng.permutation(copy.q.to_numpy())
        shuffled.append(collapse(copy))
    train = training(load())
    yard = train[(train.base == 0) & (train.angle == 0) & (train.froude <= 1)]
    x = inputs(train)
    controls = {
        "i_no_buoyancy": {"passive_rise": passive.theta.tolist(), "buoyant_rise": reference.theta.tolist(), "wind": passive.wind.tolist(),
                          "passive_has_interior_maximum": bool(crest(passive.wind.to_numpy(), passive.theta.to_numpy())[2]),
                          "note": "without buoyancy rise over air-side rise depends on U/w0 only, so the exponent at fixed air-side rise is zero"},
        "ii_shuffled_wind": {k: {"omega": v["omega"], "shuffled": v["omega_shuffled_within_month"]}
                             for k, v in json.loads((RESULTS / "e17.json").read_text())["climates"].items()},
        "iii_isolated_unit": {"rise_k": float(mean_rise(Array(6.0, 6.0, 20e3 * 36.0, intake_height_m=2.0), 0.3, closure))},
        "iv_permuted_heat": {"unexplained_variance": collapse(base), "permuted_median": float(np.median(shuffled)),
                             "permuted_low": float(np.quantile(shuffled, 0.05)), "unexplained_all_yard_runs": collapse(yard)},
    }  # fmt: skip
    speed, top = worst_wind(compound(20e3), closure)
    save_json(
        "e22", {"transfer": transfer, "controls": controls, "training_runs": len(x["wind"]), "worst_wind_20": [speed, top]}, seed=SEED
    )
    print(json.dumps(transfer, indent=1), json.dumps(controls["iii_isolated_unit"]), json.dumps(controls["iv_permuted_heat"]))


if __name__ == "__main__":
    main()
