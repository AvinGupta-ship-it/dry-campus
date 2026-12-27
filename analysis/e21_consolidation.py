"""E21: merged against separated blocks at equal heat, over wind speed, spacing, density and block count."""

from __future__ import annotations

import json

import numpy as np
from drywake.intake import default_closure
from drywake.limits import consolidation_change
from drywake.wake import default_wake

from common import RESULTS, save_json
from consequences import climate, compound, draws

SEED = 21


def main() -> None:
    closure, wake = default_closure(), default_wake()
    wakes = json.loads((RESULTS / "e13_e14.json").read_text())["wake_roof_level"]["rms_ln"]
    speeds, spacings = np.geomspace(1.5, 14, 14), np.array([12.0, 24.0, 48.0, 96.0, 180.0])
    payload: dict = {"map": [], "design_hours": {}}
    for q in (8e3, 15e3, 25e3):
        for count in (2, 4):
            for spacing in spacings:
                for u in speeds:
                    array = compound(q, 27.0, 63.0, 12.0)
                    central = consolidation_change(array, count, float(spacing), float(u), closure, wake)
                    linear = consolidation_change(array, count, float(spacing), float(u), closure, wake, "linear")["net_k"]
                    rng = np.random.default_rng(SEED)
                    nets = []
                    for k, e in draws(40, SEED):
                        c = consolidation_change(array, count, float(spacing), float(u), k, wake)
                        nets.append(e * c["self_change_k"] - float(np.exp(wakes * rng.standard_normal())) * c["downwind_avoided_k"])
                    low, high = np.quantile(nets, [0.05, 0.95])
                    payload["map"].append({"q": q, "count": count, "spacing": float(spacing), "wind": float(u), **central, "net_linear_k": linear,
                                           "low": float(low), "high": float(high)})  # fmt: skip
    points = payload["map"]
    payload["H7"] = {"favors_consolidation": sum(p["high"] < 0 and p["net_k"] <= -0.5 for p in points),
                     "favors_dispersion": sum(p["low"] > 0 and p["net_k"] >= 0.5 for p in points), "points": len(points)}  # fmt: skip
    for name in ("Phoenix", "Waco", "Springfield"):
        hours = climate(name)
        wind = hours.wind_m_s[hours.t_c >= hours.t_c.quantile(0.996)].to_numpy()
        array = compound(15e3, 27.0, 63.0, 12.0)
        grid = np.geomspace(0.5, 16, 40)
        net = np.interp(wind, grid, [consolidation_change(array, 4, 24.0, float(u), closure, wake)["net_k"] for u in grid])
        payload["design_hours"][name] = {"mean_net_k": float(net.mean()), "share_favoring_dispersion": float((net > 0).mean())}
    save_json("e21", payload, seed=SEED)
    print(json.dumps(payload["H7"]), json.dumps(payload["design_hours"]))


if __name__ == "__main__":
    main()
