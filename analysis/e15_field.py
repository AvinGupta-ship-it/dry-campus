"""E15 and V7: simulated warming downwind of facilities under the conditions of the published field traverses."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from drywake.types import RHO_CP
from drywake.wake import PUBLISHED, response

from common import LES, save_json

# Mean downwind minus upwind air temperature and the distance range of the averaging areas, Sailor et al. (2026).
OBSERVED = {
    "a": {"rise": 0.8, "distance": (100.0, 500.0), "wind": 2.1, "heat": 220e6, "site": "Chandler, 18 June 2025"},
    "b": {"rise": 0.5, "distance": (100.0, 500.0), "wind": 1.5, "heat": 220e6, "site": "Chandler, 8 August 2025"},
    "e": {"rise": 0.9, "distance": (300.0, 500.0), "wind": 1.5, "heat": 47e6, "site": "Mesa, 25 October 2025"},
}
WIDTH = {"a": 525.0, "b": 525.0, "e": 60.0}


def main() -> None:
    rows, summary = [], {}
    for path in sorted(LES.glob("E15_*.json")):
        d = json.loads(path.read_text())
        _, tag, variant = d["case_id"].split("_")
        scale = 1000.0 if variant == "passive" else 1.0
        for name, value in d["receptor_k"].items():
            rows.append(
                {
                    "tag": tag,
                    "variant": variant,
                    "distance": float(name[1:]),
                    "theta": scale * value,
                    "se": scale * d["receptor_se_k"][name],
                }
            )
    t = pd.DataFrame(rows)
    for tag, o in OBSERVED.items():
        low, high = o["distance"]
        chosen = t[(t.tag == tag) & t.distance.between(low, high)]
        means = chosen.groupby("variant").theta.mean().to_dict()
        height, width = 15.0, WIDTH[tag]
        scale = height ** (4 / 3) * min(width, 8 * height) ** (2 / 3)
        base = o["heat"] / (RHO_CP * o["wind"] * scale)
        f = 9.81 / 313 * o["heat"] / RHO_CP / (np.pi * o["wind"] ** 3 * width)
        x = np.array([low, (low + high) / 2, high]) / height
        summary[tag] = {
            "site": o["site"], "observed_k": o["rise"], "f_star": float(f), "simulated_k": {k: float(v) for k, v in means.items()},
            "published_lofted_k": float((base * response(f, x, PUBLISHED)).mean()),
            "published_passive_k": float((base * response(f, x, PUBLISHED, lofting=False)).mean()),
            "retention_observed": float(o["rise"] / (base * response(f, x, PUBLISHED, lofting=False)).mean()),
            "ratio_full_to_observed": float(means.get("full", np.nan) / o["rise"]),
        }  # fmt: skip
        for variant, value in means.items():
            share = value / o["rise"]
            summary[tag].setdefault("class", {})[variant] = (
                "sufficient" if share >= 0.67 else "contributory" if share >= 0.2 else "insufficient"
            )
    ratios = [s["ratio_full_to_observed"] for s in summary.values()]
    # Warming by heat mixed through the whole boundary layer over the width of the plume: an upper bound for diluted heat.
    bound = 220e6 / (RHO_CP * 2.1 * 1000.0 * 1500.0)
    payload = {"traverses": summary, "fac2_full": float(np.mean([(0.5 <= r <= 2) for r in ratios])),
               "mean_ratio_full": float(np.mean(ratios)), "mixed_layer_bound_k": bound}  # fmt: skip
    t.to_csv(LES.parent / "e15_receptors.csv", index=False, float_format="%.5g")
    save_json("e15", payload)
    print(json.dumps(payload, indent=1))


if __name__ == "__main__":
    main()
