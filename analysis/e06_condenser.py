"""E06: re-entrainment into a raised condenser deck against the UC Davis wind tunnel and a published field range."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from drywake.calibrate import scores
from scipy.stats import spearmanr

from common import ROOT, save_json
from les_table import load

OBSERVED = ROOT / "data" / "digitized" / "condenser_fig23.csv"


def main() -> None:
    t = load("V6_*")
    t[["kind", "direction"]] = t.name.str.extract(r"V6_(neutral|buoyant)_(N|W|SW)_")
    t["percent"] = 100 * t.theta / t.air_rise
    obs = pd.read_csv(OBSERVED)
    neutral = t[t.kind == "neutral"].copy()
    neutral["observed"] = [
        float(obs[(obs.direction == r.direction) & np.isclose(obs.wind_10m_m_s, r.wind, rtol=0.02)].reentrainment_percent.iloc[0])
        for r in neutral.itertuples()
    ]
    means = neutral.groupby("direction")[["percent", "observed"]].mean()
    s = scores(neutral.percent, neutral.observed, floor=0.0)
    buoyant = t[t.kind == "buoyant"]
    rise_f = 1.8 * buoyant.theta
    payload = {
        "fac2": s["fac2"], "fractional_bias": s["fractional_bias"], "n": len(neutral),
        "rank_order_simulated": list(means.percent.sort_values(ascending=False).index),
        "rank_order_measured": list(means.observed.sort_values(ascending=False).index),
        "rank_correlation": float(spearmanr(neutral.percent, neutral.observed).statistic),
        "direction_means": json.loads(means.to_json()),
        "pairs": json.loads(neutral[["direction", "wind", "percent", "observed"]].to_json(orient="records")),
        "buoyant_rise_f": json.loads(buoyant.assign(rise_f=rise_f)[["direction", "wind", "rise_f"]].to_json(orient="records")),
        "buoyant_share_below_3f": float((rise_f < 3).mean()), "buoyant_max_f": float(rise_f.max()),
    }  # fmt: skip
    save_json("e06", payload, [OBSERVED])
    print(json.dumps(payload, indent=1))


if __name__ == "__main__":
    main()
