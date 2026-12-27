"""E09: growth of the rise with array length."""

from __future__ import annotations

import json

import numpy as np

from common import save_json
from les_table import load, numerical_error


def main() -> None:
    rng = np.random.default_rng(9)
    error = numerical_error()
    noise = np.hypot(error["scatter"], error["grid"] / 2)  # half of the grid error is taken as common to all lengths
    t = load("E09_*")
    t["series"] = t.name.str.replace(r"_(L|sq)\d+", r"_\1", regex=True).str.replace("E09_", "")
    payload: dict = {"series": {}, "H2": {}}
    for name, g in t.groupby("series"):
        g = g.sort_values("along")
        payload["series"][name] = {"length": g.along.tolist(), "rise": g.theta.tolist(), "worst": g.worst.tolist(), "se": g.se.tolist(),
                                   "wind": float(g.wind.iloc[0]), "q": float(g.q.iloc[0])}  # fmt: skip
        short, long = g[g.along <= 65], g[g.along >= 190]
        if len(long) == 0 or len(short) < 2:
            continue
        ratios = []
        for k in range(4001):
            jitter = np.exp(np.hypot(g.se / g.theta, noise) * rng.standard_normal(len(g))) if k else 1.0
            y = g.theta * jitter
            slope = (y[short.index] * short.along).sum() / (short.along**2).sum()
            line = np.polyfit(short.along, y[short.index], 1)
            target = float(long.along.iloc[0])
            ratios.append((float(y[long.index[0]] / (slope * target)), float(y[long.index[0]] / np.polyval(line, target))))
        r = np.array(ratios)
        payload["H2"][name] = {
            "ratio_through_origin": r[0, 0], "ratio_free_line": r[0, 1],
            "low": float(np.quantile(r[1:, 1], 0.025)), "high": float(np.quantile(r[1:, 1], 0.975)),
            "low_origin": float(np.quantile(r[1:, 0], 0.025)), "high_origin": float(np.quantile(r[1:, 0], 0.975)),
        }  # fmt: skip
    payload["noise_ln"] = float(noise)
    save_json("e09", payload, seed=9)
    print(json.dumps(payload["H2"], indent=1))


if __name__ == "__main__":
    main()
