"""E08 and E10: exponents of the worst-wind rise and of the worst wind speed against heat density."""

from __future__ import annotations

import json
from itertools import pairwise

import numpy as np
import pandas as pd

from common import RESULTS, save_json
from les_table import load, numerical_error

SEED = 8


def crest(wind: np.ndarray, rise: np.ndarray) -> tuple[float, float, bool]:
    """Worst wind, largest rise and whether the maximum is interior, from a parabola in ln U through the top points."""
    order = np.argsort(wind)
    x, y = np.log(wind[order]), np.log(rise[order])
    i = int(np.argmax(y))
    interior = 0 < i < len(y) - 1
    k = int(np.clip(i, 1, len(y) - 2))
    a, b, c = np.polyfit(x[k - 1 : k + 2], y[k - 1 : k + 2], 2)
    if not interior or a >= 0:
        return float(np.exp(x[i])), float(np.exp(y[i])), interior
    top = np.clip(-b / (2 * a), x[k - 1], x[k + 1])
    return float(np.exp(top)), float(np.exp(np.polyval((a, b, c), top))), interior


def slope(x: np.ndarray, y: np.ndarray, sd: np.ndarray) -> float:
    w = 1 / sd**2
    mx, my = np.average(x, weights=w), np.average(y, weights=w)
    return float((w * (x - mx) * (y - my)).sum() / (w * (x - mx) ** 2).sum())


def crests(frame: pd.DataFrame, draws: int, rng: np.random.Generator, noise: float) -> dict[float, dict]:
    """Crest per heat density with resamples of the sampling error and of an independent numerical error."""
    out = {}
    for q, g in frame.groupby("q"):
        wind, rise, se = g.wind.to_numpy(), g.theta.to_numpy(), g.se.to_numpy()
        u, top, interior = crest(wind, rise)
        spread = np.hypot(se / rise, noise)
        samples = np.array([crest(wind, rise * np.exp(spread * rng.standard_normal(len(rise))))[:2] for _ in range(draws)])
        length, intake, dt = g.along.iloc[0], g.intake.iloc[0], g.air_rise.iloc[0]
        demand = q / 1107.0 / dt
        out[float(q)] = {
            "wind": u, "rise": top, "interior": interior, "samples": samples, "froude": float(g.froude.iloc[0]),
            "ventilation": float(demand * length / (u * intake)), "u_b": float(g.u_b.iloc[0]), "ratio": float(g.u_b.iloc[0] / u),
        }  # fmt: skip
    return out


def exponent(c: dict[float, dict], chosen: list[float]) -> dict:
    """Exponents n and p over the chosen heat densities with bootstrap intervals."""
    if len(chosen) < 2:
        return {"heat_densities": chosen, "identified": False}
    lq = np.log(chosen)
    out: dict = {"heat_densities": chosen, "identified": True, "interior_maxima": int(sum(c[q]["interior"] for q in chosen))}
    for label, column, key in (("n", 1, "rise"), ("p", 0, "wind")):
        sd = np.array([np.std(np.log(c[q]["samples"][:, column])) + 1e-6 for q in chosen])
        centre = slope(lq, np.log([c[q][key] for q in chosen]), sd)
        boot = [slope(lq, np.log([c[q]["samples"][k, column] for q in chosen]), sd) for k in range(len(c[chosen[0]]["samples"]))]
        out[label] = centre
        out[f"{label}_low"], out[f"{label}_high"] = (float(v) for v in np.quantile(boot, [0.025, 0.975]))
        out[f"{label}_low_one_sided"], out[f"{label}_high_one_sided"] = (float(v) for v in np.quantile(boot, [0.05, 0.95]))
    return out


def main() -> None:
    rng = np.random.default_rng(SEED)
    noise = numerical_error()["scatter"]
    t = load("E08_*")
    series = {
        "base": t[t.name.str.match(r"E08_q") & t.buoyancy],
        "air_rise_8": t[t.name.str.contains("dT8")],
        "air_rise_16": t[t.name.str.contains("dT16")],
        "lane_9": t[t.name.str.contains("lane9")],
    }
    payload: dict = {"series": {}, "tests": {}}
    kept = {}
    for name, frame in series.items():
        c = crests(frame, 2000, rng, noise)
        kept[name] = c
        payload["series"][name] = {str(q): {k: v for k, v in e.items() if k != "samples"} for q, e in c.items()}
        qs = sorted(c)
        payload["series"][name]["local_n"] = {
            f"{a:g}-{b:g}": float(np.log(c[b]["rise"] / c[a]["rise"]) / np.log(b / a)) for a, b in pairwise(qs)
        }
        payload["series"][name]["overall"] = exponent(c, qs)
    base = kept["base"]
    central = [q for q, e in base.items() if 10e3 <= q <= 27e3 and e["froude"] <= 1.0 and e["ventilation"] >= 5]
    dilute = [q for q, e in base.items() if e["ventilation"] <= 3]
    test = exponent(base, central)
    # Grid and closure change the exponent itself. Their shifts at fixed wind near the crest widen the interval in quadrature.
    numerics = json.loads((RESULTS / "e07.json").read_text())["crest"]
    shifts = {k: numerics[f"exponent_{k}"] - numerics["exponent_production"] for k in ("finer_grid", "smagorinsky")}
    wide = float(np.hypot(*shifts.values()))
    test["n_sampling_low"], test["n_sampling_high"] = test["n_low"], test["n_high"]
    test["n_low"] = test["n"] - float(np.hypot(test["n"] - test["n_low"], wide))
    test["n_high"] = test["n"] + float(np.hypot(test["n_high"] - test["n"], wide))
    test["numerical_shifts"] = shifts
    payload["tests"]["H1a_H1b"] = test
    payload["tests"]["H1c_edge"] = exponent(base, dilute) | {
        "note": "heat densities with a ventilation number of at most 3 at the worst wind"
    }
    e10 = load("E10_*")
    pairs = []
    for (length, lane), g in e10.groupby(["length", "lane"]) if len(e10) else ():
        if g.q.nunique() < 2:
            continue
        top = g.sort_values("theta").groupby("q").tail(1).sort_values("q")
        n = np.log(top.theta.iloc[-1] / top.theta.iloc[0]) / np.log(top.q.iloc[-1] / top.q.iloc[0])
        error = np.sqrt(2) * noise / np.log(top.q.iloc[-1] / top.q.iloc[0])
        pairs.append({"length": length, "lane": lane, "n": float(n), "se": float(error), "froude": g.froude.min(),
                      "q": top.q.tolist(), "rise": top.theta.tolist(), "wind": top.wind.tolist()})  # fmt: skip
    payload["tests"]["H1c_momentum"] = pairs
    passive = t[~t.buoyancy].sort_values("wind")
    payload["passive"] = {"wind": passive.wind.tolist(), "rise": passive.theta.tolist()}
    save_json("e08", payload, seed=SEED)
    print(json.dumps(payload, indent=1))


if __name__ == "__main__":
    main()
