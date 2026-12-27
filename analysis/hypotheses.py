"""Applies the decision rules of RESEARCH_MANUAL.md section 4 once to the results. Writes results/hypotheses.json."""

from __future__ import annotations

import json

from common import RESULTS, save_json


def read(name: str) -> dict:
    return json.loads((RESULTS / f"{name}.json").read_text())


def verdict(supported: bool, contradicted: bool) -> str:
    return "supported" if supported else "contradicted" if contradicted else "undecided"


def main() -> None:
    e04, e08, e09, e13, e15, e17, e18, e19, e21 = (read(n) for n in ("e04", "e08", "e09", "e13_e14", "e15", "e17", "e18", "e19", "e21"))
    out = {}
    h = e08["tests"]["H1a_H1b"]
    out["H1a"] = {
        "estimate": f"n = {h['n']:.2f} ({h['n_low']:.2f} to {h['n_high']:.2f})", "criterion": "95% interval inside 0.57 to 0.77",
        "verdict": verdict(h["n_low"] >= 0.57 and h["n_high"] <= 0.77, h["n_high"] < 0.57 or h["n_low"] > 0.77),
    }  # fmt: skip
    half = (h["p_high"] - h["p_low"]) / 2
    if h["interior_maxima"] < 3:
        state = "not identified"
    else:
        state = verdict(h["p_low"] <= 1 / 3 <= h["p_high"] and half <= 0.12, not h["p_low"] <= 1 / 3 <= h["p_high"])
    out["H1b"] = {"estimate": f"p = {h['p']:.2f} ({h['p_low']:.2f} to {h['p_high']:.2f})", "criterion": "95% interval contains 1/3, half-width at most 0.12",
                  "verdict": state}  # fmt: skip
    edge, momentum = e08["tests"]["H1c_edge"], e08["tests"]["H1c_momentum"]
    edge_ok = edge.get("identified", False) and edge["n_low_one_sided"] > 0.77
    high = [p["n"] + 1.645 * p["se"] for p in momentum if p["froude"] >= 2]
    momentum_ok = bool(high) and all(v <= 0.35 for v in high)
    text = (
        f"n = {edge['n']:.2f} at low ventilation number"
        if edge.get("identified")
        else "fewer than two heat densities at low ventilation number"
    )
    out["H1c"] = {
        "estimate": text + "; " + ", ".join(f"{p['n']:.2f} at Fr = {p['froude']:.1f}" for p in momentum),
        "criterion": "n above 0.77 for ventilation numbers up to 3 and at most 0.35 for Froude numbers from 2",
        "verdict": verdict(edge_ok and momentum_ok, (edge.get("identified", False) and not edge_ok) or (bool(high) and not momentum_ok)),
        "parts": {"side_supply": edge_ok, "momentum": momentum_ok},
    }  # fmt: skip
    s = e09["H2"]
    out["H2"] = {
        "estimate": "; ".join(f"{k.split('_U')[1]} m/s: {v['ratio_free_line']:.2f} ({v['low']:.2f} to {v['high']:.2f})" for k, v in s.items() if "q20" in k),
        "criterion": "rise at 200 m below 0.6 of the linear extrapolation, 95% bound",
        "verdict": verdict(all(v["high"] < 0.6 for v in s.values()), any(v["low"] > 0.8 for v in s.values())),
    }  # fmt: skip
    simulated = e13["H3"]["mean_elasticity_f_above_0.05"]
    measured = [v for x in ("1.2", "12") for k, v in e04["worst_ratio"].get(f"measured_elasticity_x{x}", {}).items() if float(k) >= 0.05]
    m = sum(measured) / len(measured) if measured else float("nan")
    out["H3"] = {"estimate": f"simulated {simulated:.2f}, wind tunnel {m:.2f}", "criterion": "elasticity at most 0.25 for F** from 0.05, in both",
                 "verdict": verdict(simulated <= 0.25 and m <= 0.25, simulated > 0.5 or m > 0.5)}  # fmt: skip
    q = e17["H4"]
    out["H4"] = {
        "estimate": f"above 1.1 in {q['q10']['above_1.1']} of 9 climates at 10 kW/m2 and {q['q20']['above_1.1']} of 9 at 20 kW/m2",
        "criterion": "lower 95% bound above 1.1 in at least 6 of 9 climates",
        "verdict": verdict(min(q["q10"]["above_1.1"], q["q20"]["above_1.1"]) >= 6, max(q["q10"]["upper_below_1.0"], q["q20"]["upper_below_1.0"]) >= 5),
    }  # fmt: skip
    cases = e18["cases"]
    n = sum(c["loss_t996"]["p5"] >= 0.02 for c in cases.values())
    out["H5"] = {"estimate": "; ".join(f"{k}: {100 * c['loss_t996']['median']:.1f}% ({100 * c['loss_t996']['p5']:.1f} to {100 * c['loss_t996']['p95']:.1f})" for k, c in cases.items()),
                 "criterion": "lower 90% bound of the median loss at least 2% in two of three cases",
                 "verdict": verdict(n >= 2, all(c["loss_t996"]["p95"] < 0.01 for c in cases.values()))}  # fmt: skip
    g = e19["H6"]
    lev = [v for v in e19["leverage"].values() if "leverage" in v]
    out["H6"] = {
        "estimate": f"{min(v['leverage'] for v in lev):.1f} to {max(v['leverage'] for v in lev):.1f}; bound met in {g['low_bound_at_least_5']} of {g['eligible']}",
        "criterion": "lower 95% bound of the leverage at least 5 wherever the limit is exceeded for 10 hours a year",
        "verdict": verdict(g["low_bound_at_least_5"] == g["eligible"], g["upper_below_2"] > 0),
    }  # fmt: skip
    c = e21["H7"]
    out["H7"] = {"estimate": f"{c['favors_consolidation']} points favor merging and {c['favors_dispersion']} favor separation, of {c['points']}",
                 "criterion": "both signs occur by at least 0.5 K with 90% intervals that exclude zero",
                 "verdict": verdict(c["favors_consolidation"] > 0 and c["favors_dispersion"] > 0, c["favors_consolidation"] == 0 or c["favors_dispersion"] == 0)}  # fmt: skip
    classes = {tag: s["class"] for tag, s in e15["traverses"].items()}
    out["H8"] = {"estimate": json.dumps(classes), "criterion": "exploratory", "verdict": "reported"}
    save_json("hypotheses", out)
    for k, v in out.items():
        print(k, v["verdict"], "|", v["estimate"])


if __name__ == "__main__":
    main()
