"""LaTeX tables of the manuscript and supplement, and the validation report, from result files."""

from __future__ import annotations

import json

import numpy as np
from drywake.plant import AirCooledChiller

from common import RESULTS, ROOT, TABLES
from les_table import load


def read(name: str) -> dict:
    return json.loads((RESULTS / f"{name}.json").read_text())


SELECTIONS = ((250, 54), (750, 171), (1500, 445), (264, 85), (762, 236), (1519, 459))
"""Cooling capacity and input power (kW) of six chiller selections at 40 °C air and 17 °C water, Watson and de Charentenay (2019)."""


def escape(text: str) -> str:
    return text.replace("%", "\\%").replace("&", "\\&").replace("_", "\\_").replace("F**", "$F_{**}$").replace("m2", "m$^2$")


def rated_cop() -> list[float]:
    """Coefficient of performance at the rating point that reproduces each selection through the published curve."""
    return [float(q / p * AirCooledChiller(1e6, 1.0, 17.0, pump_fraction=0.0).specific_power(313.15)) for q, p in SELECTIONS]


def tabular(columns: str, header: list[str], rows: list[list[str]], name: str) -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    body = " \\\\\n".join(" & ".join(r) for r in rows)
    (TABLES / f"{name}.tex").write_text(
        f"\\begin{{tabular}}{{{columns}}}\n\\toprule\n{' & '.join(header)} \\\\\n\\midrule\n{body} \\\\\n\\bottomrule\n\\end{{tabular}}\n"
    )


def validation_rows() -> list[dict[str, str]]:
    """One row per comparison: name, reference, quantity, result, criterion, outcome."""
    e01, e04, e05, e06, e07 = (read(n) for n in ("e01_e03", "e04", "e05", "e06", "e07"))
    e15, e16, t = read("e15"), read("e16"), load()
    rows: list[dict[str, str]] = []

    def add(level: str, name: str, reference: str, result: str, criterion: str, passed: bool | None) -> None:
        rows.append({"level": level, "name": name, "reference": reference, "result": result, "criterion": criterion,
                     "outcome": "met" if passed else "not met" if passed is False else "reported"})  # fmt: skip

    worst = float((t.heat_closure - 1).abs().max())
    add("verification", "heat balance", "exact", f"largest departure {100 * worst:.1f}%", "2%", worst <= 0.02)
    low = min(v for k, v in e01["order"].items() if k.startswith("momentum"))
    add(
        "verification",
        "order of accuracy",
        "exact solutions",
        f"momentum {low:.2f}, scalar {e01['order']['scalar']:.2f}",
        "1.8",
        min(low, e01["order"]["scalar"]) >= 1.8,
    )
    cop = rated_cop()
    add("component", "chiller selections", "Watson and de Charentenay", f"rated COP {min(cop):.2f} to {max(cop):.2f}", "inside the sampled range 2.75 to 4.4",
        min(cop) >= 2.75 and max(cop) <= 4.4)  # fmt: skip
    s = e01["surface_layer"]["amd_z0_0.1"]
    ok = abs(s["shear_mean"] - 1) <= 0.15
    add("verification", "surface layer", "logarithmic law", f"shear {s['shear_mean']:.2f} (range {s['shear_min']:.2f} to {s['shear_max']:.2f})", "1 within 15% at every height",
        ok and abs(s["shear_max"] - 1) <= 0.15 and abs(s["shear_min"] - 1) <= 0.15)  # fmt: skip
    g = [e["theta"]["gci_coarse"] for e in e07["grid"].values()]
    gw = [e["worst"]["gci_coarse"] for e in e07["grid"].values()]
    add("verification", "grid", "own refinement", f"index {100 * min(g):.0f} to {100 * max(g):.0f}% (mean), {100 * min(gw):.0f} to {100 * max(gw):.0f}% (worst unit)",
        "10% and 15%", max(g) <= 0.10 and max(gw) <= 0.15)  # fmt: skip
    for c in e05.get("cross_code", []):
        r = c["ventles_k"] / c["openfoam_k"]
        add(
            "verification",
            f"second code, {c['scheme']} scheme, {c['dx_m']:g} m grid",
            "OpenFOAM",
            f"ratio {r:.2f}",
            "within 15%",
            abs(r - 1) <= 0.15,
        )
    p = e01["plumes"]["amd"]
    add("component", "plume in still air", "similarity", f"exponents {p['velocity_exponent']:.2f} and {p['temperature_exponent']:.2f}", "-0.33 and -1.67 within 10%",
        abs(p["velocity_exponent"] + 1 / 3) <= 1 / 30 and abs(p["temperature_exponent"] + 5 / 3) <= 0.167)  # fmt: skip
    add("component", "plume in crossflow", "two-thirds law", f"exponent {p['bent_exponent']:.2f}, coefficient {p['bent_coefficient']:.2f}", "0.67 within 0.07; 1.6 within 20%",
        abs(p["bent_exponent"] - 0.667) <= 0.07 and abs(p["bent_coefficient"] / 1.6 - 1) <= 0.2)  # fmt: skip
    a = e04["all"]
    add("measurement", "buoyant release from a block", "Hall and Waters", f"FAC2 {a['fac2']:.2f}, geometric bias {np.exp(a['mean_log_bias']):.2f}", "FAC2 0.7; bias 0.77 to 1.30",
        a["fac2"] >= 0.7 and abs(a["mean_log_bias"]) <= 0.26)  # fmt: skip
    w = e04["worst_ratio"]
    b = w["measured_bracket_x1.2"]
    add("measurement", "worst buoyancy ratio near a block", "Hall and Waters", f"simulated {w['simulated_x1.2']:.2f}, measured {w['measured_x1.2']:.2f}", f"{b[0]:.2f} to {b[1]:.2f}",
        b[0] <= w["simulated_x1.2"] <= b[1])  # fmt: skip
    same = e06["rank_order_simulated"] == e06["rank_order_measured"]
    add("measurement", "condenser re-entrainment", "UC Davis tunnel", f"FAC2 {e06['fac2']:.2f}, order {'-'.join(e06['rank_order_simulated'])}", "FAC2 0.6; same order of directions",
        e06["fac2"] >= 0.6 and same)  # fmt: skip
    add(
        "simulation",
        "chiller compounds, 25 to 65 m",
        "Watson and de Charentenay",
        f"median ratio {e05['median_ratio_mean']:.2f}",
        "0.67 to 1.5",
        0.67 <= e05["median_ratio_mean"] <= 1.5,
    )
    add(
        "measurement",
        "field condenser",
        "Maulbetsch and co-authors",
        f"rise up to {e06['buoyant_max_f']:.1f} F",
        "within 0 to 10 F",
        e06["buoyant_max_f"] <= 10,
    )
    add("measurement", "air downwind of data centers", "Sailor and co-authors", f"FAC2 {e15['fac2_full']:.2f}, mean ratio {e15['mean_ratio_full']:.2f}", "FAC2 0.5; bias within 50%",
        e15["fac2_full"] >= 0.5 and abs(e15["mean_ratio_full"] - 1) <= 0.5)  # fmt: skip
    m = e16["evaluation"]
    k = m["model"]
    limit = max(1.0, 0.2 * k["mean_observed_k"])
    best = min(v["rmse_k"] for n, v in m["baselines"].items() if n != "power-law regression")
    add("held-out simulation", "reduced model", f"{m['runs']} unseen runs", f"error {k['rmse_k']:.2f} K, FAC2 {k['fac2']:.2f}, bias {k['fractional_bias']:.2f}",
        f"{limit:.1f} K, 0.9, 0.15; 70% of the best reference rule ({best:.1f} K)",
        k["rmse_k"] <= limit and k["fac2"] >= 0.9 and abs(k["fractional_bias"]) <= 0.15 and k["rmse_k"] <= 0.7 * best)  # fmt: skip
    add(
        "held-out simulation",
        "coverage of 90% intervals",
        f"{m['runs']} unseen runs",
        f"{100 * m['coverage_90']:.0f}%",
        "82 to 97%",
        0.82 <= m["coverage_90"] <= 0.97,
    )
    return rows


def main() -> None:
    rows = validation_rows()
    left = ">{\\raggedright\\arraybackslash}p{%.2f\\textwidth}"
    columns = "@{}" + "".join(left % width for width in (0.18, 0.16, 0.28, 0.20)) + "l@{}"
    tabular(columns, ["Comparison", "Reference", "Result", "Criterion", "Outcome"],
            [[escape(r[k]) for k in ("name", "reference", "result", "criterion", "outcome")] for r in rows], "validation")  # fmt: skip
    h = read("hypotheses")
    tabular("@{}lp{0.42\\textwidth}p{0.34\\textwidth}l@{}", ["", "Estimate", "Criterion", "Outcome"],
            [[k, escape(v["estimate"]), escape(v["criterion"]), v["verdict"]] for k, v in h.items() if k != "H8"], "hypotheses")  # fmt: skip
    e18 = read("e18")
    facts = {"R1": "169 MW of IT capacity on 34 ha \\cite{sailor2026}; 220 MW total at an assumed ratio of 1.3", "R2": "400 MW supply agreement \\cite{calpine2025}",
             "R3": "about 600 MW on about 280 acres \\cite{nprillinois2026}"}  # fmt: skip
    q = lambda c, k, s, d: f"{s * c[k]['median']:.{d}f} ({s * c[k]['p5']:.{d}f}--{s * c[k]['p95']:.{d}f})"
    tabular("@{}lp{0.3\\textwidth}lccc@{}", ["Case", "Public anchor", "Climate", "Rise (K)", "IT power lost (\\%)", "Lost (MW)"],
            [[k, facts[k], c["climate"], q(c, "rise_t996_k", 1, 1), q(c, "loss_t996", 100, 1), q(c, "mw_lost_t996", 1, 0)] for k, c in e18["cases"].items()], "cases")  # fmt: skip
    p = read("e16")["posterior"]
    symbol = {"wind": "$c_1$, wind mixing", "venting": "$c_2$, buoyant venting", "discharge": "$c_3$, discharge momentum", "capture": "$c_4$, capture by wind",
              "side": "$c_5$, side supply", "sheltering": "$\\ell_s$ over lane width", "aligned": "factor on $\\ell_s$, wind along lanes",
              "pitch_m": "$\\ell_m$ (m), set",
              "fetch_m": "$\\ell_f$ (m)", "edge_m": "$\\ell_y$ (m)", "roof": "factor on wind supply, roofs", "scatter": "residual scatter of $\\ln\\bar\\theta$"}  # fmt: skip
    tabular("@{}lcccc@{}", ["Constant", "Median", "95\\% interval", "Profile interval", "Identified"],
            [[symbol[k], f"{v['median']:.3g}", f"{v['low']:.3g}--{v['high']:.3g}", f"{v['profile_low']:.3g}--{v['profile_high']:.3g}", "yes" if v["identified"] else "no"]
             for k, v in p.items() if k != "pitch_m"], "posterior")  # fmt: skip
    t = load().sort_values("name")
    lines = ["\\begin{longtable}{@{}lrrrrrrrrr@{}}", "\\toprule", "Run & $q$ & $U$ & $L$ & $W$ & $\\Delta T_0$ & lane & height & $\\bar\\theta$ & s.e. \\\\",
             "\\midrule", "\\endhead"]  # fmt: skip
    for r in t[t.arrays > 0].itertuples():
        name = r.name.replace("_", chr(92) + "_")
        lines.append(f"{name} & {r.q / 1e3:.1f} & {r.wind:.2f} & {r.length:.0f} & {r.width:.0f} & {r.air_rise:.1f} & {r.lane:.1f} & {r.base:.0f} & {r.theta:.2f} & {r.se:.2f} \\\\"
                     if isinstance(r.name, str) else "")  # fmt: skip
    lines += ["\\bottomrule", "\\end{longtable}"]
    (TABLES / "runs.tex").write_text("\n".join(lines) + "\n")
    report = ["# Validation report", "", "Every comparison made in the program, with the criterion set before it was made. Values come from `results/`.", "",
              "| Level | Comparison | Reference | Result | Criterion | Outcome |", "|---|---|---|---|---|---|"]  # fmt: skip
    report += [f"| {r['level']} | {r['name']} | {r['reference']} | {r['result']} | {r['criterion']} | {r['outcome']} |" for r in rows]
    report += ["", "## Hypotheses", "", "| | Estimate | Criterion | Outcome |", "|---|---|---|---|"]
    report += [f"| {k} | {v['estimate']} | {v['criterion']} | {v['verdict']} |" for k, v in h.items() if k != "H8"]
    notes = ROOT / "docs" / "validation_notes.md"
    if notes.exists():
        report += ["", notes.read_text().strip()]
    (ROOT / "docs" / "validation_report.md").write_text("\n".join(report) + "\n")
    for r in rows:
        print(f"{r['outcome']:9s} {r['name']}: {r['result']} [{r['criterion']}]")


if __name__ == "__main__":
    main()
