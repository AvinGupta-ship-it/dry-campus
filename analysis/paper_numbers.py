"""Writes every number quoted in the manuscript as a LaTeX macro, from the result files."""

from __future__ import annotations

import json

import numpy as np

from common import RESULTS, ROOT
from les_table import load


def read(name: str) -> dict:
    return json.loads((RESULTS / f"{name}.json").read_text())


def fmt(value: float, digits: int = 1) -> str:
    return f"{value:.{digits}f}"


def collect() -> dict[str, str]:
    t = load()
    arrays = t[t.arrays > 0]
    e01, e04, e05, e06, e07 = (read(n) for n in ("e01_e03", "e04", "e05", "e06", "e07"))
    e08, e09, e11, e13, e15, e16 = (read(n) for n in ("e08", "e09", "e11_e12", "e13_e14", "e15", "e16"))
    e17, e18, e19, e21, e22, dig = (read(n) for n in ("e17", "e18", "e19", "e21", "e22", "digitization"))
    relative = (arrays.se / arrays.theta).dropna()
    limited = [json.loads(p.read_text())["diagnostics"].get("limited_fraction", 0.0) for p in (RESULTS / "les").glob("*.json")]
    out: dict[str, str] = {}

    def put(name: str, value: object) -> None:
        out[name] = str(value)

    put("RunCount", len(t))
    put("TrainCount", int(((t.campaign == "C1") & (t.split == "train")).sum()))
    put("CalibrationCount", e16["training_runs"])
    put("HeldoutCount", int((t.split == "heldout").sum()))
    put("HeldoutUsed", e16["evaluation"]["runs"])
    put("CoreHours", fmt(t.seconds.sum() / 3600, 0))
    put("LimitedPercent", fmt(100 * np.quantile(limited, 0.99) + 0.05, 1))
    put("InflowMax", fmt(max(t.inflow_theta.abs().max(), 0.001), 3))
    put("SamplingShare", fmt(100 * (relative < 0.02).mean(), 0))
    put("SamplingMax", 2)
    put("HeatClosureMax", fmt(100 * (t.heat_closure - 1).abs().max(), 1))
    put("DigitizeRms", fmt(100 * (10 ** dig["hall_waters"]["model_check_rms_decades"] - 1), 0))
    cross = e05.get("cross_code", [])
    put("CrossCodeCount", len(cross))
    # verification
    order = e01["order"]
    put("OrderMomentum", fmt(min(v for k, v in order.items() if k.startswith("momentum"))))
    put("OrderScalar", fmt(order["scalar"]))
    amd = e01["surface_layer"]["amd_z0_0.1"]
    put("ShearMean", fmt(amd["shear_mean"], 2))
    smag = e01["surface_layer"]["smagorinsky_z0_0.1"]
    put("ShearSmagorinsky", fmt(smag["shear_mean"], 2))
    plume = e01["plumes"]["amd"]
    put("PlumeVelocity", fmt(plume["velocity_exponent"], 2))
    put("PlumeTemperature", fmt(plume["temperature_exponent"], 2))
    put("BentExponent", fmt(plume["bent_exponent"], 2))
    put("BentCoefficient", fmt(plume["bent_coefficient"], 2))
    put("BentExponentNoise", fmt(plume["bent_exponent_noise"], 2))
    put("BentCoefficientNoise", fmt(plume["bent_coefficient_noise"], 2))
    put("ShearMax", fmt(amd["shear_max"], 2))
    # convergence
    put("GridLn", fmt(100 * e07["summary"]["u_grid_ln_theta"], 0))
    put("GridLnWorst", fmt(100 * e07["summary"]["u_grid_ln_worst"], 0))
    put("ClosureBias", fmt(100 * (np.exp(e07["closure"]["mean_ln_ratio"]) - 1), 0))
    put("ClosureRms", fmt(100 * e07["closure"]["rms_ln"], 0))
    put("ClosurePairs", e07["closure"]["pairs"])
    put("ProjectionMax", fmt(100 * max(abs(np.exp(v) - 1) for v in e07["projection"].values()), 1))
    changes = [abs(v["theta_ratio"] - 1) for d in e07["domain"].values() for v in d.values()] + [
        abs(e07[k]["theta_ratio"] - 1) for k in ("courant", "seed")
    ]
    put("DomainMax", fmt(100 * max(changes) + 0.05, 1))
    put("DigitizeGrid", dig["hall_waters"]["grid_points"])
    put("DigitizeAxis", fmt(dig["hall_waters"]["axis_rms_decades"], 3))
    for key, tag in (("length", "Length"), ("smaller", "Smaller"), ("constant", "Constant")):
        put(f"Cv{tag}", fmt(e16["closures"][key]["cv_rms_ln"], 3))
    # wind tunnel
    for key, name in (("all", "Tunnel"), ("smagorinsky", "TunnelSmag"), ("published_fit", "TunnelFit"), ("near_field", "TunnelNear")):
        s = e04.get(key)
        if s:
            put(f"{name}Fac", fmt(100 * s["fac2"], 0))
            put(f"{name}Bias", fmt(np.exp(s["mean_log_bias"]), 2))
            put(f"{name}N", s["n"])
    w = e04["worst_ratio"]
    put("LambdaSim", fmt(w["simulated_x1.2"], 2))
    put("LambdaObs", fmt(w["measured_x1.2"], 2))
    put("LambdaLow", fmt(w["measured_bracket_x1.2"][0], 2))
    put("LambdaHigh", fmt(w["measured_bracket_x1.2"][1], 2))
    put("CompoundRatio", fmt(e05["median_ratio_mean"], 2))
    put("CompoundRatioWorst", fmt(e05["median_ratio_worst"], 2))
    put("CondenserFac", fmt(100 * e06["fac2"], 0))
    put("CondenserBias", fmt(e06["fractional_bias"], 2))
    put("CondenserBuoyantMax", fmt(e06["buoyant_max_f"], 1))
    # scaling
    h = e08["tests"]["H1a_H1b"]
    put("ExpN", fmt(h["n"], 2))
    put("ExpNLow", fmt(h["n_low"], 2))
    put("ExpNHigh", fmt(h["n_high"], 2))
    put("ExpP", fmt(h["p"], 2))
    put("ExpPLow", fmt(h["p_low"], 2))
    put("ExpPHigh", fmt(h["p_high"], 2))
    base = e08["series"]["base"]
    for q, tag in (("4000.0", "Four"), ("11000.0", "Eleven"), ("18000.0", "Eighteen"), ("27000.0", "TwentySeven")):
        put(f"Peak{tag}", fmt(base[q]["rise"]))
        put(f"Wind{tag}", fmt(base[q]["wind"]))
    winds = [v["wind"] for k, v in base.items() if k not in ("local_n", "overall")]
    put("WindMin", fmt(min(winds)))
    put("WindMax", fmt(max(winds)))
    local = list(base["local_n"].values())
    put("LocalNFirst", fmt(local[0], 2))
    put("LocalNLast", fmt(local[-1], 2))
    for name, tag in (("L_q20_U4", "Four"), ("L_q20_U7", "Seven"), ("L_q20_U10", "Ten")):
        s = e09["H2"].get(name)
        if s:
            put(f"Saturation{tag}", fmt(s["ratio_free_line"], 2))
            put(f"Saturation{tag}Low", fmt(s["low"], 2))
            put(f"Saturation{tag}High", fmt(s["high"], 2))
    seven = e09["series"]["L_q20_U7"]
    lengths = [e09["series"][f"L_q20_U{u}"]["rise"][-1] for u in (4, 7, 10)]
    put("LongMin", fmt(min(lengths), 0))
    put("LongMax", fmt(max(lengths), 0))
    put("LongRise", fmt(seven["rise"][-1]))
    put("ShortRise", fmt(seven["rise"][0]))
    put("PitchRatio", fmt(e11["pitch"]["ratio_4.5_to_2.25"], 2))
    put("ExpFine", fmt(e07["crest"]["exponent_finer_grid"], 2))
    put("ExpSmag", fmt(e07["crest"]["exponent_smagorinsky"], 2))
    put("FineChange", fmt(100 * max(abs(a / b - 1) for a, b in zip(e07["crest"]["finer_grid"], e07["crest"]["production"], strict=True)), 0))
    ratios = e07["summary"]["production_over_fine_theta"]
    put("GridLowMin", fmt(100 * (1 - max(ratios)), 0))
    put("GridLowMax", fmt(100 * (1 - min(ratios)), 0))
    passive = dict(zip(e08["passive"]["wind"], e08["passive"]["rise"], strict=True))
    put("PassiveSlow", fmt(passive[1.0]))
    put("PassiveFast", fmt(passive[14.0]))
    flat = [t.set_index("name").loc[f"E08_q{q}_U{u}"].theta / base[f"{q}000.0"]["rise"] for q in (11, 14, 18, 22, 27) for u in ("3.5", "5", "7")]
    put("FlatCrest", fmt(100 * (1 - min(flat)), 0))
    momentum = e08["tests"]["H1c_momentum"][0]
    put("MomentumN", fmt(momentum["n"], 2))
    put("MomentumFr", fmt(momentum["froude"]))
    g = e11["geometry"]
    for key, tag in (("intake3", "IntakeThree"), ("intake4", "IntakeFour"), ("lane3", "LaneThree"), ("lane12", "LaneTwelve"), ("screen3", "Screen"),
                     ("dir45", "Oblique"), ("dir90", "Along")):  # fmt: skip
        put(f"{tag}Change", fmt(100 * (np.exp(g[key]["ln_ratio"]) - 1), 0))
    roof = [100 * (v["theta"] / v["yard"] - 1) for v in e11["mounting"].values()]
    put("RoofMin", fmt(max(roof), 0))
    put("RoofMax", fmt(min(roof), 0))
    for c in e05["cross_code"]:
        tag = ("Coarse" if c["dx_m"] > 1.5 else "Fine") + c["scheme"].capitalize()
        put(f"Cross{tag}", fmt(c["openfoam_k"]))
        put(f"CrossOurs{tag}", fmt(c["ventles_k"]))
        put(f"CrossRatio{tag}", fmt(c["openfoam_k"] / c["ventles_k"], 2))
    # downwind
    put("Elasticity", fmt(e13["H3"]["mean_elasticity_f_above_0.05"], 2))
    put("ElasticityShare", fmt(100 * e13["H3"]["share_below_0.25"], 0))
    for key, tag in (("wake_ground", "Ground"), ("wake_roof_level", "Roof")):
        c = e13[key]
        put(f"Lift{tag}", fmt(c["constants"]["lift"], 1))
        put(f"WakeRms{tag}", fmt(c["rms_ln"], 2))
        put(f"WakeRmsPublished{tag}", fmt(c["rms_ln_published"], 2))
    # field
    for tag, s in e15["traverses"].items():
        put(f"Field{tag.upper()}Observed", fmt(s["observed_k"]))
        full = s["simulated_k"]["full"]
        put(f"Field{tag.upper()}Full", fmt(full, 2 if full > 0.01 else 3))
        put(f"Field{tag.upper()}Passive", fmt(s["simulated_k"]["passive"], 1))
    # reduced model
    ev = e16["evaluation"]
    put("ModelRmse", fmt(ev["model"]["rmse_k"]))
    put("ModelMean", fmt(ev["model"]["mean_observed_k"]))
    put("ModelFac", fmt(100 * ev["model"]["fac2"], 0))
    put("ModelBias", fmt(ev["model"]["fractional_bias"], 2))
    put("Coverage", fmt(100 * ev["coverage_90"], 0))
    others = {k: v["rmse_k"] for k, v in ev["baselines"].items() if k != "power-law regression"}
    put("BaselineBest", fmt(min(others.values())))
    put("BaselineBestName", min(others, key=lambda k: others[k]).split(" ", 1)[1])
    put("RegressionRmse", fmt(ev["baselines"]["power-law regression"]["rmse_k"]))
    put("WorstFactor", fmt(e16["worst_ratio"]["factor"], 2))
    put(
        "SelectedDepth",
        {"length": "the array length", "smaller": "the smaller of length and width", "constant": "a constant depth"}[e16["selected"]],
    )
    put("DepthPitch", fmt(e16["posterior"]["pitch_m"]["median"], 0))
    # climate and consequences
    o = {k: v for k, v in e17["climates"].items() if k.endswith("_q20")}
    put("OmegaMin", fmt(min(v["omega"] for v in o.values()), 2))
    put("OmegaMax", fmt(max(v["omega"] for v in o.values()), 2))
    put("OmegaCount", e17["H4"]["q20"]["above_1.1"])
    put("HotShareMin", fmt(100 * min(v["share_of_worst"] for v in o.values()), 0))
    put("HotShareMax", fmt(100 * max(v["share_of_worst"] for v in o.values()), 0))
    for key, c in e18["cases"].items():
        n = {"R1": "One", "R2": "Two", "R3": "Three"}[key]
        put(f"Loss{n}", fmt(100 * c["loss_t996"]["median"]))
        put(f"Loss{n}Low", fmt(100 * c["loss_t996"]["p5"]))
        put(f"Loss{n}High", fmt(100 * c["loss_t996"]["p95"]))
        put(f"Rise{n}", fmt(c["rise_t996_k"]["median"]))
        put(f"Rise{n}Low", fmt(c["rise_t996_k"]["p5"]))
        put(f"Rise{n}High", fmt(c["rise_t996_k"]["p95"]))
        put(f"Lost{n}", fmt(c["mw_lost_t996"]["median"], 0))
        put(f"Beyond{n}", fmt(100 * c["share_beyond_curves"]["median"], 0))
    lev = [v for v in e19["leverage"].values() if "leverage" in v]
    put("LeverageMin", fmt(min(v["leverage"] for v in lev)))
    put("LeverageMax", fmt(max(v["leverage"] for v in lev)))
    put("LeverageCount", e19["H6"]["low_bound_at_least_5"])
    put("LeverageEligible", e19["H6"]["eligible"])
    put("ConsolidationFavored", e21["H7"]["favors_consolidation"])
    put("DispersionFavored", e21["H7"]["favors_dispersion"])
    put("LayoutPoints", e21["H7"]["points"])
    put("Isolated", fmt(e22["controls"]["iii_isolated_unit"]["rise_k"], 2))
    return out


def main() -> None:
    values = collect()
    lines = [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in sorted(values.items())]
    (ROOT / "paper" / "main" / "numbers.tex").write_text("\n".join(lines) + "\n")
    (RESULTS / "paper_numbers.json").write_text(json.dumps(values, indent=1, sort_keys=True))
    print(len(values), "macros")
    print(json.dumps(values, indent=0, sort_keys=True))


if __name__ == "__main__":
    main()
