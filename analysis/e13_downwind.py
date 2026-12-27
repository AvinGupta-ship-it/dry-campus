"""E13 and E14: warming downwind of a block, its elasticity, the wake constants, and superposition of blocks."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from drywake.campus import campus_rise
from drywake.types import RHO_CP, Ambient, Array, Block, Campus
from drywake.wake import PUBLISHED, WakeClosure, response
from scipy.optimize import least_squares

from calibration import CLOSURE_PATH
from common import LES, ROOT, save_json
from les_table import numerical_error

HEIGHT = 15.0  # block and units
SEED = 13


def receptors(match: str) -> pd.DataFrame:
    rows = []
    for path in sorted(LES.glob(match)):
        d = json.loads(path.read_text())
        a = d["case"]["arrays"][0]
        n = round(a["length_m"] / (a["strip_m"] + a["lane_m"]))
        heat = a["heat_density_w_m2"] * n * (a["strip_m"] + a["lane_m"]) * a["width_m"]
        for name, theta in d["receptor_k"].items():
            x, z = name[1:].split("_z")
            rows.append({"name": d["case_id"], "q": a["heat_density_w_m2"], "heat": heat, "width": a["width_m"], "wind": d["case"]["wind_m_s"],
                         "x_over_block": float(x), "distance": float(x) * 12.0, "z": float(z), "theta": theta, "se": d["receptor_se_k"][name]})  # fmt: skip
    t = pd.DataFrame(rows)
    t["f_star"] = 9.81 / 313 * t.heat / RHO_CP / (np.pi * t.wind**3 * t.width)
    scale = HEIGHT ** (4 / 3) * np.minimum(t.width, 8 * HEIGHT) ** (2 / 3)
    t["base"] = t.heat / (RHO_CP * t.wind * scale)
    t["c_star"], t["c_se"] = t.theta / t.base, t.se / t.base
    return t


def fit_wake(t: pd.DataFrame) -> tuple[WakeClosure, dict]:
    """Re-estimate lift, power, near and growth with log-normal priors of 30 percent about the published fit."""
    centre = np.log([PUBLISHED.lift, PUBLISHED.power, PUBLISHED.near, PUBLISHED.growth])
    floor = 0.02
    keep = t.theta > floor
    x, f = (t.distance / HEIGHT).to_numpy()[keep], t.f_star.to_numpy()[keep]
    y = np.log(t.c_star.to_numpy()[keep])
    sd = np.hypot((t.se / t.theta).to_numpy()[keep], 0.25)

    def residual(p: np.ndarray, prior: bool = True) -> np.ndarray:
        k = WakeClosure(*np.exp(p))
        r = (np.log(response(f, x, k)) - y) / sd
        return np.concatenate([r, (p - centre) / 0.6]) if prior else r

    best = least_squares(residual, centre, loss="soft_l1")
    k = WakeClosure(*np.exp(best.x))
    rng = np.random.default_rng(SEED)
    names = t.name.to_numpy()[keep]
    unique = np.unique(names)
    draws = []
    for _ in range(300):
        pick = np.concatenate([np.flatnonzero(names == n) for n in rng.choice(unique, len(unique))])
        g = lambda p, i=pick: np.concatenate([residual(p, False)[i], (p - centre) / 0.6])
        draws.append(np.exp(least_squares(g, best.x, loss="soft_l1").x))
    rms = float(np.sqrt(np.mean((residual(best.x, False) * sd) ** 2)))
    base = float(np.sqrt(np.mean((np.log(response(f, x, PUBLISHED)) - y) ** 2)))
    return k, {"constants": dict(zip(("lift", "power", "near", "growth"), np.exp(best.x).round(5).tolist(), strict=True)),
               "low": np.quantile(draws, 0.025, axis=0).round(5).tolist(), "high": np.quantile(draws, 0.975, axis=0).round(5).tolist(),
               "rms_ln": rms, "rms_ln_published": base, "points": int(keep.sum()), "excluded_below_k": floor}  # fmt: skip


def elasticities(t: pd.DataFrame) -> list[dict]:
    """Local slope of ln(rise) on ln(heat) at fixed wind and distance, with its error."""
    out = []
    noise = numerical_error()["scatter"]
    for (wind, x, z), g in t.groupby(["wind", "x_over_block", "z"]):
        g = g.sort_values("q")
        lq, lt, se = np.log(g.q.to_numpy()), np.log(np.maximum(g.theta.to_numpy(), 1e-6)), (g.se / g.theta).to_numpy()
        for i in range(len(g) - 1):
            step = lq[i + 1] - lq[i]
            out.append({"wind": wind, "x_over_block": x, "z": z, "f_star": float(np.sqrt(g.f_star.iloc[i] * g.f_star.iloc[i + 1])),
                        "elasticity": float((lt[i + 1] - lt[i]) / step), "se": float(np.sqrt(se[i] ** 2 + se[i + 1] ** 2 + 2 * noise**2) / step),
                        "theta": float(g.theta.iloc[i + 1])})  # fmt: skip
    return out


def superposition(wake: WakeClosure) -> dict:
    """Rise of each block above the first block of the row, simulated and predicted by three rules."""
    rows = []
    for path in sorted(LES.glob("E14_*.json")):
        d = json.loads(path.read_text())
        case = d["case"]
        mean = np.array(d["theta_mean_k"])
        layout = d["case_id"].split("_q")[0][4:]
        rows.append({"name": d["case_id"], "layout": layout, "wind": case["wind_m_s"], "split": d["split"], "rise": mean.tolist(),
                     "heat_weighted": float(mean.mean()), "worst": float(max(d["theta_worst_k"])), "blocks": len(mean)})  # fmt: skip
        if len(mean) == 1:
            continue
        x = np.array([a["x_m"] for a in case["arrays"]])
        y = np.array([a["y_m"] for a in case["arrays"]])
        a = case["arrays"][0]
        array = Array(a["length_m"], a["width_m"], a["heat_density_w_m2"] * a["length_m"] * a["width_m"], a["air_rise_k"], 12.0, 0.5,
                      a["intake_m"], a["lane_m"], "roof")  # fmt: skip
        campus = Campus(tuple(Block(array, float(yi), float(-xi)) for xi, yi in zip(x, y, strict=True)))
        first = float(mean[np.argmin(x)]) if layout.startswith("line") else float(mean[:2].mean())
        rows[-1]["extra"] = (mean - first).tolist()
        for rule in ("linear", "pooled"):
            predicted = campus_rise(campus, Ambient(wind_m_s=case["wind_m_s"], direction_deg=0.0), None, wake, rule)
            rows[-1][rule] = (predicted - predicted[np.argmin(x)]).tolist()
    errors: dict[str, dict[str, float]] = {}
    for split in ("train", "heldout"):
        chosen = [r for r in rows if r["split"] == split and "extra" in r and not r["layout"].startswith("abreast")]
        errors[split] = {}
        for rule in ("linear", "pooled"):
            e = np.concatenate([np.array(r[rule])[1:] - np.array(r["extra"])[1:] for r in chosen]) if chosen else np.array([np.nan])
            level = np.concatenate([np.array(r["rise"])[1:] for r in chosen]) if chosen else np.array([np.nan])
            errors[split][rule] = float(np.sqrt(np.mean(e**2)))
            errors[split][f"{rule}_relative_to_rise"] = float(np.sqrt(np.mean(e**2)) / level.mean())
        errors[split]["no_interaction"] = (
            float(np.sqrt(np.mean(np.concatenate([np.array(r["extra"])[1:] for r in chosen]) ** 2))) if chosen else np.nan
        )
    return {"runs": rows, "rmse_k": errors}


def main() -> None:
    t = receptors("E13_*.json")
    wake, report = fit_wake(t[t.z < 3])
    roof_wake, roof_report = fit_wake(t[t.z > 3])
    e = pd.DataFrame(elasticities(t))
    strong = e[(e.f_star >= 0.05) & (e.x_over_block >= 2) & (e.theta > 0.05)]
    weights = 1 / strong.se**2
    pooled = float((weights * strong.elasticity).sum() / weights.sum()) if len(strong) else np.nan
    spread = float(np.sqrt((weights * (strong.elasticity - pooled) ** 2).sum() / weights.sum())) if len(strong) else np.nan
    payload = {
        "wake_ground": report, "wake_roof_level": roof_report,
        "elasticity": json.loads(e.round(4).to_json(orient="records")),
        "H3": {"mean_elasticity_f_above_0.05": pooled, "spread": spread, "points": len(strong),
               "share_below_0.25": float((strong.elasticity <= 0.25).mean()) if len(strong) else np.nan},
        "superposition_ground_constants": superposition(wake), "superposition_roof_constants": superposition(roof_wake)["rmse_k"],
    }  # fmt: skip
    stored = json.loads(CLOSURE_PATH.read_text())
    stored["wake"] = {"median": roof_report["constants"] | {"spread": PUBLISHED.spread}, "residual_sd_ln": roof_report["rms_ln"],
                      "ground": report["constants"] | {"spread": PUBLISHED.spread}, "ground_residual_sd_ln": report["rms_ln"]}  # fmt: skip
    CLOSURE_PATH.write_text(json.dumps(stored, indent=1))
    t.to_csv(ROOT / "results" / "e13_receptors.csv", index=False, float_format="%.5g")
    save_json("e13_e14", payload, seed=SEED)
    print(json.dumps({k: v for k, v in payload.items() if k not in ("elasticity",)}, indent=1)[:6000])


if __name__ == "__main__":
    main()
