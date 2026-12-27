"""E07: grid, domain, sampling, time step, inflow realization and subgrid closure."""

from __future__ import annotations

import json

import numpy as np
from ventles.stats import grid_convergence

from common import save_json
from les_table import load


def main() -> None:
    t = load("E07_*").set_index("name")
    payload: dict = {"grid": {}, "domain": {}, "closure": {}}
    for tag in "abc":
        rows = [t.loc[f"E07_grid_{tag}_dx{dx}"] for dx in ("0.75", "1.125", "1.5")]
        entry = {}
        for quantity in ("theta", "worst", "r_d20_z2"):
            fine, medium, coarse = (float(r[quantity]) for r in rows)
            h = [np.cbrt(r.dx**2 * r.dz) for r in rows]
            ratio = float(np.sqrt(h[2] / h[0]))
            g = grid_convergence(fine, medium, coarse, ratio)
            entry[quantity] = {"fine": fine, "medium": medium, "coarse": coarse, "coarse_over_fine": coarse / fine, **g,
                               "gci_coarse": 1.25 * abs(coarse - g["extrapolated"]) / coarse}  # fmt: skip
        payload["grid"][tag] = entry
    for tag in "ae":
        base = t.loc[f"E07_base_{tag}"]
        payload["domain"][tag] = {
            name: {"theta_ratio": float(t.loc[f"E07_domain_{tag}_{name}"].theta / base.theta),
                   "worst_ratio": float(t.loc[f"E07_domain_{tag}_{name}"].worst / base.worst)} for name in ("M", "L")
        }  # fmt: skip
    base = t.loc["E07_base_a"]
    for key in ("courant", "seed"):
        r = t.loc[f"E07_{key}_a"]
        payload[key] = {
            "theta_ratio": float(r.theta / base.theta),
            "worst_ratio": float(r.worst / base.worst),
            "base_se": float(base.se / base.theta),
        }
    smag = t[t.index.str.startswith("E07_smag_")]
    main_runs = load("E08_*").set_index("name")
    pairs = [(n, r.theta, main_runs.loc["E08_" + n[9:]].theta) for n, r in smag.iterrows() if "E08_" + n[9:] in main_runs.index]
    log = np.array([np.log(a / b) for _, a, b in pairs])
    payload["closure"] = {"pairs": len(pairs), "mean_ln_ratio": float(log.mean()), "sd_ln_ratio": float(log.std(ddof=1)),
                          "rms_ln": float(np.sqrt((log**2).mean())), "max_abs_ln": float(np.abs(log).max()),
                          "runs": {n: float(np.log(a / b)) for n, a, b in pairs}}  # fmt: skip
    step = t[t.index.str.startswith("E07_step_")]
    payload["projection"] = {n: float(np.log(r.theta / main_runs.loc["E08_" + n[9:]].theta)) for n, r in step.iterrows()}
    repeats = np.log([payload["courant"]["theta_ratio"], payload["seed"]["theta_ratio"]]).tolist() + list(payload["projection"].values())
    crest = []
    for q in ("11", "14", "18", "22"):
        ref = main_runs.loc[f"E08_q{q}_U5"]
        fine, other = t.loc[f"E07_crest_q{q}_U5"], t.loc[f"E07_smag_q{q}_U5"]
        crest.append((float(q), float(ref.theta), float(fine.theta), float(other.theta)))
    c = np.array(crest)
    slopes = [float(np.polyfit(np.log(c[:, 0]), np.log(c[:, i]), 1)[0]) for i in (1, 2, 3)]
    payload["crest"] = {
        "heat_density": c[:, 0].tolist(), "production": c[:, 1].tolist(), "finer_grid": c[:, 2].tolist(), "smagorinsky": c[:, 3].tolist(),
        "exponent_production": slopes[0], "exponent_finer_grid": slopes[1], "exponent_smagorinsky": slopes[2],
        "ln_finer_over_production": float(np.log(c[:, 2] / c[:, 1]).mean()),
    }  # fmt: skip
    ratios = np.array([[e[q]["coarse_over_fine"] for q in ("theta", "worst")] for e in payload["grid"].values()])
    payload["summary"] = {
        "repeat_scatter_ln": float(np.sqrt(np.mean(np.square(repeats)) / 2)), "u_closure_ln": payload["closure"]["rms_ln"],
        "production_over_fine_theta": ratios[:, 0].tolist(), "production_over_fine_worst": ratios[:, 1].tolist(),
        "u_grid_ln_theta": float(np.sqrt(np.mean(np.log(ratios[:, 0]) ** 2))), "u_grid_ln_worst": float(np.sqrt(np.mean(np.log(ratios[:, 1]) ** 2))),
    }  # fmt: skip
    save_json("e07", payload)
    print(json.dumps(payload, indent=1))


if __name__ == "__main__":
    main()
