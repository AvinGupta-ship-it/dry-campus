"""E04: simulated lofting of a buoyant release from a block against the measurements of Hall and Waters."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from drywake.calibrate import scores
from drywake.types import RHO_CP
from drywake.wake import response

from common import LES, ROOT, save_json

HEIGHT, WIDTH, WIND = 10.0, 20.0, 5.0
SCALE = HEIGHT ** (4 / 3) * WIDTH ** (2 / 3)
OBSERVED = ROOT / "data" / "digitized" / "hall_waters_fig4_1.csv"


def simulated() -> pd.DataFrame:
    rows = []
    for path in sorted(LES.glob("V3_*.json")):
        d = json.loads(path.read_text())
        _, series, tag = d["case_id"].split("_")
        heat = d["case"]["releases"][0]["heat_w"]
        for name, theta in d["receptor_k"].items():
            rows.append(
                {
                    "series": series,
                    "f_star": float(tag[1:]),
                    "z0_over_h": d["case"]["roughness_m"] / HEIGHT,
                    "x_over_h": float(name[1:]),
                    "c_star": theta * RHO_CP * WIND * SCALE / heat,
                    "se": d["receptor_se_k"][name] * RHO_CP * WIND * SCALE / heat,
                    "wind": d["wind_10m_m_s"],
                }
            )
    return pd.DataFrame(rows)


def peak(ratio: np.ndarray, value: np.ndarray) -> float:
    """Buoyancy ratio of largest ratio * concentration, from a parabola through the three highest points."""
    y = np.log(ratio * value)
    i = int(np.clip(np.argmax(y), 1, len(y) - 2))
    a, b, _ = np.polyfit(np.log(ratio[i - 1 : i + 2]), y[i - 1 : i + 2], 2)
    return float(np.exp(-b / (2 * a))) if a < 0 else float(ratio[i])


def main() -> None:
    sim, obs = simulated(), pd.read_csv(OBSERVED)
    rows = []
    for o in obs.itertuples():
        for series in sim.series.unique():
            s = sim[(sim.series == series) & np.isclose(sim.z0_over_h, o.z0_over_h) & np.isclose(sim.x_over_h, o.x_over_h)].sort_values(
                "f_star"
            )
            if len(s) < 4 or not s.f_star.min() * 0.7 <= o.f_star <= s.f_star.max() * 1.4:
                continue
            value = np.exp(np.interp(np.log(o.f_star), np.log(s.f_star), np.log(np.maximum(s.c_star, 1e-6))))
            rows.append({"series": series, "x_over_h": o.x_over_h, "z0_over_h": o.z0_over_h, "f_star": o.f_star, "observed": o.c_star,
                         "simulated": value, "published_fit": float(response(o.f_star, o.x_over_h)), "status": o.status, "u_ln": o.u_ln_c})  # fmt: skip
    pairs = pd.DataFrame(rows)
    main_set = pairs[pairs.series.isin(["smooth", "rough"])]
    near = main_set[main_set.x_over_h < 2]

    def summary(frame: pd.DataFrame, column: str) -> dict[str, float]:
        s = scores(frame[column], frame.observed, floor=0.0)
        log = np.log(frame[column] / frame.observed)
        rng = np.random.default_rng(0)
        boot = [log.sample(frac=1, replace=True, random_state=int(rng.integers(1 << 31))).mean() for _ in range(2000)]
        return {"n": len(frame), "fac2": s["fac2"], "mean_log_bias": float(log.mean()), "rms_log": float(np.sqrt((log**2).mean())),
                "log_bias_low": float(np.quantile(boot, 0.025)), "log_bias_high": float(np.quantile(boot, 0.975))}  # fmt: skip

    payload = {
        "all": summary(main_set, "simulated"),
        "near_field": summary(near, "simulated"),
        "by_distance": {str(k): summary(g, "simulated") for k, g in main_set.groupby("x_over_h")},
        "clear_markers_only": summary(main_set[main_set.status == "ok"], "simulated"),
        "smagorinsky": summary(pairs[pairs.series == "smag"], "simulated") if (pairs.series == "smag").any() else None,
        "published_fit": summary(main_set, "published_fit"),
    }
    lam = {}
    for x in (1.2, 12.0, 40.0):
        s = sim[(sim.series == "smooth") & (sim.x_over_h == x)].sort_values("f_star")
        ratio = (np.pi * s.f_star.to_numpy()) ** (1 / 3)
        lam[f"simulated_x{x:g}"] = peak(ratio, s.c_star.to_numpy())
        elastic = np.gradient(np.log(s.c_star.to_numpy()), np.log(s.f_star.to_numpy())) + 1
        lam[f"simulated_elasticity_x{x:g}"] = dict(zip(map(float, s.f_star), map(float, elastic), strict=True))
        o = obs[(obs.x_over_h == x) & (obs.z0_over_h == 0.004)].sort_values("f_star")
        if len(o) >= 5:
            r = (np.pi * o.f_star.to_numpy()) ** (1 / 3)
            i = int(np.argmax(r * o.c_star))
            lam[f"measured_x{x:g}"] = peak(r, o.c_star.to_numpy())
            lam[f"measured_bracket_x{x:g}"] = [float(r[max(i - 1, 0)]), float(r[min(i + 1, len(r) - 1)])]
            slope = np.gradient(np.log(o.c_star.to_numpy()), np.log(o.f_star.to_numpy())) + 1
            lam[f"measured_elasticity_x{x:g}"] = dict(zip(map(float, o.f_star), map(float, slope), strict=True))
    payload["worst_ratio"] = lam
    sim.to_csv(ROOT / "results" / "e04_simulated.csv", index=False)
    pairs.to_csv(ROOT / "results" / "e04_pairs.csv", index=False)
    save_json("e04", payload, [OBSERVED])
    print(json.dumps(payload, indent=1))


if __name__ == "__main__":
    main()
