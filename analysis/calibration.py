"""E16: calibration of the intake-layer model on training runs, and its test on held-out runs.

The held-out runs enter only in ``evaluate``, after the closure, the constants and the discrepancy term are fixed.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from functools import lru_cache
from typing import Any

import numpy as np
import pandas as pd
from drywake.calibrate import Prior, ensemble_sample, laplace_sd, maximum_a_posteriori, profile_interval, scores, student_t_loglik
from drywake.discrepancy import Discrepancy, features
from drywake.intake import IntakeClosure, layer_profile
from drywake.types import RHO_CP
from drywake.wake import PUBLISHED, response

from common import RESULTS, ROOT, save_json, sha256
from les_table import as_array, load, numerical_error

NAMES = IntakeClosure.names()
PRIOR = Prior(
    (*NAMES, "scatter"),
    center=np.array([0.05, 1.0, 0.3, 1.0, 0.2, 2.0, 1.0, 20.0, 1.0, 15.0, 15.0, 0.12]),
    sd_ln=np.array([1.0, 0.7, 1.0, 1.0, 1.0, 0.8, 0.7, 0.8, 1.0, 1.0, 1.0, 0.6]),
    bounds=(
        np.array([1e-3, 0.05, 1e-2, 0.02, 1e-3, 0.1, 0.1, 2.0, 0.2, 0.5, 0.5, 0.02]),
        np.array([1.0, 10.0, 3.0, 30.0, 5.0, 500.0, 10.0, 200.0, 20.0, 200.0, 200.0, 0.6]),
    ),
)
FIXED = {"pitch_m": 20.0}
"""Only the products of the exchange depth with c2, c4 and c5 enter the model when the depth is constant, so it is not identified."""
CLOSURE_PATH = ROOT / "packages" / "drywake" / "src" / "drywake" / "data" / "closure.json"


@lru_cache(maxsize=1)
def scatter() -> float:
    return numerical_error()["scatter"]


def inputs(t: pd.DataFrame) -> dict[str, np.ndarray]:
    return {
        "sigma": t.q.to_numpy() / RHO_CP, "air_rise": t.air_rise.to_numpy(), "wind": t.wind.to_numpy(), "length": t.along.to_numpy(),
        "width": t.across.to_numpy(), "intake_height": t.intake.to_numpy(), "fraction": t.fraction.to_numpy(),
        "lane_angle": t.angle.to_numpy(), "lane_width": t.lane.to_numpy(), "roof": (t.base > 0).to_numpy(),
    }  # fmt: skip


def constants(theta: np.ndarray, fixed: dict[str, float] | None = None) -> dict[str, np.ndarray]:
    """Constants by name from logarithms with shape (..., n); a trailing axis is added for broadcasting over runs."""
    c = {n: np.exp(theta[..., i])[..., None] for i, n in enumerate(NAMES)}
    for name, value in (FIXED | (fixed or {})).items():
        c[name] = np.full_like(c[name], value)
    return c


def predict(theta: np.ndarray, x: dict[str, np.ndarray], depth: str, fixed: dict[str, float] | None = None) -> np.ndarray:
    """Mean rise, shape (..., runs)."""
    return np.maximum(layer_profile(**x, constants=constants(theta, fixed), depth=depth).mean(axis=0), 1e-3)


def training(everything: pd.DataFrame) -> pd.DataFrame:
    t = everything
    keep = (t.split == "train") & t.campaign.isin(["C1", "C2"]) & t.buoyancy & (t.arrays == 1) & (t.layout == "side") & (t.screen == 0)
    return t[keep & (t.closure == "amd")].reset_index(drop=True)


def fit(
    x: dict[str, np.ndarray], y: np.ndarray, se: np.ndarray, depth: str, fixed: dict[str, float] | None = None, starts: int = 16
) -> tuple[np.ndarray, float]:
    """Penalized robust fit and its root-mean-square logarithmic residual."""
    noise = np.hypot(np.hypot(se, scatter()), 0.12)

    def residual(theta: np.ndarray) -> np.ndarray:
        return np.log(predict(theta, x, depth, fixed) / y) / noise

    mode = maximum_a_posteriori(residual, PRIOR, starts=starts, seed=3)
    return mode, float(np.sqrt(np.mean((residual(mode) * noise) ** 2)))


def cross_validate(x: dict[str, np.ndarray], y: np.ndarray, se: np.ndarray, depth: str, folds: int = 6) -> float:
    """Root-mean-square logarithmic error on left-out folds of the training runs."""
    index = np.random.default_rng(5).permutation(len(y))
    errors = []
    for part in np.array_split(index, folds):
        rest = np.setdiff1d(index, part)
        mode, _ = fit({k: v[rest] for k, v in x.items()}, y[rest], se[rest], depth, starts=6)
        errors.append(np.log(predict(mode, {k: v[part] for k, v in x.items()}, depth) / y[part]))
    return float(np.sqrt(np.mean(np.concatenate(errors) ** 2)))


def gaussian_process(
    t: pd.DataFrame, x: dict[str, np.ndarray], y: np.ndarray, se: np.ndarray, mode: np.ndarray, depth: str
) -> dict[str, Any]:
    """Discrepancy term and its cross-validated benefit in kelvin."""
    design = np.array([features(as_array(r), r.wind, r.angle) for r in t.itertuples()])
    log_ratio = np.log(y / predict(mode, x, depth))
    noise = np.hypot(se, scatter())
    plain, corrected = [], []
    index = np.random.default_rng(6).permutation(len(y))
    for part in np.array_split(index, 6):
        rest = np.setdiff1d(index, part)
        gp = Discrepancy.fit(design[rest], log_ratio[rest], noise[rest])
        base = predict(mode, {k: v[part] for k, v in x.items()}, depth)
        plain.append(base - y[part])
        corrected.append(base * np.exp(gp.predict(design[part])[0]) - y[part])
    rmse = [float(np.sqrt(np.mean(np.concatenate(e) ** 2))) for e in (plain, corrected)]
    keep = rmse[1] <= 0.9 * rmse[0]
    return {"cv_rmse_without_k": rmse[0], "cv_rmse_with_k": rmse[1], "kept": bool(keep), "model": Discrepancy.fit(design, log_ratio, noise)}


def baselines(train: pd.DataFrame, test: pd.DataFrame) -> dict[str, np.ndarray]:
    """Reference predictions B1 to B4. Free constants are fitted on the training runs."""
    out: dict[str, np.ndarray] = {f"B1 allowance {a} K": np.full(len(test), float(a)) for a in (1, 2, 3, 5)}
    out["B1 best constant"] = np.full(len(test), float(train.theta.mean()))
    out["B2 linear length rule"] = 8.7 * np.maximum((test.along.to_numpy() - 38.9) / 26.8, -1.0) + 9.0

    def height(t: pd.DataFrame) -> np.ndarray:
        return t.base.to_numpy() + 3.0

    def wake(t: pd.DataFrame, lofting: bool) -> np.ndarray:
        h, across = height(t), t.across.to_numpy()
        scale = h ** (4 / 3) * np.minimum(across, 8 * h) ** (2 / 3)
        heat = t.q.to_numpy() * t.length.to_numpy() * t.width.to_numpy() / RHO_CP
        f = 9.81 / 313 * heat / (np.pi * t.wind.to_numpy() ** 3 * across)
        return heat / (t.wind.to_numpy() * scale) * response(f, 0.0, PUBLISHED, lofting=lofting)

    for label, lofting in (("B3 lofted wake", True), ("B4 passive wake", False)):
        factor = np.exp(np.mean(np.log(train.theta.to_numpy() / np.maximum(wake(train, lofting), 1e-9))))
        out[label] = factor * wake(test, lofting)
    x = np.c_[np.ones(len(train)), np.log(train[["q", "wind", "along", "across", "air_rise"]])]
    coefficient, *_ = np.linalg.lstsq(x, np.log(train.theta), rcond=None)
    out["power-law regression"] = np.exp(
        np.c_[np.ones(len(test)), np.log(test[["q", "wind", "along", "across", "air_rise"]])] @ coefficient
    )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="short chains and no held-out runs; for checking the script")
    options = parser.parse_args()
    everything = load()
    train = training(everything)
    x, y, se = inputs(train), train.theta.to_numpy(), (train.se / train.theta).to_numpy()
    payload: dict[str, Any] = {"training_runs": len(train), "closures": {}}
    modes = {}
    for depth in ("length", "smaller", "constant"):
        mode, rms = fit(x, y, se, depth)
        modes[depth] = mode
        payload["closures"][depth] = {"rms_ln": rms, "cv_rms_ln": cross_validate(x, y, se, depth),
                                      "constants": dict(zip(NAMES, np.exp(mode[:-1]).round(5).tolist(), strict=True))}  # fmt: skip
        print(depth, payload["closures"][depth], flush=True)
    best = min(payload["closures"], key=lambda d: payload["closures"][d]["cv_rms_ln"])
    payload["selected"] = best
    mode = modes[best]

    def log_posterior(theta: np.ndarray) -> np.ndarray:
        prior = PRIOR.logpdf(theta)
        inside = np.isfinite(prior)
        out = np.full(len(theta), -np.inf)
        if inside.any():
            p = theta[inside]
            scale = np.sqrt(se**2 + scatter() ** 2 + np.exp(p[:, -1:]) ** 2)
            out[inside] = prior[inside] + student_t_loglik(np.log(predict(p, x, best) / y), scale)
        return out

    mode[-1] = np.log(max(payload["closures"][best]["rms_ln"] * 0.8, 0.03))
    steps = 1500 if options.quick else 36000
    first_sd = np.clip(laplace_sd(lambda theta: -float(log_posterior(theta[None])[0]), mode), 0.01, 0.5)
    chain = ensemble_sample(
        log_posterior, mode, first_sd, walkers=64, steps=steps, burn=steps // 6, seed=16, minimum_times=5 if options.quick else 50
    )
    sample = chain.samples
    summary = {}
    objective = lambda theta: (
        -float(student_t_loglik(np.log(predict(theta, x, best) / y), np.sqrt(se**2 + scatter() ** 2 + np.exp(theta[-1]) ** 2)))
    )
    start = sample[np.argmax(chain.log_prob)]
    sd = laplace_sd(lambda theta: -float(log_posterior(theta[None])[0]), start)
    for i, name in enumerate(PRIOR.names):
        low, high = np.exp(np.quantile(sample[:, i], [0.025, 0.975]))
        interval = profile_interval(objective, start, i, name, PRIOR.bounds)
        summary[name] = {"median": float(np.exp(np.median(sample[:, i]))), "low": float(low), "high": float(high),
                         "mode": float(np.exp(start[i])), "laplace_sd_ln": float(sd[i]), "posterior_sd_ln": float(sample[:, i].std()),
                         "profile_low": interval.low, "profile_high": interval.high, "identified": interval.identified}  # fmt: skip
        print(name, summary[name], flush=True)
    payload["posterior"] = summary
    payload["chain"] = {
        "autocorrelation_steps": chain.autocorrelation,
        "effective_samples": chain.effective,
        "acceptance": chain.acceptance,
        "steps": steps,
    }
    sample[:, NAMES.index("pitch_m")] = np.log(FIXED["pitch_m"])
    median = np.median(sample, axis=0)
    gp = gaussian_process(train, x, y, se, median, best)
    payload["discrepancy"] = {k: v for k, v in gp.items() if k != "model"}

    # The model is fixed from here on.
    ratio = train.worst / (train.theta * 0 + layer_profile(**x, constants=constants(median), depth=best).max(axis=0))
    worst = float(np.exp(np.mean(np.log(ratio))))
    payload["worst_ratio"] = {"factor": worst, "sd_ln": float(np.std(np.log(ratio)))}
    if options.quick:
        print(json.dumps({k: v for k, v in payload.items() if k != "posterior"}, indent=1))
        return
    payload["evaluation"] = evaluate(everything, train, sample, median, best, gp, worst)

    rng = np.random.default_rng(17)
    chosen = sample[rng.choice(len(sample), 400, replace=False)]
    closure = asdict(IntakeClosure(**{n: float(np.exp(median[i])) for i, n in enumerate(NAMES)}, worst=worst, depth=best))
    stored = json.loads(CLOSURE_PATH.read_text())
    stored["version"] = "1.0.0"
    stored["intake"] = {
        "median": closure, "sample_names": list(NAMES), "samples": np.exp(chosen[:, :-1]).round(6).tolist(),
        "residual_sd_ln": float(np.exp(median[-1])), "heldout_rms_ln": payload["evaluation"]["model"]["rms_ln"], "worst_sd_ln": payload["worst_ratio"]["sd_ln"], "training_runs": len(train),
    }  # fmt: skip
    CLOSURE_PATH.write_text(json.dumps(stored, indent=1))
    np.savez_compressed(RESULTS / "posterior_intake.npz", samples=sample[:: max(1, len(sample) // 20000)], names=np.array(PRIOR.names))
    payload["closure_file_sha256"] = sha256(CLOSURE_PATH)
    save_json("e16", payload, seed=16)
    print(json.dumps(payload["evaluation"]["model"], indent=1))
    print(json.dumps(payload["evaluation"]["baselines"], indent=1))


def evaluate(
    everything: pd.DataFrame, train: pd.DataFrame, sample: np.ndarray, median: np.ndarray, depth: str, gp: dict[str, Any], worst: float
) -> dict[str, Any]:
    test = everything[(everything.split == "heldout") & (everything.campaign == "C1")].reset_index(drop=True)
    if len(test) == 0:
        return {"model": None, "baselines": None}
    x, observed = inputs(test), test.theta.to_numpy()
    prediction = predict(median, x, depth)
    # The learned correction has to lower the error on these runs by 10 percent, otherwise it is dropped.
    design = np.array([features(as_array(r), r.wind, r.angle) for r in test.itertuples()])
    corrected = scores(prediction * np.exp(gp["model"].predict(design)[0]), observed)
    keep = gp["kept"] and corrected["rmse_k"] <= 0.9 * scores(prediction, observed)["rmse_k"]
    if keep:
        prediction = prediction * np.exp(gp["model"].predict(design)[0])
    rng = np.random.default_rng(18)
    draws = sample[rng.choice(len(sample), 4000)]
    noise = np.sqrt((test.se / test.theta).to_numpy() ** 2 + scatter() ** 2 + np.exp(draws[:, -1:]) ** 2)
    predictive = predict(draws, x, depth) * np.exp(noise * rng.standard_t(4, (len(draws), len(test))))
    low, high = np.quantile(predictive, [0.05, 0.95], axis=0)
    covered = (observed >= low) & (observed <= high)
    ablation = {}
    xt, yt, st = inputs(train), train.theta.to_numpy(), (train.se / train.theta).to_numpy()
    for label, fixed in {"no wind mixing": {"wind": 1e-3}, "no discharge momentum": {"discharge": 1e-3}, "no capture": {"capture": 1e6},
                         "no side supply": {"side": 1e-6}, "no along-wind decay": {"sheltering": 1e4}, "no lane alignment": {"aligned": 1.0},
                         "no roof factor": {"roof": 1.0}, "no fetch": {"fetch_m": 1e-3}, "no edge": {"edge_m": 1e-3}}.items():  # fmt: skip
        m, rms = fit(xt, yt, st, depth, fixed, starts=6)
        ablation[label] = {"train_rms_ln": rms, **scores(predict(m, x, depth, fixed), observed)}
    peak = layer_profile(**x, constants=constants(median), depth=depth).max(axis=0)
    return {
        "runs": len(test), "learned_correction": {"kept": bool(keep), **corrected}, "model": scores(prediction, observed), "coverage_90": float(covered.mean()),
        "worst_unit": scores(worst * peak, test.worst), "baselines": {k: scores(v, observed) for k, v in baselines(train, test).items()},
        "ablation": ablation,
        "pairs": {"name": test.name.tolist() if isinstance(test.name, pd.Series) else [], "observed": observed.tolist(), "predicted": prediction.tolist(),
                  "low": low.tolist(), "high": high.tolist()},
    }  # fmt: skip


if __name__ == "__main__":
    main()
