"""E18: usable IT power lost at a fixed site power limit because of self-heating."""

from __future__ import annotations

import json

import numpy as np
from drywake.capacity import Site, capacity_loss, usable_it_power
from drywake.climate import year_resamples
from drywake.errors import DomainError
from drywake.intake import worst_wind
from drywake.plant import AirCooledChiller
from scipy.optimize import brentq

from common import save_json
from consequences import BLOCK_WIDTH, CASES, climate, compound, draws, lookup, summaries

SEED = 18
DRAWS = 300


def loss_capped(site: Site, plant: AirCooledChiller, air_k: np.ndarray, rise: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Loss at the electrical limit, and a flag where intake air exceeds the range of the chiller curves."""
    top = plant.maximum_intake_k
    beyond = air_k + rise > top
    return np.asarray(capacity_loss(site, plant, air_k, np.minimum(rise, top - air_k))), beyond


def scenario(rng: np.random.Generator) -> dict[str, float]:
    """Uniform ranges of equipment and archetype inputs; they are bounds, not measured distributions."""
    return {
        "q": rng.uniform(15e3, 25e3), "length": rng.uniform(27, 126), "roof": rng.choice([0.0, 12.0]), "lane": rng.uniform(3.0, 6.0),
        "rise": rng.uniform(8.0, 12.5), "cop": rng.uniform(2.75, 4.4), "water": rng.uniform(12.0, 22.0), "slope": rng.uniform(0.9, 1.1),
        "wind_factor": rng.uniform(0.7, 1.2), "offset": rng.uniform(-1.0, 1.0),
    }  # fmt: skip


def density_at_envelope(margin_k: float, factor: float, bounds: tuple[float, float] = (3e3, 4e4)) -> float | None:
    """Heat density of a 63 m yard whose worst-wind mean rise, times ``factor``, uses up the margin to the chiller envelope."""
    rise = lambda q: factor * worst_wind(compound(q))[1]
    low, high = bounds
    if rise(high) <= margin_k:
        return None
    if rise(low) > margin_k:
        return low
    return float(brentq(lambda q: rise(q) - margin_k, low, high, xtol=1.0))


def main() -> None:
    rng = np.random.default_rng(SEED)
    payload: dict = {"cases": {}}
    design = summaries()
    for case in CASES:
        hours = climate(case.climate)
        t_c, years = hours.t_c.to_numpy(), np.asarray(hours.index.year)
        unique = np.unique(years)
        position = {y: np.flatnonzero(years == y) for y in unique}
        at_design, at_half, at_extreme, annual, rises, flags, half_flags = [], [], [], [], [], [], []
        for sample, (closure, error) in zip(year_resamples(unique, DRAWS, rng), draws(DRAWS, SEED), strict=True):
            s = scenario(rng)
            index = np.concatenate([position[y] for y in sample])
            hot = index[t_c[index] >= np.quantile(t_c[index], 0.996)]
            array = compound(s["q"], s["length"], BLOCK_WIDTH, s["roof"], s["lane"], s["rise"])
            site = Site(case.site_mw * 1e6)
            plant = AirCooledChiller(1e15, s["cop"], s["water"], s["slope"])
            local = hours.assign(wind_m_s=hours.wind_m_s * s["wind_factor"])
            rise = error * lookup(array, closure, local, case.bearing_deg)
            air = t_c + 273.15 + s["offset"]
            loss_hot, beyond = loss_capped(site, plant, air[hot], rise[hot])
            at_design.append(float(np.median(loss_hot)))
            loss_half, beyond_half = loss_capped(site, plant, air[hot], 0.5 * rise[hot])
            at_half.append(float(np.median(loss_half)))
            half_flags.append(float(beyond_half.mean()))
            rises.append(float(np.median(rise[hot])))
            flags.append(float(beyond.mean()))
            extreme = design[case.climate]["tx20_c"] + 273.15 + s["offset"]
            top, _ = loss_capped(site, plant, np.full(len(hot), extreme), rise[hot])
            at_extreme.append(float(np.median(top)))
            year = index[rng.integers(0, len(index), 4000)]
            yearly, _ = loss_capped(site, plant, air[year], rise[year])
            annual.append(float(yearly.mean()))
        quantiles = lambda v: dict(
            zip(("p5", "p25", "median", "p75", "p95"), np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95]).tolist(), strict=True)
        )
        reference = AirCooledChiller(1e15, 3.1, 17.0)
        base = usable_it_power(Site(case.site_mw * 1e6), reference, design[case.climate]["t996_c"] + 273.15)
        payload["cases"][case.key] = {
            "title": case.title, "climate": case.climate, "site_mw": case.site_mw, "loss_t996": quantiles(at_design), "loss_tx20": quantiles(at_extreme),
            "loss_t996_half_rise": quantiles(at_half),
            "loss_annual_mean": quantiles(annual), "rise_t996_k": quantiles(rises), "share_beyond_curves": quantiles(flags),
            "share_beyond_curves_half_rise": quantiles(half_flags),
            "mw_lost_t996": quantiles(np.array(at_design) * base.it_power_w / 1e6), "it_power_mw_without_rise": base.it_power_w / 1e6,
            "samples": {"loss_t996": np.round(at_design, 5).tolist(), "rise": np.round(rises, 3).tolist()},
        }  # fmt: skip
        print(case.key, {k: v for k, v in payload["cases"][case.key].items() if k != "samples"}, flush=True)
    payload["H5"] = {"cases_with_p5_of_loss_at_least_2_percent": int(sum(c["loss_t996"]["p5"] >= 0.02 for c in payload["cases"].values())),
                     "cases_with_p95_below_1_percent": int(sum(c["loss_t996"]["p95"] < 0.01 for c in payload["cases"].values()))}  # fmt: skip
    save_json("e18", payload, seed=SEED)
    # Fixed allowances give the loss that a design rule would assume.
    allowance = {}
    for case in CASES:
        air = design[case.climate]["t996_c"] + 273.15
        site, plant = Site(case.site_mw * 1e6), AirCooledChiller(1e15, 3.1, 17.0)
        allowance[case.key] = {
            str(a): float(capacity_loss(site, plant, air, float(a))) for a in (1, 2, 3, 5, 10) if air + a <= plant.maximum_intake_k
        }
    payload["loss_for_fixed_rise"] = allowance
    top = AirCooledChiller(1e15, 3.1, 17.0).maximum_intake_k - 273.15
    payload["envelope"] = {
        case.key: {"limit_c": top, "margin_k": top - design[case.climate]["t996_c"],
                   **{f"density_w_m2_factor_{f:g}": density_at_envelope(top - design[case.climate]["t996_c"], f) for f in (1.0, 0.5)}}
        for case in CASES
    }  # fmt: skip
    save_json("e18", payload, seed=SEED)
    print(json.dumps(payload["H5"]))


if __name__ == "__main__":
    try:
        main()
    except DomainError as error:
        raise SystemExit(str(error)) from error
