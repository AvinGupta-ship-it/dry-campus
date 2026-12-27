"""Exploratory fit of the intake-layer closure, THEORY Eqs. (4) to (6b), to the pilot simulations.

Prints worst-wind estimates, the heat elasticity of downwind warming, a comparison of three
exchange-depth closures, and the exponents each closure implies (check TH-8). The fits are in-sample
and support no claim.
"""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

GBETA, RHO_CP, STRIP = 9.81 / 313.0, 1107.0, 4.0
NAMES = ("c1", "c2", "c3", "c4", "c5", "h_c", "l_s/h_c", "l_m")
LOW = np.log([1e-3, 0.05, 1e-2, 0.02, 1e-3, 1.0, 5.0, 5.0])
HIGH = np.log([1.0, 8.0, 3.0, 30.0, 3.0, 10.0, 200.0, 60.0])


def mean_rise(log_c, depth, q, wind, length, width, dt0, lane, n=60):
    c1, c2, c3, c4, c5, hc, shelter, lm = np.exp(log_c)
    phi = STRIP / (STRIP + lane)
    sigma = q * 1e3 / RHO_CP
    ws = sigma / dt0
    lm = {"L": length, "min(L, W)": min(length, width), "constant": lm}[depth]
    um = (GBETA * sigma * lm) ** (1 / 3)
    we = ((c1 * wind) ** 3 + (c2 * um) ** 3 * min(1.0, c4 * um / wind) + c3**3 * phi * (ws / phi) ** 3) ** (1 / 3)
    rd, wl = ws / (ws + we), 2 * c5 * um * hc / width
    dx, th, total = length / n, 0.0, 0.0
    for i in range(n):
        m = wind * hc * np.exp(-(i + 0.5) * dx / (shelter * hc))
        wd = max(0.0, ws - wl - m / (shelter * hc))
        th = (m * th / dx + wd * rd * dt0) / (m / dx + wd * (1.0 - rd) + wl)
        total += th
    return max(total / n, 1e-2)


def peak(speed, rise):
    order = np.argsort(speed)
    u, y = np.log(np.asarray(speed)[order]), np.log(np.asarray(rise)[order])
    i = int(np.clip(np.argmax(y), 1, len(y) - 2))
    poly = np.polyfit(u[i - 1 : i + 2], y[i - 1 : i + 2], 2)
    x = -poly[1] / (2 * poly[0])
    return float(np.exp(x)), float(np.exp(np.polyval(poly, x)))


def fit(depth, args, obs, starts=20):
    def residual(p):
        return [np.log(mean_rise(p, depth, *a) / o) for a, o in zip(args, obs, strict=True)]

    rng, best = np.random.default_rng(0), None
    for _ in range(starts):
        r = least_squares(residual, rng.uniform(LOW, HIGH), bounds=(LOW, HIGH), max_nfev=120)
        best = r if best is None or r.cost < best.cost else best
    return best


def main():
    d = pd.read_csv("les_pilot.csv")
    d = d[(d.height_m == 0) & (d.spacing_m == 2.0)]
    base = d[(d.length_m == 64) & (d.dt0_k == 12) & (d.lane_m == 4)]
    pk = np.array([(q, *peak(g.wind_m_s, g.theta_mean_k)) for q, g in base.groupby("q_kw_m2")])
    lq = np.log(pk[:, 0])
    print("q [kW/m2], U* [m/s], theta_max [K]")
    print(pk.round(2))
    print(f"n = {np.polyfit(lq, np.log(pk[:, 2]), 1)[0]:.2f}, p = {np.polyfit(lq, np.log(pk[:, 1]), 1)[0]:.2f}")
    for col in ("down20_k", "down60_k"):
        t = base.pivot(index="wind_m_s", columns="q_kw_m2", values=col)
        t["elasticity 5 to 20"] = np.log(t[20.0] / t[5.0]) / np.log(4)
        print(f"\ndownwind rise, {col}")
        print(t.round(2).to_string())

    args = d[["q_kw_m2", "wind_m_s", "length_m", "width_m", "dt0_k", "lane_m"]].to_numpy()
    obs = d.theta_mean_k.to_numpy()
    speeds = np.geomspace(0.8, 60, 300)
    for depth in ("L", "min(L, W)", "constant"):
        r = fit(depth, args, obs)
        print(
            f"\nexchange depth {depth}: rms log residual {np.sqrt(np.mean(r.fun**2)):.3f}, "
            f"largest {np.abs(r.fun).max():.2f}, runs {len(obs)}"
        )
        print("  " + ", ".join(f"{k} {v:.3g}" for k, v in zip(NAMES, np.exp(r.x), strict=True)))
        lengths = ", ".join(
            f"{x} m: {mean_rise(r.x, depth, 20.0, 8.0, x, 48.0, 12.0, 4.0):.1f} K" for x in (32, 64, 96, 200)
        )
        print("  20 kW/m2, 8 m/s, by length: " + lengths)
        last, line = None, []
        for q in (5.0, 10.0, 20.0, 40.0, 160.0):
            y = np.array([mean_rise(r.x, depth, q, u, 64.0, 48.0, 12.0, 4.0) for u in speeds])
            i = int(y.argmax())
            if last:
                step = np.log(q / last[0])
                line.append(
                    f"{last[0]:.0f}-{q:.0f}: n {np.log(y[i] / last[2]) / step:.2f} p {np.log(speeds[i] / last[1]) / step:.2f}"
                )
            last = (q, speeds[i], y[i])
        print("  exponents by q range, " + "; ".join(line))


if __name__ == "__main__":
    main()
