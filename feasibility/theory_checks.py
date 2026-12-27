"""Checks TH-1 to TH-8 of docs/specs/THEORY.md."""

import numpy as np
import sympy as sp


def intake_layer_mean(ws, m0, ls, we, dt0, length, n=40000):
    """Mean intake rise from the intake-layer model, Eqs. (4) to (6b), no side supply, implicit in x."""
    x = np.linspace(0.0, length, n)
    dx = x[1] - x[0]
    rd = ws / (ws + we)
    th, out = 0.0, []
    for xi in x:
        m = m0 * np.exp(-xi / ls)
        wd = max(0.0, ws - m / ls)
        th = (m * th / dx + wd * rd * dt0) / (m / dx + wd * (1.0 - rd))
        out.append(th)
    return float(np.mean(out))


def lofted_dilution(f, c, m, a0, a1, x_over_h):
    """Product of the lift-off and dilution factors of THEORY Eq. (9), without ambient diffusion."""
    return np.exp(-c * f**m) * (a0 + a1 * x_over_h**2 + f**2 * x_over_h**4) ** (-1 / 3)


def exponents(c3, q_pair, length=64.0, dt0=12.0, phi=0.5, hc=1.5):
    """Local exponents of worst-wind rise and worst wind speed between two heat densities, W/m2."""
    speeds = np.geomspace(0.5, 200.0, 400)
    pts = []
    for q in q_pair:
        s = q / 1107.0
        ws = s / dt0
        um = (9.81 / 313.0 * s * 20.0) ** (1 / 3)
        rise = []
        for u in speeds:
            we = ((0.05 * u) ** 3 + um**3 * min(1.0, 0.5 * um / u) + c3**3 * phi * (ws / phi) ** 3) ** (1 / 3)
            rise.append(intake_layer_mean(ws, u * hc, 40.0, we, dt0, length, n=60))
        i = int(np.argmax(rise))
        pts.append((q, speeds[i], rise[i], ws * length / (speeds[i] * hc)))
    span = np.log(pts[1][0] / pts[0][0])
    return np.log(pts[1][2] / pts[0][2]) / span, np.log(pts[1][1] / pts[0][1]) / span, pts[0][3]


def main():
    s, L, h, gb, w0, phi, dT = sp.symbols("s L h g w p d", positive=True)
    third = sp.Rational(1, 3)
    B = gb * s * L
    assert sp.simplify(s * L / (h * B**third) - B ** (2 * third) / (gb * h)) == 0
    ub = (gb * phi * w0 * dT * L) ** third
    fr = w0 / sp.sqrt(gb * dT * phi * L)
    assert sp.simplify(ub / w0 - fr ** (-2 * third)) == 0
    M, th, wd, wl, ws, thd = sp.symbols("M th wd wl ws thd")
    dM, dth = wd + wl - ws, sp.Symbol("dth")
    heat = sp.expand(dM * th + M * dth - (wd * thd - ws * th))
    assert sp.simplify(heat - (M * dth - wd * (thd - th) + wl * th)) == 0
    a, we, dt0 = 1.5, 2.0, 12.0
    rd = a / (a + we)
    assert abs(intake_layer_mean(a, a * 60 / 0.01, 1e7, we, dt0, 60) / (rd * dt0 * 0.005) - 1) < 0.02
    assert abs(intake_layer_mean(a, a * 60 / 100, 20.0, we, dt0, 60) / (a * dt0 / we) - 1) < 0.02
    lam = np.linspace(1e-3, 2, 2_000_001)
    lam_num = lam[np.argmax(lam * np.exp(-6 * (lam**3 / np.pi) ** 0.4))]
    lam_eq10 = (np.pi**0.4 / (3 * 0.4 * 6)) ** (1 / 1.2)
    assert abs(lam_num - lam_eq10) < 1e-4
    w, se, aa, ain = 0.35, 0.029, 0.08, 0.04
    pit = lambda t: 1 / (1 + aa + (1 + ain) * w * np.exp(se * t))
    pue = 1 / pit(0)
    err = [abs((1 - pit(t) / pit(0)) - (1 + ain) * w * se * t / pue) for t in (0.5, 1.0)]
    assert 3.0 < err[1] / err[0] < 5.0
    F = np.logspace(-6, 2, 400)
    rng = np.random.default_rng(1)
    for _ in range(200):
        c, m, a0, a1, xh = rng.uniform(2, 10), rng.uniform(0.2, 0.8), 0.037, rng.uniform(0.005, 0.1), rng.uniform(0.5, 40)
        base = lofted_dilution(F, c, m, a0, a1, xh)
        for mult in (1.5, 2, 4, 8):
            assert np.all(lofted_dilution(mult * F, c, m, a0, a1, xh) <= base)
    n, p, nv = exponents(0.0, (3e5, 3e6))
    assert nv > 30 and abs(n - 2 / 3) < 0.05 and abs(p - 1 / 3) < 0.05, (n, p, nv)
    assert exponents(0.3, (3e5, 3e6))[0] < 0.6
    print(f"TH-1 to TH-8 pass; asymptotic n = {n:.3f}, p = {p:.3f}; Lambda* = {lam_eq10:.4f}, U*/u_B = {1 / lam_eq10:.2f}")


if __name__ == "__main__":
    main()
