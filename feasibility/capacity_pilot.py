"""Pilot sensitivity of cooling power, capacity and usable IT power to intake temperature rise.

Air-cooled chiller curves: AirCooled_Chiller_2010_PathA_CAPFT and _EIRFT, OpenStudio Standards
(ASHRAE 90.1). Assumed: rated COP 3.0 at 6.7 C water and 35 C air, non-cooling overhead 8 percent of
IT power, half of it released indoors.
"""

import numpy as np

CAPFT = (1.043383, 0.040707, 0.000451, -0.004151, -8.9e-05, -0.000347)
EIRFT = (0.596191, -0.00995, 0.000789, 0.000451, 0.000487, -0.000762)
COP_RATED, OVERHEAD, INDOOR = 3.0, 0.08, 0.04


def biquadratic(c, x, y):
    return c[0] + c[1] * x + c[2] * x**2 + c[3] * y + c[4] * y**2 + c[5] * x * y


def usable_it(t_intake, t_water):
    omega = biquadratic(EIRFT, t_water, t_intake) / COP_RATED
    return 1.0 / (1.0 + OVERHEAD + (1.0 + INDOOR) * omega), omega


def wake_response(f, x_over_h):
    """Published fit, Hanna and Chang (1997) Eq. 11, without the ambient-diffusion term."""
    return np.exp(-6.0 * f**0.4) / (0.037 + 0.03 * x_over_h**2 + f**2 * x_over_h**4) ** (1 / 3)


def main():
    print("water  air   PUE_peak  loss at +1, +3, +5, +10 K [%]   capacity loss at +5 K [%]")
    for tw in (12, 18):
        for ta in (40, 43, 46):
            base, _ = usable_it(ta, tw)
            loss = [100 * (1 - usable_it(ta + d, tw)[0] / base) for d in (1, 3, 5, 10)]
            cap = 100 * (1 - biquadratic(CAPFT, tw, ta + 5) / biquadratic(CAPFT, tw, ta))
            print(f"{tw:5d} {ta:4d} {1 / base:9.3f}  " + "  ".join(f"{v:5.2f}" for v in loss) + f"   {cap:5.1f}")
    # Near-field wind-tunnel series, hand-read from Fig. 4.1 of the same report (x = 60 m).
    f = np.array([1e-4, 3.2e-4, 1e-3, 3.7e-3, 1e-2, 3.4e-2, 1e-1, 3.3e-1])
    c = np.array([1.06, 1.06, 1.00, 0.90, 0.44, 0.19, 0.048, 0.0185])
    lam = (np.pi * f) ** (1 / 3)
    print("\nLambda       ", lam.round(3))
    print("Lambda * C*  ", (lam * c).round(3), " peak at Lambda =", lam[np.argmax(lam * c)].round(3))
    print("F** * C*     ", (f * c).round(5))
    grid = np.logspace(-5, 1, 6000)
    lg = (np.pi * grid) ** (1 / 3)
    for x in (1.2, 12.0):
        i, j = np.argmax(lg * wake_response(grid, x)), np.argmax(grid * wake_response(grid, x))
        print(f"fit, x/H = {x:4.1f}: Lambda* = {lg[i]:.3f}, U*/u_B = {1 / lg[i]:.2f}, fixed-wind peak F** = {grid[j]:.3f}")
    # Order-of-magnitude comparison for a 36 MW IT site (47 MW total); 100 m by 12 m section assumed.
    heat, wind, width, height, dist, temp = 47e6, 1.5, 100.0, 12.0, 300.0, 298.0
    rho_cp = 1.18 * 1006
    flux = 9.81 * heat / (temp * rho_cp)
    fss = flux / np.pi / wind**3 / width
    scale = heat / rho_cp / (wind * height ** (4 / 3) * min(width, 8 * height) ** (2 / 3))
    print(
        f"\nfield-size case: F** = {fss:.2f}, lofted rise = {scale * wake_response(np.array(fss), dist / height):.4f} K,"
        f" passive rise = {scale * wake_response(np.array(0.0), dist / height):.1f} K"
    )


if __name__ == "__main__":
    main()
