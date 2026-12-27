"""Canonical flows with known similarity laws."""

from __future__ import annotations

from typing import Any

import numpy as np

from .case import GRAVITY, KAPPA
from .grid import Grid
from .run import CLOSURES, _call, precursor

GBETA = GRAVITY / 313.0


def log_law(
    grid: Grid,
    roughness_m: float = 0.1,
    closure: str = "amd",
    friction_velocity: float = 0.4,
    turnovers: tuple[float, float] = (8.0, 8.0),
) -> dict[str, Any]:
    """Half-channel driven by a uniform pressure gradient: mean profile, shear and variances.

    The stress falls linearly from u*^2 at the ground to zero at the lid, so the logarithmic law is expected in the
    lowest fifth of the domain. ``turnovers`` gives spin-up and averaging times in units of height over u*.
    """
    height, us = grid.height_m, friction_velocity
    profile = us / KAPPA * np.log(np.maximum(grid.z, 1.01 * roughness_m) / roughness_m)
    start = us * precursor(grid, roughness_m, closure)
    fields = {
        "u": (start[0] + profile[:, None, None]).astype(np.float32),
        "v": start[1].copy(),
        "w": start[2].copy(),
        "s0": np.zeros(grid.shape, np.float32),
    }
    code, coefficient = CLOSURES[closure]
    depth = grid.z_face[-1]
    out = _call(
        grid,
        fields,
        ("profile",),
        0,
        z0=roughness_m,
        gbeta=0.0,
        u_target=None,
        force_x=us**2 / depth,
        fringe_start=grid.nx,
        fringe_rate=0.0,
        nudge_rate=0.0,
        smagorinsky=coefficient,
        closure=code,
        prandtl_t=0.5,
        courant=1.3,
        dt_max=5.0,
        n_scalars=1,
        surface_flux=0.0,
        sponge_base=1e9,
        sponge_rate=0.0,
        t_spin=turnovers[0] * height / us,
        t_average=turnovers[1] * height / us,
        t_series=1e9,
        budget_column=grid.nx // 2,
        wall_limit=0.0,
    )
    p = out["profile"]
    u = p[:, 0]
    face = grid.z_face[1:-1]
    shear = KAPPA * face / us * np.diff(u) / np.diff(grid.z)
    stress = -(p[1:, 4] + p[1:, 5])
    local = np.sqrt(np.maximum(1 - face / depth, 1e-9))
    return {
        "z": grid.z,
        "u": u,
        "face": face,
        "shear": shear / local,
        "stress": stress / us**2,
        "variance_u": (p[:, 1] - u**2) / us**2,
        "variance_w": p[:, 3] / us**2,
        "u_log": profile,
    }


def _quiet(grid: Grid, seed: int = 0, amplitude: float = 0.02) -> dict[str, np.ndarray]:
    rng = np.random.default_rng(seed)
    noise = {k: (amplitude * rng.uniform(-1, 1, grid.shape)).astype(np.float32) for k in ("u", "v", "w")}
    return noise | {"s0": np.zeros(grid.shape, np.float32)}


def _disc(grid: Grid, x0: float, y0: float, z0: float, radius: float, depth: float) -> tuple[np.ndarray, float]:
    """Flat indices of a cylindrical source and its volume."""
    x, y = np.meshgrid(grid.x - x0, grid.y - y0)
    layers = np.flatnonzero(np.abs(grid.z - z0) < depth / 2)
    mask = np.zeros(grid.shape, dtype=bool)
    mask[layers] = np.hypot(x, y) < radius
    index = np.flatnonzero(mask)
    return index, float((np.broadcast_to(grid.dz[:, None, None], grid.shape)[mask]).sum() * grid.dx_m**2)


def round_plume(spacing_m: float = 1.0, heat_k_m3_s: float = 900.0, closure: str = "amd") -> dict[str, Any]:
    """Plume above a round source in still air: centreline velocity and temperature against height."""
    grid = Grid(
        108.0 * spacing_m,
        108.0 * spacing_m,
        130.0 * spacing_m,
        spacing_m,
        spacing_m,
        z_uniform_m=1e9,
    )
    radius = 3.5 * spacing_m
    centre = grid.nx * spacing_m / 2
    index, volume = _disc(grid, centre, centre, 1.5 * spacing_m, radius, 3 * spacing_m)
    code, coefficient = CLOSURES[closure]
    fields = _quiet(grid)
    flux = GBETA * heat_k_m3_s
    transit = (grid.height_m ** (4 / 3)) / flux ** (1 / 3)
    out = _call(
        grid,
        fields,
        ("mean_s0", "mean_u", "mean_w"),
        0,
        z0=0.0,
        gbeta=GBETA,
        u_target=np.zeros(grid.nz),
        force_x=0.0,
        fringe_start=grid.nx,
        fringe_rate=0.0,
        nudge_rate=0.0,
        smagorinsky=coefficient,
        closure=code,
        prandtl_t=0.5,
        courant=1.3,
        dt_max=1.0,
        n_scalars=1,
        surface_flux=0.0,
        sponge_base=0.78 * grid.height_m,
        sponge_rate=0.4,
        source_index=index,
        source_rate=np.full(len(index), heat_k_m3_s / volume, np.float32),
        t_spin=1.2 * transit,
        t_average=5 * transit,
        t_series=1e9,
        budget_column=grid.nx // 2,
        wall_limit=0.0,
    )
    x, y = np.meshgrid(grid.x - centre, grid.y - centre)
    core = np.hypot(x, y) < 1.5 * spacing_m
    wc = 0.5 * (out["mean_w"][:-1, core].mean(axis=1) + out["mean_w"][1:, core].mean(axis=1))
    sc = out["mean_s0"][:-1, core].mean(axis=1)
    z = grid.z[:-1]
    fit = (z > 6 * radius) & (z < 0.7 * grid.height_m)
    virtual = np.linspace(-4 * radius, 5 * radius, 91)

    def slopes(origin: float) -> tuple[float, float, float]:
        lz = np.log(z[fit] + origin)
        a, b = np.polyfit(lz, np.log(wc[fit]), 1), np.polyfit(lz, np.log(sc[fit]), 1)
        return a[0], b[0], float(np.std(np.log(sc[fit]) - np.polyval(b, lz)))

    usable = [o for o in virtual if (z[fit] + o).min() > radius]
    table = np.array([slopes(o) for o in usable])
    pick = int(np.argmin(np.abs(table[:, 1] + 5 / 3)))
    return {
        "z": z,
        "w_centre": wc,
        "theta_centre": sc,
        "buoyancy_flux": flux,
        "origin": float(usable[pick]),
        "fit": fit,
        "velocity_exponent": float(table[pick, 0]),
        "temperature_exponent_no_offset": float(slopes(0.0)[1]),
        "velocity_exponent_no_offset": float(slopes(0.0)[0]),
        "temperature_exponent": float(table[pick, 1]),
        "velocity_coefficient": float(np.mean(wc[fit] * ((z[fit] + usable[pick]) / flux) ** (1 / 3))),
        "temperature_coefficient": float(np.mean(GBETA * sc[fit] * (z[fit] + usable[pick]) ** (5 / 3) / flux ** (2 / 3))),
    }


def bent_plume(
    spacing_m: float = 2.0,
    heat_k_m3_s: float = 6000.0,
    wind_m_s: float = 5.0,
    closure: str = "amd",
    noise: float = 0.05,
) -> dict[str, Any]:
    """Compact buoyant source in a uniform smooth crossflow: height of the heat-weighted centreline against distance.

    The two-thirds law describes a plume that has risen well above the size of its source, so the fit starts where the
    rise exceeds three source radii. ``noise`` is the amplitude of random fluctuations in the approach flow over its speed.
    """
    s = spacing_m
    grid = Grid(250 * s, 72 * s, 96 * s, s, s, z_uniform_m=1e9)
    x0, z0 = 20 * s, 20 * s
    radius = 2.5 * s
    index, volume = _disc(grid, x0, grid.ny * s / 2, z0, radius, 4 * s)
    code, coefficient = CLOSURES[closure]
    fields = _quiet(grid, amplitude=noise * wind_m_s)
    fields["u"] += np.float32(wind_m_s)
    inflow = tuple(fields[k].copy() for k in ("u", "v", "w"))
    fringe = int(0.88 * grid.nx)
    length = grid.nx * s
    out = _call(
        grid,
        fields,
        ("mean_s0", "mean_u", "mean_w"),
        0,
        inflow,
        z0=0.0,
        gbeta=GBETA,
        u_target=np.full(grid.nz, wind_m_s),
        force_x=0.0,
        fringe_start=fringe,
        fringe_rate=10 * wind_m_s / (length - fringe * s),
        nudge_rate=0.0,
        inflow_speed=wind_m_s,
        inflow_drift=0.1,
        smagorinsky=coefficient,
        closure=code,
        prandtl_t=0.5,
        courant=1.3,
        dt_max=1.0,
        n_scalars=1,
        surface_flux=0.0,
        sponge_base=0.9 * grid.height_m,
        sponge_rate=0.05,
        source_index=index,
        source_rate=np.full(len(index), heat_k_m3_s / volume, np.float32),
        t_spin=1.4 * length / wind_m_s,
        t_average=3 * length / wind_m_s,
        t_series=1e9,
        budget_column=fringe - 2,
        wall_limit=0.0,
    )
    weight = out["mean_s0"] * grid.dz[:, None, None]
    height = (weight * grid.z[:, None, None]).sum(axis=(0, 1)) / weight.sum(axis=(0, 1)) - z0
    x = grid.x - x0
    flux = GBETA * heat_k_m3_s / np.pi
    scale = flux / wind_m_s**3
    fit = (height > 3 * radius) & (x > 0) & (x < 0.8 * length - x0)
    exponent, _ = np.polyfit(np.log(x[fit]), np.log(height[fit]), 1)
    coefficient_13 = float(np.mean(height[fit] / (scale ** (1 / 3) * x[fit] ** (2 / 3))))
    return {
        "x": x,
        "rise": height,
        "fit": fit,
        "buoyancy_length": scale,
        "exponent": float(exponent),
        "coefficient": coefficient_13,
    }


__all__ = ["bent_plume", "log_law", "round_plume"]
