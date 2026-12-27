"""Execution of cases."""

from __future__ import annotations

import ctypes as ct
import fcntl
import hashlib
import os
import platform
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from . import _library
from .case import GRAVITY, KAPPA, Case
from .errors import ConvergenceError
from .geometry import Raster, rasterize
from .grid import Grid
from .stats import mean_error

CLOSURES = {"smagorinsky": (0, 0.13), "amd": (1, 0.3), "constant": (2, 0.0), "smagorinsky-plain": (3, 0.13)}
SERIES_STEP_S = 1.0


def _call(
    grid: Grid,
    fields: dict[str, np.ndarray],
    want: tuple[str, ...],
    n_group: int,
    inflow: tuple[np.ndarray, ...] | None = None,
    **options: Any,
) -> dict[str, Any]:
    """Fill the kernel structures, run, and return outputs as arrays. Fields are updated in place."""
    c = _library.Config()
    keep = []

    def put(name: str, array: np.ndarray | None, ctype: Any) -> None:
        keep.append(array)
        setattr(c, name, _library.pointer(array, ctype))

    c.nx, c.ny, c.nz, c.dx, c.dy = grid.nx, grid.ny, grid.nz, grid.dx_m, grid.dx_m
    put("z_face", np.ascontiguousarray(grid.z_face, dtype=np.float64), ct.c_double)
    arrays = {
        "u_target": (np.float64, ct.c_double),
        "strat": (np.float64, ct.c_double),
        "cell_type": (np.uint8, ct.c_uint8),
        "w_unit": (np.float32, ct.c_float),
        "source_index": (np.int64, ct.c_int64),
        "source_rate": (np.float32, ct.c_float),
        "probe_index": (np.int64, ct.c_int64),
        "probe_group": (np.int32, ct.c_int32),
    }
    for name, (dtype, ctype) in arrays.items():
        value = options.pop(name, None)
        put(
            name,
            None if value is None else np.ascontiguousarray(value, dtype=dtype),
            ctype,
        )
    c.n_source = 0 if keep[5] is None else len(keep[5])
    c.n_probe = 0 if keep[7] is None else len(keep[7])
    c.n_group = n_group
    if inflow is not None:
        for axis, component in enumerate(inflow):
            c.inflow[axis] = _library.pointer(component, ct.c_float)
    for name, value in options.items():
        setattr(c, name, value)

    r = _library.Result()
    out: dict[str, Any] = {}
    for name in ("u", "v", "w", "s0", "s1"):
        if name in fields:
            setattr(r, name, _library.pointer(fields[name], ct.c_float))
    capacity = int((c.t_spin + c.t_average) / c.t_series) + 8
    out["probe_mean"] = np.zeros(max(1, c.n_probe))
    out["series"] = np.zeros((capacity, max(1, n_group)))
    r.probe_mean = _library.pointer(out["probe_mean"], ct.c_double)
    r.series = _library.pointer(out["series"], ct.c_double)
    r.series_capacity = capacity
    for name in want:
        out[name] = np.zeros(grid.nz * 6 if name == "profile" else grid.shape)
        setattr(r, name, _library.pointer(out[name], ct.c_double))
    _library.load()(ct.byref(c), ct.byref(r))
    if r.status == 1:
        raise ConvergenceError(f"integration diverged after {r.steps} steps")
    if r.status == 2:
        raise ConvergenceError("wall-clock limit reached before the averaging window was complete")
    if r.status == 3:
        raise MemoryError("kernel allocation failed")
    out["series"] = out["series"][: r.series_count]
    if "profile" in out:
        out["profile"] = out["profile"].reshape(grid.nz, 6)
    for name in (
        "heat_flux",
        "storage_rate",
        "sponge_heat",
        "averaged_time",
        "dt_mean",
        "max_divergence",
        "solid_leak",
        "wall_seconds",
        "limited_fraction",
        "steps",
    ):
        out[name] = getattr(r, name)
    return out


def _cache_directory() -> Path:
    root = os.environ.get("VENTLES_CACHE")
    path = Path(root) if root else Path.home() / ".cache" / "ventles"
    path.mkdir(parents=True, exist_ok=True)
    return path


def _refine(coarse: np.ndarray, source: Grid, target: Grid) -> np.ndarray:
    """Trilinear interpolation of a horizontally periodic field between grids of the same plan size."""
    out = coarse
    for axis, (a, b, period) in enumerate(
        (
            (source.z, target.z, None),
            (source.y, target.y, source.ny * source.dx_m),
            (source.x, target.x, source.nx * source.dx_m),
        ),
        start=1,
    ):
        if period is None:
            position = np.interp(b, a, np.arange(len(a)))
        else:
            position = np.mod(np.mod(b, period) / source.dx_m - 0.5, len(a))
        low = np.floor(position).astype(int)
        weight = (position - low).astype(np.float32)
        high = np.minimum(low + 1, len(a) - 1) if period is None else (low + 1) % len(a)
        shape = [1, 1, 1, 1]
        shape[axis] = len(b)
        w = weight.reshape(shape)
        out = np.take(out, low, axis=axis) * (1 - w) + np.take(out, high, axis=axis) * w
    return out.astype(np.float32)


def precursor(grid: Grid, roughness_m: float, closure: str = "amd", *, cache: bool = True) -> np.ndarray:
    """Developed neutral surface-layer turbulence as fluctuations over the friction velocity, shape (3, nz, ny, nx).

    The flow is Reynolds-number independent, so one field serves every wind speed on the same grid and roughness.
    The plane-mean wind is relaxed to the logarithmic profile while turbulence develops freely. Fine or
    large grids start from the solution on a grid of twice the spacing.
    """
    if not cache:
        return _develop(grid, roughness_m, closure)
    key = repr(
        (
            grid.nx,
            grid.ny,
            grid.dx_m,
            grid.z_face.round(6).tolist(),
            roughness_m,
            closure,
            3,
        )
    )
    path = _cache_directory() / f"precursor-{hashlib.sha256(key.encode()).hexdigest()[:20]}.npy"
    with open(path.with_suffix(".lock"), "w") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        if not path.exists():
            temporary = path.with_suffix(".tmp.npy")
            np.save(temporary, _develop(grid, roughness_m, closure))
            temporary.replace(path)
    return np.load(path)


def _develop(grid: Grid, roughness_m: float, closure: str) -> np.ndarray:
    """Integrate the empty domain until the turbulence is developed."""
    ustar = 0.5
    target = ustar / KAPPA * np.log(np.maximum(grid.z, 1.01 * roughness_m) / roughness_m)
    depth = min(grid.height_m, 100.0)
    if grid.dx_m < 1.2 or grid.cells > 1_200_000:
        base = float(max(grid.z[0] * 2, 1.0))
        coarse = Grid(
            grid.nx * grid.dx_m,
            grid.ny * grid.dx_m,
            grid.height_m,
            2 * grid.dx_m,
            base,
            z_uniform_m=grid.z_uniform_m,
        )
        start = ustar * _refine(precursor(coarse, roughness_m, closure), coarse, grid)
        turnovers = 0.6
    else:
        rng = np.random.default_rng(1)
        shape = 2.5 * ustar * np.exp(-grid.z / 60.0)[:, None, None]
        start = np.stack([a * shape * rng.uniform(-1, 1, grid.shape) for a in (1.0, 1.0, 0.5)]).astype(np.float32)
        turnovers = 4.0
    fields = {
        "u": np.ascontiguousarray(start[0] + target[:, None, None], dtype=np.float32),
        "v": start[1].copy(),
        "w": start[2].copy(),
        "s0": np.zeros(grid.shape, np.float32),
    }
    code, coefficient = CLOSURES[closure]
    _call(
        grid,
        fields,
        (),
        0,
        z0=roughness_m,
        gbeta=0.0,
        u_target=target,
        force_x=0.0,
        fringe_start=grid.nx,
        fringe_rate=0.0,
        nudge_rate=2 * ustar / depth,
        smagorinsky=coefficient,
        closure=code,
        prandtl_t=0.5,
        courant=1.3,
        dt_max=5.0,
        n_scalars=1,
        surface_flux=0.0,
        sponge_base=1e9,
        sponge_rate=0.0,
        t_spin=turnovers * depth / ustar,
        t_average=0.0,
        t_series=1e9,
        budget_column=grid.nx // 2,
        wall_limit=0.0,
    )
    mean = [f.mean(axis=(1, 2), keepdims=True) for f in (fields["u"], fields["v"], fields["w"])]
    return np.stack([(fields[n] - m) / ustar for n, m in zip(("u", "v", "w"), mean, strict=True)]).astype(np.float32)


INVERSION_K_M = 0.01


def convective_precursor(case: Case, duration_s: float = 4000.0) -> dict[str, np.ndarray]:
    """Convective boundary layer without arrays: velocity and background temperature after ``duration_s``.

    The mixed layer is capped by a stable gradient. The plane-mean wind is relaxed to the wind profile of the case,
    which is held constant above 100 m.
    """
    g = case.grid
    key = repr(
        (
            g.nx,
            g.ny,
            g.dx_m,
            g.z_face.round(6).tolist(),
            case.roughness_m,
            case.closure,
            case.wind_m_s,
            case.surface_heat_flux_w_m2,
            case.mixed_layer_m,
            case.temperature_k,
            duration_s,
            1,
        )
    )
    path = _cache_directory() / f"convective-{hashlib.sha256(key.encode()).hexdigest()[:20]}.npz"
    with open(path.with_suffix(".lock"), "w") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        if not path.exists():
            rng = np.random.default_rng(1)
            target = case.wind_profile(np.minimum(g.z, 100.0))
            decay = np.exp(-g.z / 300.0)[:, None, None]
            noise = [(0.5 * decay * rng.uniform(-1, 1, g.shape)).astype(np.float32) for _ in range(4)]
            background = INVERSION_K_M * np.maximum(g.z - case.mixed_layer_m, 0.0)
            fields = {
                "u": (target[:, None, None] + noise[0]).astype(np.float32),
                "v": noise[1],
                "w": noise[2],
                "s0": np.zeros(g.shape, np.float32),
                "s1": (background[:, None, None] + 0.2 * noise[3]).astype(np.float32),
            }
            code, coefficient = CLOSURES[case.closure]
            _call(
                g,
                fields,
                (),
                0,
                z0=case.roughness_m,
                gbeta=GRAVITY / case.temperature_k,
                u_target=target,
                force_x=0.0,
                fringe_start=g.nx,
                fringe_rate=0.0,
                nudge_rate=1 / 600.0,
                smagorinsky=coefficient,
                closure=code,
                prandtl_t=case.prandtl_t,
                courant=case.courant,
                dt_max=10.0,
                n_scalars=2,
                surface_flux=case.surface_kinematic_flux,
                sponge_base=1.2 * case.mixed_layer_m,
                sponge_rate=0.01,
                t_spin=duration_s,
                t_average=0.0,
                t_series=1e9,
                budget_column=g.nx // 2,
                wall_limit=0.0,
            )
            temporary = path.with_suffix(".tmp.npz")
            contents: dict[str, Any] = {k: fields[k] for k in ("u", "v", "w", "s1")}
            np.savez(temporary, **contents)
            temporary.replace(path)
    with np.load(path) as data:
        return {k: data[k] for k in data.files}


@dataclass
class Result:
    """Outcome of one case. Temperature rises are in kelvin above the undisturbed approach flow."""

    case: Case
    intake_mean_k: np.ndarray
    intake_worst_k: np.ndarray
    intake_error_k: np.ndarray
    unit_rise_k: list[np.ndarray]
    receptor_k: dict[str, float]
    receptor_error_k: dict[str, float]
    heat_closure: float
    inflow_rise_k: float
    wind_10m_m_s: float
    diagnostics: dict[str, float]
    series: np.ndarray
    maps: dict[str, np.ndarray] = field(repr=False, default_factory=dict)

    def summary(self) -> dict[str, Any]:
        """Scalar results with the case definition, ready for JSON."""
        return {
            "case_id": self.case.name,
            "campaign": self.case.campaign,
            "split": self.case.split,
            "case": self.case.to_dict(),
            "case_sha256": self.case.digest(),
            "theta_mean_k": self.intake_mean_k.tolist(),
            "theta_worst_k": self.intake_worst_k.tolist(),
            "theta_mean_se_k": self.intake_error_k.tolist(),
            "receptor_k": self.receptor_k,
            "receptor_se_k": self.receptor_error_k,
            "heat_closure": self.heat_closure,
            "inflow_theta_k": self.inflow_rise_k,
            "wind_10m_m_s": self.wind_10m_m_s,
            "diagnostics": self.diagnostics,
            "platform": platform.platform(),
        }


def _receptor_cells(case: Case) -> list[np.ndarray]:
    g, out = case.grid, []
    for r in case.receptors:
        k = int(np.argmin(np.abs(g.z - r.z_m)))
        i = int(np.argmin(np.abs(g.x - r.x_m)))
        j = np.flatnonzero(np.abs(g.y - r.y_m) <= r.width_m / 2)
        j = j if len(j) else np.array([int(np.argmin(np.abs(g.y - r.y_m)))])
        out.append(np.ravel_multi_index((np.full(len(j), k), j, np.full(len(j), i)), g.shape))
    return out


def run(case: Case, *, wall_limit_s: float = 0.0, keep_maps: bool = True) -> Result:
    """Integrate a case and return time-averaged results."""
    g = case.grid
    raster: Raster = rasterize(g, case.buildings, case.arrays, case.releases)
    target = case.wind_profile(g.z)
    convective = case.surface_heat_flux_w_m2 > 0
    series_step = 10.0 if convective else SERIES_STEP_S
    inflow: tuple[np.ndarray, ...] | None = None
    if convective:
        target = case.wind_profile(np.minimum(g.z, 100.0))
        fields = convective_precursor(case) | {"s0": np.zeros(g.shape, np.float32)}
    else:
        if case.inflow == "turbulent":
            turbulence = precursor(g, case.roughness_m, case.closure) * np.float32(case.friction_velocity)
            offset = np.random.default_rng(case.seed).integers(0, (g.ny, g.nx))
            turbulence = np.ascontiguousarray(np.roll(turbulence, tuple(offset), axis=(2, 3)))
        else:
            turbulence = np.zeros((3, *g.shape), np.float32)
        inflow = (turbulence[0] + target[:, None, None].astype(np.float32), turbulence[1], turbulence[2])
        fields = {"u": inflow[0].copy(), "v": inflow[1].copy(), "w": inflow[2].copy(), "s0": np.zeros(g.shape, np.float32)}
    receptors = _receptor_cells(case)
    n_arrays = len(case.arrays)
    index = np.concatenate([raster.probe_index, *receptors]) if receptors else raster.probe_index
    group = np.concatenate(
        [
            raster.probe_array,
            *(np.full(len(c), n_arrays + n, np.int32) for n, c in enumerate(receptors)),
        ]
    )
    n_group = n_arrays + len(receptors)
    code, coefficient = CLOSURES[case.closure]
    length = g.nx * g.dx_m
    fringe = round(g.nx * (1 - case.fringe_fraction))
    speed = max(case.wind_m_s, 1.0)
    out = _call(
        g,
        fields,
        ("mean_s0", "mean_u", "mean_w"),
        n_group,
        inflow,
        z0=case.roughness_m,
        gbeta=case.gbeta,
        u_target=target,
        force_x=0.0,
        fringe_start=fringe,
        fringe_rate=10.0 * speed / (length * case.fringe_fraction),
        nudge_rate=0.0,
        inflow_speed=float(np.interp(20.0, g.z, target)),
        inflow_drift=0.1,
        smagorinsky=coefficient,
        closure=code,
        limiter=int(case.scalar_scheme == "limited-central"),
        prandtl_t=case.prandtl_t,
        courant=case.courant,
        dt_max=10.0 if convective else 2.0,
        n_scalars=2 if convective else 1,
        surface_flux=case.surface_kinematic_flux,
        sponge_base=1.2 * case.mixed_layer_m if convective else 0.75 * g.z_face[-1],
        sponge_rate=0.01 if convective else 0.05,
        cell_type=raster.cell_type,
        w_unit=raster.w_unit,
        source_index=raster.source_index,
        source_rate=raster.source_rate,
        probe_index=index,
        probe_group=group,
        t_spin=case.spin_time,
        t_average=case.average_s,
        t_series=series_step,
        budget_column=fringe - 2,
        wall_limit=wall_limit_s,
    )
    start = int(np.ceil(case.spin_time / series_step))
    window = out["series"][start:]
    means, worst, errors, units = [], [], [], []
    n_probe = len(raster.probe_index)
    for a in range(n_arrays):
        mine = raster.probe_array == a
        values = out["probe_mean"][:n_probe][mine]
        labels = raster.probe_unit[mine]
        per_unit = np.array([values[labels == u].mean() for u in np.unique(labels)])
        means.append(values.mean())
        worst.append(per_unit.max())
        errors.append(mean_error(window[:, a], series_step))
        units.append(per_unit)
    offset, rec, rec_error = n_probe, {}, {}
    for n, (r, cells) in enumerate(zip(case.receptors, receptors, strict=True)):
        rec[r.name] = float(out["probe_mean"][offset : offset + len(cells)].mean())
        rec_error[r.name] = mean_error(window[:, n_arrays + n], series_step)
        offset += len(cells)
    mean_s, mean_u, mean_w = out["mean_s0"], out["mean_u"], out["mean_w"]
    inlet = mean_s[: max(1, int(np.searchsorted(g.z, 20.0))), :, : max(2, g.nx // 40)]
    k10 = int(np.clip(np.searchsorted(g.z, 10.0), 1, g.nz - 1))
    upwind = mean_u[:, :, : max(2, g.nx // 20)].mean(axis=(1, 2))
    wind10 = float(np.interp(10.0, g.z[k10 - 1 : k10 + 1], upwind[k10 - 1 : k10 + 1]))
    closure = (
        (out["heat_flux"] + out["storage_rate"] + out["sponge_heat"]) / raster.heat_k_m3_s if raster.heat_k_m3_s else 1.0
    )
    maps: dict[str, np.ndarray] = {}
    if keep_maps:
        span = np.zeros(g.ny, dtype=bool)
        for mask in raster.array_masks:
            span |= mask.any(axis=1)
        for b in case.buildings:
            span |= np.abs(g.y - b.y_m) < b.width_m / 2
        span = span if span.any() else np.ones(g.ny, dtype=bool)
        k2 = int(np.argmin(np.abs(g.z - 2.0)))
        maps = {
            "x": g.x,
            "y": g.y,
            "z": g.z,
            "theta_xz": mean_s[:, span].mean(axis=1),
            "u_xz": mean_u[:, span].mean(axis=1),
            "w_xz": mean_w[:, span].mean(axis=1),
            "theta_xy_2m": mean_s[k2],
            "cell_xz": raster.cell_type.max(axis=1),
        }
        if n_probe:
            k_in = int(np.unravel_index(raster.probe_index[0], g.shape)[0])
            k_out = int(np.flatnonzero(raster.cell_type[:, raster.array_masks[0]].max(axis=1) == 2)[-1]) + 1
            low = int(np.searchsorted(g.z_face, g.z_face[k_in + 1] - case.arrays[0].intake_m + 1e-6))
            maps["theta_xy_intake"] = mean_s[k_in]
            maps["theta_xy_above"], maps["w_xy_above"] = mean_s[k_out], mean_w[k_out]
            maps["flux_xy_intake"] = (mean_u[low : k_in + 1] * g.dz[low : k_in + 1, None, None]).sum(axis=0)
            maps["intake_mask"] = np.isin(np.arange(g.nx * g.ny) + k_in * g.nx * g.ny, raster.probe_index).reshape(
                g.ny, g.nx
            )
        maps = {k: v.astype(np.uint8 if v.dtype == np.uint8 or v.dtype == bool else np.float32) for k, v in maps.items()}
    keys = (
        "averaged_time",
        "dt_mean",
        "max_divergence",
        "solid_leak",
        "wall_seconds",
        "steps",
        "limited_fraction",
    )
    diagnostics = {k: float(out[k]) for k in keys} | {"cells": float(g.cells)}
    diagnostics |= {"sponge_fraction": float(out["sponge_heat"] / raster.heat_k_m3_s) if raster.heat_k_m3_s else 0.0}
    return Result(
        case,
        np.array(means),
        np.array(worst),
        np.array(errors),
        units,
        rec,
        rec_error,
        float(closure),
        float(inlet.mean()),
        wind10,
        diagnostics,
        out["series"].astype(np.float32),
        maps,
    )
