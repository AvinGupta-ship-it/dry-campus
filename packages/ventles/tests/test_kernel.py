"""Verification of the numerical kernel against exact solutions and invariants."""

import numpy as np
import pytest

from ventles import Building, Case, Compound, Grid
from ventles.run import _call, run

BASE = dict(
    z0=0.0,
    gbeta=0.0,
    u_target=None,
    force_x=0.0,
    fringe_rate=0.0,
    nudge_rate=0.0,
    smagorinsky=0.0,
    closure=2,
    prandtl_t=1.0,
    courant=0.3,
    dt_max=10.0,
    n_scalars=1,
    surface_flux=0.0,
    sponge_base=1e9,
    sponge_rate=0.0,
    t_average=0.0,
    t_series=1e9,
    wall_limit=0.0,
)


def uniform_grid(n, m, length=64.0):
    return Grid(length, length, length, length / n, length / m, z_uniform_m=1e9)


def solve(grid, u=None, v=None, w=None, s0=None, s1=None, **options):
    zero = np.zeros(grid.shape, np.float32)
    fields = {
        k: np.ascontiguousarray(zero if a is None else a, dtype=np.float32).copy()
        for k, a in (("u", u), ("v", v), ("w", w), ("s0", s0))
    }
    if s1 is not None:
        fields["s1"] = np.ascontiguousarray(s1, dtype=np.float32).copy()
    out = _call(
        grid,
        fields,
        ("profile",),
        0,
        fringe_start=grid.nx,
        budget_column=grid.nx // 2,
        **{**BASE, **options},
    )
    return fields, out


def faces(grid):
    d = grid.dx_m
    x, y = np.arange(grid.nx) * d, np.arange(grid.ny) * d
    return x, y, grid.x, grid.y, grid.z, grid.z_face[:-1]


def taylor_green(n, plane, viscosity=0.05, time=20.0):
    """L2 error after viscous decay of a steady vortex array translated along x."""
    g = uniform_grid(n, n)
    xf, yf, xc, yc, zc, zf = faces(g)
    k = 2 * np.pi / 64.0
    drift = 1.0 if plane == "xy" else 0.0
    if plane == "xy":

        def exact(t):
            f = np.exp(-2 * viscosity * k * k * t)
            u = drift + f * np.sin(k * (xf - drift * t))[None, None, :] * np.cos(
                k * yc
            )[None, :, None] * np.ones((g.nz, 1, 1))
            v = (
                -f
                * np.cos(k * (xc - drift * t))[None, None, :]
                * np.sin(k * yf)[None, :, None]
                * np.ones((g.nz, 1, 1))
            )
            return u, v, np.zeros(g.shape)
    else:

        def exact(t):
            f = np.exp(-2 * viscosity * k * k * t)
            along, across = (xf, xc) if plane == "xz" else (yf, yc)
            a = f * np.sin(k * along)[None, :] * np.cos(k * zc)[:, None]
            b = -f * np.cos(k * across)[None, :] * np.sin(k * zf)[:, None]
            zero = np.zeros(g.shape)
            if plane == "xz":
                return a[:, None, :] + zero, zero, b[:, None, :] + zero
            return zero, a[:, :, None] + zero, b[:, :, None] + zero

    u, v, w = exact(0.0)
    fields, out = solve(g, u, v, w, smagorinsky=viscosity, t_spin=time)
    end = exact(time)
    error = np.sqrt(
        sum(np.mean((fields[c] - e) ** 2) for c, e in zip("uvw", end, strict=True))
    )
    return error, out


@pytest.mark.parametrize("plane", ["xy", "xz", "yz"])
def test_taylor_green_second_order(plane):
    coarse, _ = taylor_green(16, plane)
    fine, out = taylor_green(32, plane)
    assert np.log2(coarse / fine) > 1.8
    assert fine < 0.02
    assert out["max_divergence"] < 1e-4


def test_rotational_symmetry():
    rng = np.random.default_rng(3)
    g = uniform_grid(24, 24)
    u, v, w, s = (rng.uniform(-1, 1, g.shape).astype(np.float32) for _ in range(4))
    options = dict(closure=0, smagorinsky=0.13, gbeta=0.03, z0=0.1, t_spin=3.0)
    a, _ = solve(g, u, v, w, s, **options)
    b, _ = solve(
        g,
        v.swapaxes(1, 2),
        u.swapaxes(1, 2),
        w.swapaxes(1, 2),
        s.swapaxes(1, 2),
        **options,
    )
    assert np.abs(a["u"] - b["v"].swapaxes(1, 2)).max() < 2e-3
    assert np.abs(a["w"] - b["w"].swapaxes(1, 2)).max() < 2e-3
    assert np.abs(a["s0"] - b["s0"].swapaxes(1, 2)).max() < 2e-3


def advect(n):
    g = uniform_grid(n, 8)
    kx = 2 * np.pi / 64.0
    s = lambda t: (
        (
            np.sin(kx * (g.x - t))[None, None, :]
            * np.cos(kx * (g.y - 0.5 * t))[None, :, None]
        )
        * np.ones((g.nz, 1, 1))
    )
    fields, _ = solve(
        g, np.ones(g.shape), 0.5 * np.ones(g.shape), None, s(0), t_spin=32.0
    )
    return np.sqrt(np.mean((fields["s0"] - s(32.0)) ** 2))


def test_scalar_advection_order_and_bounds():
    assert np.log2(advect(32) / advect(64)) > 1.8
    g = uniform_grid(32, 8)
    box = (
        (np.abs(g.x - 32) < 10)[None, None, :] & (np.abs(g.y - 32) < 10)[None, :, None]
    ) * np.ones((g.nz, 1, 1))
    fields, _ = solve(g, np.ones(g.shape), np.ones(g.shape), None, box, t_spin=20.0)
    assert fields["s0"].min() > -1e-3 and fields["s0"].max() < 1 + 1e-3
    assert fields["s0"].sum() == pytest.approx(box.sum(), rel=1e-5)


def test_internal_wave_frequency():
    """Standing wave in uniform stratification: omega = N k / sqrt(k^2 + m^2)."""
    g = uniform_grid(32, 32)
    k, m, n2 = 2 * np.pi / 64, np.pi / 64, 0.01
    omega = np.sqrt(n2) * k / np.hypot(k, m)
    gbeta = 0.03
    amplitude = (
        0.02
        * np.cos(k * g.x)[None, None, :]
        * np.sin(m * g.z)[:, None, None]
        * np.ones((1, g.ny, 1))
    )
    strat = np.full(g.nz + 1, n2 / gbeta)
    period = 2 * np.pi / omega
    fields, _ = solve(
        g,
        s1=amplitude,
        n_scalars=2,
        gbeta=gbeta,
        strat=strat,
        t_spin=period / 4,
        dt_max=0.2,
    )
    assert np.abs(fields["s1"]).max() < 0.03 * 0.02
    fields, _ = solve(
        g,
        s1=amplitude,
        n_scalars=2,
        gbeta=gbeta,
        strat=strat,
        t_spin=period / 2,
        dt_max=0.2,
    )
    assert np.sum(fields["s1"] * amplitude) / np.sum(amplitude**2) == pytest.approx(
        -1.0, abs=0.02
    )


def test_buoyant_acceleration_of_uniform_layer():
    """A horizontally periodic hydrostatic layer stays at rest."""
    g = uniform_grid(16, 16)
    s = np.linspace(0, 5, g.nz)[:, None, None] * np.ones(g.shape)
    fields, _ = solve(g, s0=s, gbeta=0.03, t_spin=10.0, dt_max=0.5)
    assert np.abs(fields["w"]).max() < 1e-4


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    import os

    os.environ["VENTLES_CACHE"] = str(tmp_path_factory.mktemp("cache"))
    g = Grid(160, 80, 60, 2.5, 1.5, z_uniform_m=12)
    array = Compound(50, 40, 20, 20, 15e3, strip_m=5, lane_m=5)
    return run(Case("small", g, 5.0, arrays=(array,), average_s=120, spin_s=60))


def test_heat_budget_closes(small):
    assert small.heat_closure == pytest.approx(1.0, abs=0.02)


def test_inflow_is_clean(small):
    assert abs(small.inflow_rise_k) < 0.01
    assert small.wind_10m_m_s == pytest.approx(5.0, rel=0.05)


def test_airflow_and_solids(small):
    assert small.diagnostics["solid_leak"] < 0.05 * small.case.arrays[0].discharge_m_s


def test_no_buoyancy_velocity_similarity(tmp_path, monkeypatch):
    """Without buoyancy the rise is unchanged when wind, heat flux and airflow scale together."""
    monkeypatch.setenv("VENTLES_CACHE", str(tmp_path))
    g = Grid(160, 80, 60, 2.5, 1.5, z_uniform_m=12)
    rises = []
    for scale in (1.0, 2.0):
        array = Compound(50, 40, 20, 20, 10e3 * scale, strip_m=5, lane_m=5)
        case = Case(
            "s",
            g,
            4.0 * scale,
            arrays=(array,),
            buoyancy=False,
            average_s=120 / scale,
            spin_s=80 / scale,
        )
        rises.append(run(case, keep_maps=False).intake_mean_k[0])
    assert rises[1] == pytest.approx(rises[0], rel=0.05)


def test_building_blocks_flow(tmp_path, monkeypatch):
    monkeypatch.setenv("VENTLES_CACHE", str(tmp_path))
    g = Grid(160, 80, 60, 2.5, 1.5, z_uniform_m=12)
    result = run(
        Case(
            "b",
            g,
            5.0,
            buildings=(Building(50, 40, 20, 20, 12),),
            average_s=60,
            spin_s=40,
        )
    )
    behind = result.maps["u_xz"][2, 26:30].mean()
    assert behind < 1.0
    assert result.diagnostics["solid_leak"] < 0.05
