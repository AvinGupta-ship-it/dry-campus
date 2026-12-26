import json

import numpy as np
import pandas as pd
import pytest

from drywake.campus import campus_rise, influence, relative_angle
from drywake.cli import main
from drywake.intake import IntakeClosure
from drywake.limits import (
    DryPlant,
    chiller_free_density,
    consolidation_change,
    exceedance_hours,
    hazard_rate,
    hourly_rise,
    row_of_blocks,
)
from drywake.types import Ambient, Array, Block, Campus
from drywake.wake import PUBLISHED, wake_rise

ROOF = Array(30, 60, 15e3 * 1800, height_m=12, mounting="roof", intake_height_m=2.0)
K = IntakeClosure()


def record(n=6000, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {"t_c": rng.normal(20, 8, n), "wind_m_s": rng.weibull(2, n) * 5, "direction_deg": rng.uniform(0, 360, n)}
    )


def test_only_upwind_blocks_warm_others():
    campus = row_of_blocks(ROOF, 3, 60)
    north = influence(campus, Ambient(wind_m_s=5, direction_deg=0), PUBLISHED)
    assert np.allclose(np.triu(north), 0) and north[1, 0] > 0 and north[2, 0] > 0
    south = influence(campus, Ambient(wind_m_s=5, direction_deg=180), PUBLISHED)
    assert np.allclose(south, north[::-1, ::-1])
    west = influence(campus, Ambient(wind_m_s=5, direction_deg=270), PUBLISHED)
    assert west.max() < 0.2 * north.max()


def test_pooling_never_raises_the_estimate():
    campus = row_of_blocks(ROOF, 4, 40)
    ambient = Ambient(wind_m_s=6)
    assert np.all(
        campus_rise(campus, ambient, K, PUBLISHED, "pooled") <= campus_rise(campus, ambient, K, PUBLISHED, "linear") + 1e-12
    )


def test_angles_fold():
    block = Block(ROOF, 0, 0, bearing_deg=30)
    assert [relative_angle(block, d) for d in (30, 210, 120, 75, 345)] == [0, 0, 90, 45, 45]


def test_wake_decays_off_axis():
    ambient = Ambient(wind_m_s=6)
    values = wake_rise(ROOF, ambient, 100.0, np.array([0.0, 40.0, 100.0]), PUBLISHED)
    assert values[0] > values[1] > values[2]
    assert wake_rise(ROOF, ambient, -5.0, 0.0, PUBLISHED) == 0


def test_density_limit_brackets_the_allowance():
    hours = record()
    plant = DryPlant(40.0)
    layout = lambda q: Array(60, 60, q * 3600, intake_height_m=2.0)  # noqa: E731
    base = exceedance_hours(hours.t_c, 0.0, plant.limit_c)
    limit = chiller_free_density(plant, hours, layout, base * 1.6 + 5, closure=K)
    assert limit.feasible and limit.heat_density_w_m2 is not None
    q = limit.heat_density_w_m2
    assert (
        exceedance_hours(hours.t_c, hourly_rise(layout(q * 1.02), hours, closure=K), plant.limit_c) >= limit.hours_at_limit
    )
    assert not chiller_free_density(plant, hours, layout, base * 0.5, closure=K).feasible


def test_hazard_rate_of_an_exponential_tail():
    t = np.random.default_rng(0).exponential(2.0, 400_000)
    assert hazard_rate(t, 5.0) == pytest.approx(0.5, rel=0.03)


def test_consolidation_terms_add_up():
    out = consolidation_change(ROOF, 3, 40.0, 5.0, K, PUBLISHED)
    assert out["net_k"] == pytest.approx(out["self_change_k"] - out["downwind_avoided_k"])


def test_empty_wind_field_order_is_irrelevant():
    blocks = row_of_blocks(ROOF, 3, 60).blocks
    ambient = Ambient(wind_m_s=5, direction_deg=20)
    assert np.allclose(
        campus_rise(Campus(blocks), ambient, K, PUBLISHED), campus_rise(Campus(blocks[::-1]), ambient, K, PUBLISHED)[::-1]
    )


def test_command_line(capsys):
    assert main(["--json", "rise", "--length", "60", "--width", "60", "--heat-mw", "54", "--wind", "5"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["mean_rise_k"] > 0 and out["heat_density_kw_m2"] == pytest.approx(15)
    assert main(["worst-wind", "--length", "60", "--width", "60", "--heat-mw", "54"]) == 0
    assert main(["--json", "capacity", "--site-mw", "400", "--air-c", "40", "--rise-k", "5"]) == 0
    assert 0 < json.loads(capsys.readouterr().out.splitlines()[-1])["loss_percent"] < 20
    assert main(["rise", "--length", "60", "--width", "60", "--heat-mw", "0.054", "--wind", "5"]) == 2
