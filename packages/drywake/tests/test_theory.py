"""Identities and limits of docs/specs/THEORY.md."""

import numpy as np
import pytest

from drywake.capacity import Site, capacity_loss, input_sensitivity, power_limited_it, usable_it_power
from drywake.groups import (
    array_froude,
    buoyancy_ratio,
    buoyancy_temperature,
    buoyancy_velocity,
    discharge_ratio,
    wake_parameter,
)
from drywake.intake import IntakeClosure, inside_domain, layer_profile, mean_rise, worst_rise, worst_wind
from drywake.plant import AirCooledChiller
from drywake.types import RHO_CP, Array
from drywake.wake import PUBLISHED, elasticity, response

BASE = Array(64, 64, 20e3 * 64 * 64, intake_height_m=1.5)
CLOSURE = IntakeClosure()


def scaled(q):
    return Array(64, 64, q * 64 * 64, intake_height_m=1.5)


def test_group_identities():
    wind = 5.0
    assert buoyancy_velocity(BASE) / BASE.discharge_m_s == pytest.approx(array_froude(BASE) ** (-2 / 3))
    assert buoyancy_ratio(BASE, wind) == pytest.approx(array_froude(BASE) ** (-2 / 3) / discharge_ratio(BASE, wind))
    assert wake_parameter(BASE, wind) == pytest.approx(buoyancy_ratio(BASE, wind) ** 3 / np.pi)
    b = buoyancy_velocity(BASE) ** 3
    assert buoyancy_temperature(BASE) == pytest.approx(b ** (2 / 3) / (9.81 / 313 * 1.5))


CONSTANTS = {
    "wind": 0.05,
    "venting": 1.0,
    "discharge": 0.0,
    "capture": 0.5,
    "side": 0.0,
    "sheltering": 30.0,
    "aligned": 1.0,
    "pitch_m": 20.0,
    "roof": 1.0,
    "fetch_m": 1e-6,
    "edge_m": 1e-6,
}


def layer(sigma, wind, length, **changes):
    return layer_profile(
        sigma, 12.0, wind, length, 1e9, 1.5, 0.5, 0.0, 1.0, False, CONSTANTS | changes, "constant", 4000
    ).mean()


def test_edge_and_interior_limits():
    sigma = 18.0
    demand = sigma / 12.0
    exchange = np.cbrt((0.05 * 3) ** 3 + 9.81 / 313 * sigma * 20 * min(1, 0.5 * np.cbrt(9.81 / 313 * sigma * 20) / 3))
    interior = layer(sigma, 3.0, 5000.0, sheltering=2.0)
    assert interior == pytest.approx(sigma / exchange, rel=0.02)
    wind, length = 300.0, 2.0
    exchange = np.cbrt((0.05 * wind) ** 3 + 9.81 / 313 * sigma * 20 * min(1, 0.5 * np.cbrt(9.81 / 313 * sigma * 20) / wind))
    ventilation = demand * length / (wind * 1.5)
    expected = demand / (demand + exchange) * 12.0 * ventilation / 2
    assert layer(sigma, wind, length, sheltering=1e6) == pytest.approx(expected, rel=0.02)
    assert layer(sigma, wind, length, sheltering=1e6, fetch_m=200.0) == pytest.approx(expected * length / 600.0, rel=0.02)


def test_asymptotic_exponents():
    def peak(q):
        speeds = np.geomspace(0.5, 200, 500)
        rise = np.array(
            [
                layer_profile(q / RHO_CP, 12.0, u, 64.0, 1e9, 1.5, 0.5, 0.0, 1.0, False, CONSTANTS, "constant", 80).mean()
                for u in speeds
            ]
        )
        i = rise.argmax()
        return speeds[i], rise[i]

    (u1, r1), (u2, r2) = peak(3e5), peak(3e6)
    assert np.log(r2 / r1) / np.log(10) == pytest.approx(2 / 3, abs=0.05)
    assert np.log(u2 / u1) / np.log(10) == pytest.approx(1 / 3, abs=0.05)


def test_limits_of_the_intake_model():
    assert mean_rise(BASE, 1e4, CLOSURE) < 0.05
    unit = Array(6, 6, 20e3 * 36)
    assert mean_rise(unit, 5.0, CLOSURE) < mean_rise(BASE, 5.0, CLOSURE)
    assert worst_rise(BASE, 5.0, CLOSURE) >= mean_rise(BASE, 5.0, CLOSURE)
    speed, rise = worst_wind(BASE, CLOSURE)
    assert rise >= mean_rise(BASE, 0.7 * speed, CLOSURE) and rise >= mean_rise(BASE, 1.4 * speed, CLOSURE)
    assert not inside_domain(Array(500, 60, 20e3 * 500 * 60), 5.0)


def test_published_wake_optimum():
    f = np.geomspace(1e-5, 10, 200_001)
    ratio = (np.pi * f) ** (1 / 3)
    lift = np.exp(-6 * f**0.4)
    assert ratio[np.argmax(ratio * lift)] == pytest.approx((np.pi**0.4 / (3 * 0.4 * 6)) ** (1 / 1.2), abs=1e-3)
    value = f[np.argmax(f * response(f, 12.0))]
    assert value == pytest.approx(0.023, abs=0.002)
    assert elasticity(value, 12.0) == pytest.approx(0.0, abs=5e-3)
    assert elasticity(1e-9, 1.0) == pytest.approx(1.0, abs=2e-3)


def test_merging_lowers_downwind_warming():
    f = np.geomspace(1e-6, 100, 300)
    for x in (0.5, 5.0, 40.0):
        for m in (1.5, 2, 4, 8):
            assert np.all(response(m * f, x, PUBLISHED) <= response(f, x, PUBLISHED))


def test_capacity_expression():
    site, plant = Site(400e6), AirCooledChiller(1e12)
    t = 313.0
    assert capacity_loss(site, plant, t, 0.0) == 0.0
    pue = site.power_w / power_limited_it(site, plant, t)
    omega = plant.specific_power(t)
    errors = []
    for rise in (0.5, 1.0):
        linear = (1 + site.indoor_overhead) * omega * input_sensitivity(plant, t) * rise / pue
        errors.append(abs(capacity_loss(site, plant, t, rise) - linear))
    assert 3.0 < errors[1] / errors[0] < 5.0
    explicit = float(power_limited_it(site, plant, t + 4))
    assert usable_it_power(site, plant, t + 4).it_power_w == pytest.approx(explicit, rel=1e-10)
