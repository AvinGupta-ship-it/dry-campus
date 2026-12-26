import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from drywake.capacity import Site, heat_balance, usable_it_power
from drywake.errors import DomainError
from drywake.plant import AirCooledChiller, CoolingPlant, DryCooler, HybridPlant

AIR = np.linspace(13, 51.6, 60) + 273.15


@pytest.mark.parametrize("water", [7.0, 12.0, 18.0, 23.0])
def test_chiller_is_physical(water):
    chiller = AirCooledChiller(1e6, cop_rated=3.3, water_c=water)
    warm = AIR[water + 8 + 273.15 < AIR]
    power, capacity = chiller.power_w(1e6, warm), chiller.capacity_w(warm)
    assert np.all(np.diff(power) > 0) and np.all(np.diff(capacity) < 0)
    carnot = (water + 273.15) / (warm - water - 273.15)
    assert np.all(1e6 / power < carnot)


def test_chiller_rejects_air_outside_its_curves():
    with pytest.raises(DomainError):
        AirCooledChiller(1e6).power_w(1e6, 330.0)


def test_dry_cooler_design_point_and_monotonicity():
    cooler = DryCooler(1e6, supply_c=40, approach_k=6)
    assert cooler.speed(1e6, cooler.limit_k) == pytest.approx(1.0, abs=5e-3)
    t = np.linspace(280, cooler.limit_k, 25)
    assert np.all(np.diff(cooler.power_w(1e6, t)) >= -1e-9)
    assert np.all(np.diff(cooler.capacity_w(np.linspace(290, 310, 8))) < 0)


def test_hybrid_plant_meets_load_above_the_coil_limit():
    cooler = DryCooler(1e6, supply_c=40, approach_k=6)
    plant = HybridPlant(cooler, AirCooledChiller(1e6, water_c=22))
    coil, trim = plant.split(1e6, cooler.limit_k + 5)
    assert 0 < trim < 1e6 and coil + trim == pytest.approx(1e6)
    assert float(plant.split(1e6, cooler.limit_k - 1)[1]) == pytest.approx(0.0, abs=2e3)
    assert plant.capacity_w(np.array(cooler.limit_k + 5)) > 1e6


@given(st.floats(290, 322), st.floats(0.0, 0.1), st.floats(0.0, 1.0))
def test_energy_balance(t, overhead, share):
    site = Site(100e6, overhead, overhead * share)
    chiller: CoolingPlant = AirCooledChiller(1e12)
    result = usable_it_power(site, chiller, t)
    balance = heat_balance(site, chiller, result.it_power_w, t)
    assert balance["electricity_in"] == pytest.approx(site.power_w, rel=1e-9)
    assert balance["electricity_in"] == pytest.approx(balance["heat_to_array"] + balance["heat_other"], rel=1e-12)


def test_binding_constraint_switches():
    site = Site(100e6)
    assert usable_it_power(site, AirCooledChiller(1e12), 313.0).binding == "site power"
    assert usable_it_power(site, AirCooledChiller(40e6), 313.0).binding == "cooling capacity"
