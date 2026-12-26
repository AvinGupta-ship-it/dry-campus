import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from drywake.errors import UnitError
from drywake.types import Ambient, Array
from drywake.units import _FACTORS, from_kelvin, from_si, to_kelvin, to_si


@given(st.sampled_from(sorted(_FACTORS)), st.floats(1e-3, 1e6))
def test_round_trip(unit, value):
    assert from_si(to_si(value, unit), unit) == pytest.approx(value, rel=1e-12)


@given(st.sampled_from(["K", "C", "F"]), st.floats(-40, 140))
def test_temperature_round_trip(unit, value):
    assert from_kelvin(to_kelvin(value, unit), unit) == pytest.approx(value, abs=1e-9)


def test_known_values():
    assert to_si(1.0, "ton") == pytest.approx(3516.85, abs=0.01)
    assert to_kelvin(104.0, "F") == pytest.approx(313.15)
    assert np.allclose(to_si([1, 2], "MW"), [1e6, 2e6])
    with pytest.raises(UnitError):
        to_si(1.0, "furlong")


def test_wrong_units_are_rejected():
    with pytest.raises(UnitError):
        Array(60, 60, heat_w=60e3)  # 60 MW entered as kilowatts
    with pytest.raises(UnitError):
        Ambient(temperature_k=40.0)


def test_array_identities():
    a = Array(60, 50, 60e6, air_rise_k=12, discharge_fraction=0.4)
    assert a.airflow_m3_s * 1107 * 12 == pytest.approx(60e6)
    assert a.discharge_m_s * 0.4 == pytest.approx(a.demand_m_s)
