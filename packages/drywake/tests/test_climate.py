import numpy as np
import pandas as pd
import pytest

from drywake.climate import (
    fill_calms,
    parse_isd,
    read_isd,
    return_value,
    solar_elevation,
    stationary_bootstrap,
    to_hourly,
    transfer_wind,
)
from drywake.errors import ProvenanceError

HEADER = ["STATION", "DATE", "REPORT_TYPE", "CIG", "DEW", "TMP", "WND"]


def frame(rows):
    return pd.DataFrame(rows, columns=HEADER)


GOOD = ["1", "2020-07-01T12:51:00", "FM-15", "22000,5,9,N", "+0150,1", "+0350,1", "180,1,N,0051,1"]


def test_parse_values_and_flags():
    bad_flag = [*GOOD[:5], "+0360,3", GOOD[6]]
    missing = [*GOOD[:5], "+9999,9", "999,9,9,9999,9"]
    calm = [*GOOD[:6], "999,9,C,0000,1"]
    special = [*GOOD[:2], "FM-12", *GOOD[3:]]
    out = parse_isd(frame([GOOD, bad_flag, missing, calm, special]))
    assert len(out) == 4
    assert out.t_c.iloc[0] == 35.0 and out.wind_m_s.iloc[0] == 5.1 and out.direction_deg.iloc[0] == 180
    assert np.isnan(out.t_c.iloc[1]) and np.isnan(out.t_c.iloc[2]) and np.isnan(out.wind_m_s.iloc[2])
    assert out.calm.iloc[3] and out.wind_m_s.iloc[3] == 0
    assert str(out.index.tz) == "UTC"


def test_hourly_selection_keeps_gaps():
    times = ["2020-03-08T06:55:00", "2020-03-08T07:20:00", "2020-03-08T07:58:00", "2020-03-08T11:02:00"]
    rows = [[*GOOD[:1], t, *GOOD[2:5], f"+0{100 + 10 * i},1", GOOD[6]] for i, t in enumerate(times)]
    hourly = to_hourly(parse_isd(frame(rows)))
    assert list(hourly.index.hour) == [7, 8, 9, 10, 11]
    assert hourly.t_c.iloc[0] == 10.0 and hourly.t_c.iloc[1] == 12.0
    assert hourly.t_c.isna().tolist() == [False, False, True, True, False]


def test_files_of_two_stations_are_rejected(tmp_path):
    for name in ("1", "2"):
        frame([[name, *GOOD[1:]]]).to_csv(tmp_path / f"{name}.csv", index=False)
    with pytest.raises(ProvenanceError):
        read_isd([tmp_path / "1.csv", tmp_path / "2.csv"], 0, 0)


def test_calms_and_height_transfer():
    hours = to_hourly(parse_isd(frame([[*GOOD[:6], "999,9,C,0000,1"], GOOD])).sort_index())
    filled = fill_calms(hours, np.random.default_rng(0))
    assert ((filled.wind_m_s > 0) & filled.direction_deg.between(0, 360)).all()
    assert transfer_wind(5.0, 10, 10, 0.1, 0.1) == pytest.approx(5.0)
    assert transfer_wind(5.0, 10, 20, 0.1, 0.1) == pytest.approx(5.0 * np.log(200) / np.log(100))
    assert transfer_wind(5.0, 10, 10, 0.03, 0.5) < 5.0


def test_solar_elevation():
    noon = pd.DatetimeIndex(["2020-06-21T19:30:00"], tz="UTC")
    assert solar_elevation(noon, 33.43, -112.0)[0] == pytest.approx(80.0, abs=0.6)
    assert solar_elevation(pd.DatetimeIndex(["2020-06-21T07:30:00"], tz="UTC"), 33.43, -112.0)[0] < 0


def test_return_value_recovers_a_known_distribution():
    from scipy.stats import genextreme

    rng = np.random.default_rng(4)
    truth = genextreme.ppf(0.95, 0.2, loc=40, scale=1.2)
    covered = 0
    for _ in range(12):
        fit = return_value(genextreme.rvs(0.2, loc=40, scale=1.2, size=25, random_state=rng))
        covered += fit.low <= truth <= fit.high
    assert covered >= 9


def test_bootstrap_block_length():
    index = stationary_bootstrap(50_000, 20.0, np.random.default_rng(1))
    jumps = np.count_nonzero(np.diff(index) != 1)
    assert 50_000 / jumps == pytest.approx(20, rel=0.08)
    assert index.min() >= 0 and index.max() < 50_000


def test_bootstrap_coverage_for_correlated_series():
    rng = np.random.default_rng(2)
    hits = 0
    for _ in range(60):
        noise = rng.standard_normal(600)
        x = np.empty(600)
        x[0] = noise[0]
        for i in range(1, 600):
            x[i] = 0.6 * x[i - 1] + noise[i]
        means = [x[stationary_bootstrap(600, 20.0, rng)].mean() for _ in range(200)]
        low, high = np.quantile(means, [0.025, 0.975])
        hits += low <= 0 <= high
    assert hits / 60 > 0.82
