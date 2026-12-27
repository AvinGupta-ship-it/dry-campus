"""Intake-layer model of array self-heating, THEORY section 3.

The air that supplies the units is a layer of height h_c. It is fed by the wind along the array, by inflow from the
two sides and by a downdraft that makes up the deficit. The downdraft carries a fraction r_d of discharged air. Near the
upwind edge and near the sides the air above the lanes is still fresh, which lowers that fraction.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from importlib import resources
from typing import Any, Literal

import numpy as np

from .errors import DomainError
from .groups import GBETA, array_froude, ventilation_number
from .types import RHO_CP, Ambient, Array, IntakeRise, Regime

Depth = Literal["length", "smaller", "constant"]
STEPS = 48
REFERENCE_INTAKE = 2.0
"""Intake height of the base compound, m. The supply length grows in proportion to the height left open below the casing."""


@dataclass(frozen=True)
class IntakeClosure:
    """Constants of the intake layer.

    wind            c1, mixing by wind
    venting         c2, buoyant venting
    discharge       c3, discharge momentum
    capture         c4, capture of the plume by wind
    side            c5, inflow from the sides
    sheltering      decay length of the along-wind supply over the lane width for 2 m intakes, wind across the lanes
    aligned         factor on the decay length for wind along the lanes
    pitch_m         exchange depth when it is independent of array size
    roof            factor on the wind-driven supply of roof-mounted arrays
    fetch_m         distance from the upwind edge over which the discharged air spreads across the lanes
    edge_m          width over which outside air reaches in from the sides
    worst           ratio of the most affected unit to the largest section-mean rise
    depth           which length sets the exchange depth
    """

    wind: float = 0.057
    venting: float = 0.58
    discharge: float = 0.3
    capture: float = 0.6
    side: float = 0.18
    sheltering: float = 1.4
    aligned: float = 0.5
    pitch_m: float = 14.0
    roof: float = 4.0
    fetch_m: float = 13.0
    edge_m: float = 19.0
    worst: float = 1.6
    depth: Depth = "constant"

    def updated(self, values: Mapping[str, float]) -> IntakeClosure:
        changes: dict[str, Any] = dict(values)
        return replace(self, **changes)

    @staticmethod
    def names() -> tuple[str, ...]:
        """Continuous constants in the order used for calibration."""
        exchange = ("wind", "venting", "discharge", "capture")
        return (*exchange, "side", "sheltering", "aligned", "pitch_m", "roof", "fetch_m", "edge_m")


@lru_cache(maxsize=1)
def _stored() -> dict[str, Any]:
    text = resources.files("drywake").joinpath("data/closure.json").read_text()
    data: dict[str, Any] = json.loads(text)
    return data


def default_closure() -> IntakeClosure:
    """Posterior median of the calibration shipped with the package."""
    return IntakeClosure(**_stored()["intake"]["median"])


def closure_samples() -> list[IntakeClosure]:
    """Posterior sample shipped with the package."""
    base = default_closure()
    names = _stored()["intake"]["sample_names"]
    return [base.updated(dict(zip(names, row, strict=True))) for row in _stored()["intake"]["samples"]]


def prediction_error() -> float:
    """Root-mean-square error of ln(rise) on the simulations that were set aside from the calibration."""
    return float(_stored()["intake"]["heldout_rms_ln"])


def layer_profile(
    sigma: Any,
    air_rise: Any,
    wind: Any,
    length: Any,
    width: Any,
    intake_height: Any,
    fraction: Any,
    lane_angle: Any,
    lane_width: Any,
    roof: Any,
    constants: Mapping[str, Any],
    depth: Depth,
    steps: int = STEPS,
) -> np.ndarray:
    """Section-mean rise at ``steps`` points along the wind; all inputs broadcast. The first axis is position."""
    c = constants
    sigma, air_rise, wind, length, width, intake_height, fraction, lane_angle, lane_width, roof = np.broadcast_arrays(
        *(
            np.asarray(v, dtype=float)
            for v in (sigma, air_rise, wind, length, width, intake_height, fraction, lane_angle, lane_width, roof)
        )
    )
    demand = sigma / air_rise
    scale = {"length": length, "smaller": np.minimum(length, width), "constant": np.asarray(c["pitch_m"], dtype=float)}[
        depth
    ]
    venting = np.cbrt(GBETA * sigma * scale)
    speed = np.maximum(wind, 1e-3)
    exchange = np.cbrt(
        (c["wind"] * speed) ** 3
        + (c["venting"] * venting) ** 3 * np.minimum(1.0, c["capture"] * venting / speed)
        + c["discharge"] ** 3 * fraction * (demand / fraction) ** 3
    )
    share = demand / (demand + exchange)
    alignment = 1.0 + (np.asarray(c["aligned"]) - 1.0) * np.sin(np.deg2rad(lane_angle)) ** 2
    shelter = np.asarray(c["sheltering"]) * lane_width * alignment * intake_height / REFERENCE_INTAKE
    supply = speed * intake_height * np.where(roof, c["roof"], 1.0)
    reach = -np.expm1(-width / c["edge_m"])
    lateral = 2 * np.asarray(c["side"]) * venting * intake_height / width
    dx = length / steps
    out = np.empty((steps, *np.broadcast_shapes(supply.shape, shelter.shape, exchange.shape, reach.shape)))
    theta = np.zeros(out.shape[1:])
    for i in range(steps):
        x = (i + 0.5) * dx
        flux = supply * np.exp(-x / shelter)
        down = np.maximum(0.0, demand - lateral - flux / shelter)
        returned = share * reach * -np.expm1(-x / c["fetch_m"])
        theta = (flux * theta / dx + down * returned * air_rise) / (flux / dx + down * (1.0 - returned) + lateral)
        out[i] = theta
    return out


def oriented_extent(array: Array, angle_deg: Any) -> tuple[Any, Any]:
    """Extent of the array along and across the wind for a wind at ``angle_deg`` to its length axis."""
    a = np.deg2rad(np.asarray(angle_deg, dtype=float))
    along = array.length_m * np.abs(np.cos(a)) + array.width_m * np.abs(np.sin(a))
    return along, array.area_m2 / along


def profile(array: Array, wind_m_s: Any, closure: IntakeClosure | None = None, angle_deg: Any = 0.0) -> np.ndarray:
    """Section-mean rise along the wind for one array and many winds."""
    k = closure or default_closure()
    along, across = oriented_extent(array, angle_deg)
    return layer_profile(
        array.heat_density / RHO_CP,
        array.air_rise_k,
        wind_m_s,
        along,
        across,
        array.intake_height_m,
        array.discharge_fraction,
        angle_deg,
        array.lane_width_m,
        array.mounting == "roof",
        asdict(k),
        k.depth,
    )


def mean_rise(array: Array, wind_m_s: Any, closure: IntakeClosure | None = None, angle_deg: Any = 0.0) -> Any:
    """Airflow-weighted mean rise."""
    return profile(array, wind_m_s, closure, angle_deg).mean(axis=0)


def worst_rise(array: Array, wind_m_s: Any, closure: IntakeClosure | None = None, angle_deg: Any = 0.0) -> Any:
    """Rise of the most affected unit."""
    k = closure or default_closure()
    return k.worst * profile(array, wind_m_s, k, angle_deg).max(axis=0)


DOMAIN = {
    "heat_density": (3e3, 4e4),
    "wind": (1.0, 14.0),
    "length": (18.0, 200.0),
    "width": (18.0, 126.0),
    "air_rise": (6.0, 16.0),
    "intake": (2.0, 6.0),
    "height": (0.0, 20.0),
}


def inside_domain(array: Array, wind_m_s: float) -> bool:
    """Whether an array and wind lie inside the simulated ranges."""
    values = {
        "heat_density": array.heat_density,
        "wind": wind_m_s,
        "length": array.length_m,
        "width": array.width_m,
        "air_rise": array.air_rise_k,
        "intake": array.intake_height_m,
        "height": array.height_m,
    }
    return all(DOMAIN[k][0] * 0.98 <= v <= DOMAIN[k][1] * 1.02 for k, v in values.items())


def classify(array: Array, wind_m_s: float) -> Regime:
    """Regime by the criteria of THEORY sections 2 and 3."""
    if array_froude(array) >= 2.0:
        return "interior-momentum"
    if ventilation_number(array, max(wind_m_s, 1e-3)) < 2.0:
        return "edge"
    return "interior-buoyant"


def intake_rise(array: Array, ambient: Ambient, closure: IntakeClosure | None = None, *, strict: bool = False) -> IntakeRise:
    """Mean and worst rise with an uncertainty from the posterior sample."""
    if array.heat_w == 0:
        return IntakeRise(0.0, 0.0, 0.0, "passive", False)
    known = inside_domain(array, ambient.wind_m_s)
    if strict and not known:
        raise DomainError("the array or wind lies outside the range covered by the simulations")
    mean = float(mean_rise(array, ambient.wind_m_s, closure, ambient.direction_deg))
    worst = float(worst_rise(array, ambient.wind_m_s, closure, ambient.direction_deg))
    spread = 0.0
    if closure is None:
        draws = [float(mean_rise(array, ambient.wind_m_s, k, ambient.direction_deg)) for k in closure_samples()[:200]]
        spread = float(np.hypot(np.std(draws), prediction_error() * mean))
    return IntakeRise(mean, worst, spread, classify(array, ambient.wind_m_s), not known)


def worst_wind(
    array: Array, closure: IntakeClosure | None = None, angle_deg: float = 0.0, bounds: tuple[float, float] = (0.3, 30.0)
) -> tuple[float, float]:
    """Wind speed of largest mean rise and that rise."""
    speeds = np.geomspace(*bounds, 400)
    rise = mean_rise(array, speeds, closure, angle_deg)
    i = int(np.argmax(rise))
    if 0 < i < len(speeds) - 1:
        x, y = np.log(speeds[i - 1 : i + 2]), rise[i - 1 : i + 2]
        a, b, c = np.polyfit(x, y, 2)
        if a < 0:
            peak = -b / (2 * a)
            return float(np.exp(peak)), float(np.polyval((a, b, c), peak))
    return float(speeds[i]), float(rise[i])


def rise_table(array: Array, closure: IntakeClosure, angles_deg: np.ndarray, speeds: np.ndarray) -> np.ndarray:
    """Mean rise on a grid of angle (rows) and speed (columns), for interpolation over long records."""
    return np.stack([mean_rise(array, speeds, closure, float(a)) for a in angles_deg])
