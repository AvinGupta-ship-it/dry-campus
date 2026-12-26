"""Command line interface. Inputs use engineering units; computations use SI."""

from __future__ import annotations

import argparse
import json
import sys
from typing import Any

import numpy as np

from .capacity import Site, capacity_loss, usable_it_power
from .errors import DrywakeError
from .groups import array_froude, buoyancy_ratio, buoyancy_velocity, ventilation_number
from .intake import intake_rise, worst_wind
from .plant import AirCooledChiller
from .types import Ambient, Array
from .units import to_kelvin, to_si


def _array(options: argparse.Namespace) -> Array:
    return Array(
        length_m=options.length,
        width_m=options.width,
        heat_w=to_si(options.heat_mw, "MW"),
        air_rise_k=options.air_rise,
        height_m=options.height,
        discharge_fraction=options.fraction,
        intake_height_m=options.intake,
        lane_width_m=options.lane,
        mounting="roof" if options.height > 0 else "yard",
    )


def _add_array(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--length", type=float, required=True, help="array length along the wind, m")
    parser.add_argument("--width", type=float, required=True, help="array width, m")
    parser.add_argument("--heat-mw", type=float, required=True, help="heat rejected by the array, MW")
    parser.add_argument("--air-rise", type=float, default=12.0, help="air temperature rise across a unit, K")
    parser.add_argument(
        "--height", type=float, default=0.0, help="height of the roof that carries the array, m; 0 for a yard"
    )
    parser.add_argument("--fraction", type=float, default=0.5, help="share of plan area occupied by discharge")
    parser.add_argument("--intake", type=float, default=2.0, help="height of the intake opening, m")
    parser.add_argument("--lane", type=float, default=4.5, help="lane width, m")


def _print(record: dict[str, Any], as_json: bool) -> None:
    if as_json:
        print(json.dumps(record))
        return
    width = max(map(len, record))
    for key, value in record.items():
        print(f"{key:{width}s}  {value:.4g}" if isinstance(value, float) else f"{key:{width}s}  {value}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="drywake", description="Self-heating of air-cooled heat-rejection arrays")
    parser.add_argument("--json", action="store_true", help="print JSON")
    commands = parser.add_subparsers(dest="command", required=True)
    rise = commands.add_parser("rise", help="intake temperature rise at a wind speed")
    _add_array(rise)
    rise.add_argument("--wind", type=float, required=True, help="wind speed 10 m above the array surface, m/s")
    rise.add_argument("--angle", type=float, default=0.0, help="angle between wind and array length, degrees")
    _add_array(commands.add_parser("worst-wind", help="wind speed of largest rise"))
    loss = commands.add_parser("capacity", help="usable IT power at a fixed site power limit")
    loss.add_argument("--site-mw", type=float, required=True)
    loss.add_argument("--air-c", type=float, required=True, help="ambient temperature, °C")
    loss.add_argument("--rise-k", type=float, required=True, help="intake temperature rise, K")
    loss.add_argument("--water-c", type=float, default=18.0, help="chilled water supply, °C")
    loss.add_argument(
        "--cop", type=float, default=3.0, help="rated coefficient of performance at 6.7 °C water and 35 °C air"
    )
    options = parser.parse_args(argv)
    try:
        if options.command == "rise":
            array = _array(options)
            result = intake_rise(array, Ambient(wind_m_s=options.wind, direction_deg=options.angle))
            record: dict[str, Any] = {
                "mean_rise_k": result.mean_k,
                "standard_deviation_k": result.std_k,
                "worst_unit_rise_k": result.worst_k,
                "regime": result.regime,
                "extrapolated": result.extrapolated,
                "heat_density_kw_m2": array.heat_density / 1e3,
                "buoyancy_ratio": float(buoyancy_ratio(array, options.wind)),
                "array_froude": array_froude(array),
                "ventilation_number": float(ventilation_number(array, options.wind)),
            }
        elif options.command == "worst-wind":
            array = _array(options)
            speed, value = worst_wind(array)
            record = {"wind_m_s": speed, "mean_rise_k": value, "buoyancy_velocity_m_s": buoyancy_velocity(array)}
        else:
            site = Site(to_si(options.site_mw, "MW"))
            plant = AirCooledChiller(rated_capacity_w=np.inf, cop_rated=options.cop, water_c=options.water_c)
            air = to_kelvin(options.air_c)
            clean, heated = usable_it_power(site, plant, air), usable_it_power(site, plant, air + options.rise_k)
            record = {
                "it_power_mw": heated.it_power_w / 1e6,
                "it_power_without_rise_mw": clean.it_power_w / 1e6,
                "loss_percent": 100 * float(capacity_loss(site, plant, air, options.rise_k)),
                "pue": heated.pue,
            }
    except DrywakeError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    _print(record, options.json)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
