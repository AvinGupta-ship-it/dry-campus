"""Command line: ``ventles run`` and ``ventles verify``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .case import Case
from .errors import VentlesError
from .grid import Grid
from .io import write
from .run import run


def _verify() -> int:
    """Three canonical flows on small grids. Returns the number of failures."""
    from .verification import bent_plume, log_law, round_plume

    rows = []
    channel = log_law(
        Grid(256.0, 128.0, 64.0, 4.0, 2.0, z_uniform_m=1e9), turnovers=(4.0, 4.0)
    )
    band = (channel["face"] > 6.0) & (channel["face"] < 0.25 * 64.0)
    shear = channel["shear"][band]
    rows.append(("dimensionless shear, mean", float(shear.mean()), 0.8, 1.2))
    still = round_plume()
    rows.append(("plume velocity exponent", still["velocity_exponent"], -0.40, -0.26))
    rows.append(
        ("plume temperature exponent", still["temperature_exponent"], -1.84, -1.50)
    )
    bent = bent_plume()
    rows.append(("bent plume exponent", bent["exponent"], 0.60, 0.74))
    failures = 0
    for name, value, low, high in rows:
        ok = low <= value <= high
        failures += not ok
        print(
            f"{name:32s} {value:8.3f}   [{low:g}, {high:g}]   {'pass' if ok else 'FAIL'}"
        )
    return failures


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="ventles", description="Large-eddy simulation of heat-rejection arrays"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    one = commands.add_parser("run", help="run a case file")
    one.add_argument("case", type=Path, help="TOML case file")
    one.add_argument("--out", type=Path, default=Path("results"))
    one.add_argument("--wall-limit-s", type=float, default=0.0)
    commands.add_parser("verify", help="check canonical flows")
    options = parser.parse_args(argv)
    if options.command == "verify":
        return int(_verify() > 0)
    try:
        result = run(Case.from_toml(options.case), wall_limit_s=options.wall_limit_s)
    except VentlesError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    path = write(result, options.out)
    for n, (mean, worst, error) in enumerate(
        zip(
            result.intake_mean_k,
            result.intake_worst_k,
            result.intake_error_k,
            strict=True,
        )
    ):
        print(
            f"array {n}: mean rise {mean:.2f} K (standard error {error:.2f}), worst unit {worst:.2f} K"
        )
    for name, value in result.receptor_k.items():
        print(f"receptor {name}: {value:.2f} K")
    print(f"heat closure {result.heat_closure:.3f}; written to {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
