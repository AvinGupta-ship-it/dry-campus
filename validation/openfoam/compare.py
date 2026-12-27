"""Runs the ventles side of a cross-code case and appends both results to results/cross_code.csv."""

from __future__ import annotations

import argparse
import dataclasses
from pathlib import Path

import numpy as np
import pandas as pd
from ventles import Case, run
from ventles.stats import mean_error

ROOT = Path(__file__).resolve().parents[2]


def intake_series(run_folder: Path) -> np.ndarray:
    """Time and intake temperature. A restarted run leaves several files; the later one holds where they overlap."""
    files = sorted(
        (run_folder / "postProcessing" / "intakeMean").glob("*/surfaceFieldValue*.dat"), key=lambda p: p.stat().st_mtime
    )
    merged: dict[float, float] = {}
    for path in files:
        merged.update({round(row[0], 3): row[1] for row in np.atleast_2d(np.loadtxt(path))})
    return np.array(sorted(merged.items()))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("openfoam", type=Path, help="directory of the finished OpenFOAM run")
    parser.add_argument(
        "--scheme", default="blended", choices=("blended", "central"), help="momentum scheme of the OpenFOAM run"
    )
    parser.add_argument(
        "--start", type=float, help="start of the averaging window in s; default: the spin-up time of the case"
    )
    options = parser.parse_args()
    case = Case.from_toml(options.case)
    path = ROOT / "results" / "cross_code.csv"
    table = pd.read_csv(path) if path.exists() else pd.DataFrame({"case": [], "scheme": []})
    series = intake_series(options.openfoam)
    start = case.spin_time if options.start is None else options.start
    window = series[series[:, 0] >= start, 1] - case.temperature_k
    row = {
        "case": case.name,
        "scheme": options.scheme,
        "wind_m_s": case.wind_m_s,
        "heat_kw_m2": case.arrays[0].heat_density_w_m2 / 1e3,
        "dx_m": case.grid.dx_m,
        "dz_m": case.grid.dz_m,
        "openfoam_k": window.mean(),
        "openfoam_se_k": mean_error(window, 1.0),
    }
    known = table[table.case == case.name]
    if len(known):  # the ventles runs are the same for every OpenFOAM scheme
        row |= {c: known.iloc[0][c] for c in table.columns if c.startswith("ventles")}
    else:
        for label, closure in (("ventles", case.closure), ("ventles_amd", "amd")):
            result = run(dataclasses.replace(case, closure=closure), keep_maps=False)
            row |= {
                f"{label}_k": float(result.intake_mean_k[0]),
                f"{label}_se_k": float(result.intake_error_k[0]),
                f"{label}_worst_k": float(result.intake_worst_k[0]),
            }
    table = table[(table.case != case.name) | (table.scheme != options.scheme)]
    table = pd.concat([table, pd.DataFrame([row])], ignore_index=True)
    table.to_csv(path, index=False, float_format="%.5g")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
