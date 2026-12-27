"""Collects the simulation summaries into one table."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from drywake.types import RHO_CP, Array

from common import LES, RESULTS, write_manifest


def numerical_error() -> dict[str, float]:
    """Relative errors measured in E07: scatter between repeated runs (at least 1 percent) and discretization error."""
    summary = json.loads((RESULTS / "e07.json").read_text())["summary"]
    return {"scatter": max(0.01, summary["repeat_scatter_ln"]), "grid": summary["u_grid_ln_theta"], "closure": summary["u_closure_ln"]}


def load(match: str = "*") -> pd.DataFrame:
    rows = []
    for path in sorted(LES.glob(f"{match}.json")):
        d = json.loads(path.read_text())
        case, diag = d["case"], d["diagnostics"]
        row = {
            "name": d["case_id"],
            "campaign": d["campaign"],
            "split": d["split"],
            "wind": case["wind_m_s"],
            "wind_simulated": d["wind_10m_m_s"],
            "closure": case["closure"],
            "buoyancy": case["buoyancy"],
            "roughness": case["roughness_m"],
            "dx": case["grid"]["dx_m"],
            "dz": case["grid"]["dz_m"],
            "heat_closure": d["heat_closure"],
            "inflow_theta": d["inflow_theta_k"],
            "averaged_s": diag["averaged_time"],
            "seconds": diag["wall_seconds"],
            "cells": diag["cells"],
            "steps": diag["steps"],
            "arrays": len(case["arrays"]),
        }
        if case["arrays"]:
            a = case["arrays"][0]
            pitch = a["strip_m"] + a["lane_m"]
            rows_n = max(1, round(a["length_m"] / pitch))
            length = rows_n * pitch
            row |= {
                "theta": float(np.mean(d["theta_mean_k"])),
                "worst": float(np.max(d["theta_worst_k"])),
                "se": float(np.nanmean(d["theta_mean_se_k"])),
                "q": a["heat_density_w_m2"],
                "length": length,
                "width": a["width_m"],
                "air_rise": a["air_rise_k"],
                "strip": a["strip_m"],
                "lane": a["lane_m"],
                "fraction": a["strip_m"] / pitch,
                "base": a["base_m"],
                "intake": a["intake_m"],
                "angle": a["angle_deg"],
                "screen": a["screen_m"],
                "layout": a["intake"],
            }
            sigma = row["q"] / RHO_CP
            gbeta = 9.81 / case["temperature_k"]
            row["w0"] = sigma / row["air_rise"] / row["fraction"]
            along = length if row["angle"] % 180 < 45 else row["width"]
            row["along"], row["across"] = along, length * row["width"] / along
            row["u_b"] = (gbeta * sigma * along) ** (1 / 3)
            row["ratio"] = row["u_b"] / row["wind"]
            row["froude"] = row["w0"] / np.sqrt(gbeta * row["air_rise"] * row["fraction"] * along)
            row["ventilation"] = sigma / row["air_rise"] * along / (row["wind"] * row["intake"])
        row |= {f"r_{k}": v for k, v in d["receptor_k"].items()}
        row |= {f"rse_{k}": v for k, v in d["receptor_se_k"].items()}
        rows.append(row)
    return pd.DataFrame(rows)


def as_array(row: pd.Series) -> Array:
    """drywake description of a simulated array."""
    return Array(
        length_m=row.length,
        width_m=row.width,
        heat_w=row.q * row.length * row.width,
        air_rise_k=row.air_rise,
        height_m=row.base,
        discharge_fraction=row.fraction,
        intake_height_m=row.intake,
        lane_width_m=row.lane,
        mounting="roof" if row.base > 0 else "yard",
    )


def main() -> None:
    table = load()
    path = RESULTS / "les_summary.parquet"
    table.to_parquet(path)
    write_manifest(path)
    bad = table[(table.heat_closure - 1).abs() > 0.02]
    print(len(table), "runs;", len(bad), "outside the heat-closure band;", round(table.seconds.sum() / 3600, 1), "core hours")
    if len(bad):
        print(bad[["name", "heat_closure"]].to_string(index=False))


if __name__ == "__main__":
    main()
