"""E05: simulated chiller compounds against the regression of Watson and de Charentenay, and the cross-code comparison."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from common import RESULTS, ROOT, save_json
from les_table import load


def published_mean(length: np.ndarray) -> np.ndarray:
    """Mean rise at 10 m/s for wind along the chillers, K."""
    return 8.7 * np.maximum((length - 38.9) / 26.8, -1.0) + 9.0


def published_worst(length: np.ndarray) -> np.ndarray:
    return 18.7 * np.maximum((length - 38.9) / 26.8, -1.0) + 19.5


def main() -> None:
    t = load("V5_*")
    t["length_along"] = np.where(t.angle == 90, t.width, t.length)
    t["published_mean"], t["published_worst"] = published_mean(t.length_along), published_worst(t.length_along)
    t["ratio_mean"], t["ratio_worst"] = t.theta / t.published_mean, t.worst / t.published_worst
    core = t[(t.wind == 10) & (t.angle == 90) & t.length_along.between(25, 65)]
    payload = {
        "median_ratio_mean": float(core.ratio_mean.median()),
        "median_ratio_worst": float(core.ratio_worst.median()),
        "runs": json.loads(t[["name", "wind", "angle", "length_along", "theta", "se", "worst", "published_mean", "published_worst", "ratio_mean"]]
                           .to_json(orient="records")),
    }  # fmt: skip
    path = RESULTS / "cross_code.csv"
    if path.exists():
        c = pd.read_csv(path)
        c["ratio"] = c.ventles_k / c.openfoam_k
        payload["cross_code"] = json.loads(c.to_json(orient="records"))
    save_json("e05", payload, [ROOT / "sources" / "SOURCE_REGISTRY.csv"])
    print(json.dumps(payload, indent=1))


if __name__ == "__main__":
    main()
