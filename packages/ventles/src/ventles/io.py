"""Storage of results: one JSON summary and one compressed array file per case."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from .run import Result


def write(result: Result, directory: str | Path) -> Path:
    """Write ``<name>.json`` and ``<name>.npz`` and return the path of the summary."""
    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    arrays = root / f"{result.case.name}.npz"
    units = {f"units_{n}": u.astype(np.float32) for n, u in enumerate(result.unit_rise_k)}
    contents: dict[str, Any] = {"series": result.series, **units, **result.maps}
    np.savez_compressed(arrays, **contents)
    summary = result.summary()
    summary["profile_artifact"] = arrays.name
    summary["profile_sha256"] = hashlib.sha256(arrays.read_bytes()).hexdigest()
    path = root / f"{result.case.name}.json"
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(summary, indent=1, allow_nan=True))
    temporary.replace(path)
    return path


def read(path: str | Path) -> dict[str, Any]:
    """Read a summary."""
    return json.loads(Path(path).read_text())


def read_arrays(path: str | Path) -> dict[str, np.ndarray]:
    """Read the arrays that belong to a summary."""
    p = Path(path)
    with np.load(p.with_suffix(".npz")) as data:
        return {k: data[k] for k in data.files}
