"""Paths and definitions shared by the analysis scripts."""

from __future__ import annotations

import hashlib
import json
import platform
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
RAW, INTERIM, PROCESSED = (ROOT / "data" / n for n in ("raw", "interim", "processed"))
RESULTS, FIGURES, TABLES = ROOT / "results", ROOT / "paper" / "figures", ROOT / "paper" / "tables"
LES = RESULTS / "les"
STATIONS = {
    "Phoenix": "72278023183",
    "Waco": "72256013959",
    "Springfield": "72439093822",
    "Dallas Fort Worth": "72259003927",
    "San Antonio": "72253012921",
    "Washington Dulles": "72403093738",
    "Chicago O'Hare": "72530094846",
    "Omaha": "72550014942",
    "Columbus": "72428014821",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_json(name: str, payload: Any, inputs: list[Path] = (), seed: int = 0) -> Path:
    """Write a result with its manifest."""
    RESULTS.mkdir(exist_ok=True)
    path = RESULTS / f"{name}.json"
    path.write_text(json.dumps(payload, indent=1))
    write_manifest(path, inputs, seed)
    return path


def write_manifest(path: Path, inputs: list[Path] = (), seed: int = 0, mode: str = "full") -> None:
    from drywake import __version__

    manifest = {
        "artifact": str(path.relative_to(ROOT)),
        "sha256": sha256(path),
        "inputs": [{"path": str(p.relative_to(ROOT)), "sha256": sha256(p)} for p in inputs],
        "code_version": __version__,
        "parameters_file": "analysis/common.py",
        "seed": seed,
        "platform": platform.platform(),
        "mode": mode,
    }
    folder = RESULTS / "manifests"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{path.name}.manifest.json").write_text(json.dumps(manifest, indent=1))
