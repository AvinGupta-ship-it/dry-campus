"""Checks every stored record against docs/specs/schemas.json, all checksums, and the wind-temperature dependence kept by the processing."""

from __future__ import annotations

import csv
import json
import sys
from typing import Any

import pandas as pd
from jsonschema import Draft202012Validator
from scipy.stats import spearmanr

from common import LES, RAW, RESULTS, ROOT, save_json, sha256
from consequences import climate

SCHEMA = json.loads((ROOT / "docs" / "specs" / "schemas.json").read_text())["$defs"]


def check(kind: str, records: list[tuple[str, Any]], failures: list[str]) -> int:
    validator = Draft202012Validator(SCHEMA[kind])
    for name, record in records:
        failures += [f"{kind} {name}: {e.json_path} {e.message[:120]}" for e in validator.iter_errors(record)]
    return len(records)


def rows(path: str, numeric: bool = False) -> list[tuple[str, dict]]:
    if numeric:
        table = pd.read_csv(ROOT / path)
        return [(str(i), {k: str(v) if k in ("source_id", "figure", "marker", "status") else v for k, v in r.items()})
                for i, r in enumerate(json.loads(table.to_json(orient="records")))]  # fmt: skip
    with (ROOT / path).open(newline="") as handle:
        return [(str(i), r) for i, r in enumerate(csv.DictReader(handle))]


def main() -> None:
    failures: list[str] = []
    read = lambda p: json.loads(p.read_text())
    counts = {
        "source_record": check("source_record", rows("sources/SOURCE_REGISTRY.csv"), failures),
        "context_record": check("context_record", rows("sources/CYRUSONE_CONTEXT.csv"), failures),
        "benchmark_point": check("benchmark_point", rows("data/digitized/hall_waters_fig4_1.csv", True), failures),
        "condenser_point": check("condenser_point", rows("data/digitized/condenser_fig23.csv", True), failures),
        "les_result": check("les_result", [(p.stem, read(p)) for p in sorted(LES.glob("*.json"))], failures),
        "calibrated_constant": check("calibrated_constant", list(read(RESULTS / "e16.json")["posterior"].items()), failures),
        "decision": check("decision", list(read(RESULTS / "hypotheses.json").items()), failures),
        "result_manifest": check("result_manifest", [(p.name, read(p)) for p in sorted((RESULTS / "manifests").glob("*.json"))], failures),
    }
    profiles = 0
    for path in sorted(LES.glob("*.json")):
        record = read(path)
        profiles += 1
        if sha256(LES / record["profile_artifact"]) != record["profile_sha256"]:
            failures.append(f"profile of {path.stem} does not match its checksum")
    raw, sums = 0, RAW / "isd" / "checksums.json"
    if sums.exists() and any((RAW / "isd").glob("*.csv")):
        for name, digest in read(sums).items():
            raw += 1
            if sha256(RAW / "isd" / name) != digest:
                failures.append(f"raw file {name} does not match its checksum")
    dependence = {}
    for name in ("Phoenix", "Waco", "Springfield"):
        hours = climate(name)
        moved = hours[~hours.calm.astype(bool)]
        before, after = (float(spearmanr(moved.t_c, moved[c]).statistic) for c in ("wind_station", "wind_m_s"))
        dependence[name] = {"station": before, "site": after}
        if abs(before - after) > 0.02:
            failures.append(f"rank correlation of temperature and wind changed at {name}")
    save_json(
        "record_check", {"records": counts, "profiles": profiles, "raw_files": raw, "rank_correlation": dependence, "failures": failures}
    )
    print(json.dumps({"records": counts, "profiles": profiles, "raw_files": raw, "rank_correlation": dependence}, indent=1))
    if failures:
        sys.exit("\n".join(failures[:40]))


if __name__ == "__main__":
    main()
