"""Downloads hourly surface observations, 2006 to 2025, from NOAA and records checksums."""

from __future__ import annotations

import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

from common import RAW, STATIONS

API = "https://www.ncei.noaa.gov/access/services/data/v1?"
YEARS = range(2006, 2026)


def fetch(station: str, year: int, root: Path) -> Path:
    path = root / f"{station}_{year}.csv"
    if path.exists() and path.stat().st_size > 1000:
        return path
    query = urlencode(
        {
            "dataset": "global-hourly",
            "stations": station,
            "startDate": f"{year}-01-01",
            "endDate": f"{year}-12-31",
            "dataTypes": "TMP,WND,DEW,CIG",
            "format": "csv",
        }
    )
    for attempt in range(6):
        try:
            data = urlopen(API + query, timeout=600).read()
            if data.startswith(b'"STATION"') or data.startswith(b"STATION"):
                path.write_bytes(data)
                return path
        except OSError:
            pass
        time.sleep(5 * 2**attempt)
    raise RuntimeError(f"no data for {station} {year}")


def main() -> None:
    root = RAW / "isd"
    root.mkdir(parents=True, exist_ok=True)
    jobs = [(s, y) for s in STATIONS.values() for y in YEARS]
    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(lambda job: fetch(*job, root), jobs))
    record = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    (root / "checksums.json").write_text(json.dumps(record, indent=1, sort_keys=True))
    print(len(paths), "files", sum(p.stat().st_size for p in paths) // 10**6, "MB")


if __name__ == "__main__":
    main()
