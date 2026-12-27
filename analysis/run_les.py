"""Runs pending simulations. Any number of copies may run at once; finished cases are skipped."""

from __future__ import annotations

import argparse
import os
import re
import time
from pathlib import Path

import ventles
from ventles.io import write

import campaigns
from common import LES


def alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    return True


def claim(path: Path) -> bool:
    """Take a case unless a live process holds it."""
    if path.exists():
        text = path.read_text()
        if text and alive(int(text)):
            return False
        path.unlink(missing_ok=True)
    try:
        handle = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    os.write(handle, str(os.getpid()).encode())
    os.close(handle)
    return True


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--match", default=".*", help="regular expression on case names")
    parser.add_argument("--limit-s", type=float, default=1e9, help="stop starting new cases after this time")
    options = parser.parse_args()
    LES.mkdir(parents=True, exist_ok=True)
    begin = time.time()
    for case in campaigns.all_cases():
        if not re.search(options.match, case.name) or (LES / f"{case.name}.json").exists():
            continue
        if time.time() - begin > options.limit_s:
            break
        lock = LES / f"{case.name}.lock"
        if not claim(lock):
            continue
        try:
            result = ventles.run(case)
            write(result, LES)
            d = result.diagnostics
            print(
                case.name,
                result.intake_mean_k.round(2),
                result.intake_worst_k.round(2),
                result.intake_error_k.round(2),
                "closure",
                round(result.heat_closure, 3),
                "wind",
                round(result.wind_10m_m_s, 2),
                "seconds",
                round(d["wall_seconds"]),
                flush=True,
            )
        except ventles.VentlesError as error:
            (LES / f"{case.name}.failed").write_text(str(error))
            print(case.name, "failed:", error, flush=True)
        finally:
            lock.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
