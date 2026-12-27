"""Builds the release: package archives, simulation archive, source archive and checksums in ``dist``."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tomllib
from pathlib import Path

from common import RESULTS, ROOT, sha256

DIST = ROOT / "dist"
DATASET = ("results/les", "results/les_summary.parquet", "results/cross_code.csv", "data/digitized", "docs/data_dictionary.md", "LICENSE")


def tracked() -> list[str]:
    out = subprocess.run(["git", "ls-files"], cwd=ROOT, check=True, capture_output=True, text=True).stdout
    return [f for f in out.splitlines() if (ROOT / f).is_file()]


def versions() -> set[str]:
    found = {json.loads((ROOT / ".zenodo.json").read_text())["version"]}
    found |= set(re.findall(r"^version: (.+)$", (ROOT / "CITATION.cff").read_text(), re.M))
    for name in ("drywake", "ventles"):
        found.add(tomllib.loads((ROOT / "packages" / name / "pyproject.toml").read_text())["project"]["version"])
    return found


def verify_manifests() -> list[str]:
    """Artifacts whose content or inputs no longer match their manifest."""
    stale = []
    for path in sorted((RESULTS / "manifests").glob("*.manifest.json")):
        record = json.loads(path.read_text())
        for item in [{"path": record["artifact"], "sha256": record["sha256"]}, *record["inputs"]]:
            target = ROOT / item["path"]
            if not target.exists() or sha256(target) != item["sha256"]:
                stale.append(f"{path.name}: {item['path']}")
    return stale


def pack(target: Path, members: list[str], prefix: str) -> None:
    def plain(info: tarfile.TarInfo) -> tarfile.TarInfo:
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        info.mtime = 0
        return info

    with tarfile.open(target, "w:xz") as archive:
        for member in sorted(members):
            archive.add(ROOT / member, arcname=f"{prefix}/{member}", filter=plain)


def main() -> None:
    found = versions()
    if len(found) != 1:
        sys.exit(f"versions differ: {sorted(found)}")
    version = found.pop()
    stale = verify_manifests()
    if stale:
        sys.exit("results do not match their manifests:\n" + "\n".join(stale))
    shutil.rmtree(DIST, ignore_errors=True)
    DIST.mkdir()
    for name in ("drywake", "ventles"):
        subprocess.run(
            [sys.executable, "-m", "build", "--outdir", str(DIST), str(ROOT / "packages" / name)],
            check=True,
            env=os.environ | {"VENTLES_PORTABLE": "1"},
        )
    files = tracked()
    data = [f for f in files if f.startswith(DATASET)]
    pack(DIST / f"dry-campus-simulations-{version}.tar.xz", data, f"dry-campus-simulations-{version}")
    pack(DIST / f"dry-campus-{version}.tar.xz", files, f"dry-campus-{version}")
    lines = [f"{sha256(p)}  {p.name}" for p in sorted(DIST.iterdir()) if p.name != "SHA256SUMS"]
    (DIST / "SHA256SUMS").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
