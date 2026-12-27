"""Runs the Python and command-line examples of the guides. The climate example needs the downloaded station files."""

from __future__ import annotations

import re
import shlex
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    for path in [ROOT / "README.md", *sorted((ROOT / "docs" / "guides").glob("*.md"))]:
        text = path.read_text()
        for block in re.findall(r"```python\n(.*?)```", text, re.S):
            if "data/raw/isd" in block and not any((ROOT / "data/raw/isd").glob("*.csv")):
                print("skipped", path.name)
                continue
            exec(compile(block, str(path), "exec"), {"__name__": "example"})
            print("ran", path.name)
        for line in re.findall(r"^\$? ?(drywake [a-z-]+ .*)$", text, re.M):
            subprocess.run(shlex.split(line), check=True, cwd=ROOT)


if __name__ == "__main__":
    main()
