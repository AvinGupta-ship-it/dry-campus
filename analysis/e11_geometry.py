"""E11 and E12: lane width, intake height, screens, wind direction, strip pitch and mounting height."""

from __future__ import annotations

import json

import numpy as np

from common import save_json
from les_table import load

NOISE = 0.03


def compare(t, name: str, reference: str) -> dict[str, float]:
    a, b = t.loc[name], t.loc[reference]
    ln = float(np.log(a.theta / b.theta))
    se = float(np.sqrt((a.se / a.theta) ** 2 + (b.se / b.theta) ** 2 + 2 * NOISE**2))
    return {"theta": float(a.theta), "reference": float(b.theta), "worst": float(a.worst), "ln_ratio": ln, "se": se,
            "resolved": bool(abs(ln) > 3 * se)}  # fmt: skip


def main() -> None:
    t = load("E11_*").set_index("name")
    payload: dict = {"geometry": {}, "pitch": {}, "mounting": {}}
    for u in ("4", "8"):
        base = f"E11_lane4.5_U{u}"
        for tag in ("lane3", "lane6", "lane12", "intake3", "intake4", "intake6", "screen1", "screen3", "dir90"):
            payload["geometry"][f"{tag}_U{u}"] = compare(t, f"E11_{tag}_U{u}", base)
        payload["geometry"][f"dir45_U{u}"] = compare(t, f"E11_dir45_U{u}", f"E11_dir0fine_U{u}")
    strips = ("2.25", "3.375", "4.5", "9")
    rows = [t.loc[f"E11_pitch{s}"] for s in strips]
    payload["pitch"] = {"strip_m": [float(s) for s in strips], "theta": [float(r.theta) for r in rows], "worst": [float(r.worst) for r in rows],
                        "ratio_4.5_to_2.25": float(rows[2].theta / rows[0].theta)}  # fmt: skip
    m = load("E12_*").set_index("name")
    for u in ("3", "6", "10"):
        ref = m.loc[f"E12_H0_U{u}"]
        for h in ("6", "12", "20"):
            r = m.loc[f"E12_H{h}_U{u}"]
            payload["mounting"][f"H{h}_U{u}"] = {
                "theta": float(r.theta), "yard": float(ref.theta), "difference_k": float(r.theta - ref.theta),
                "se_k": float(np.hypot(r.se, ref.se)), "worst": float(r.worst), "yard_worst": float(ref.worst)}  # fmt: skip
    save_json("e11_e12", payload)
    print(json.dumps(payload, indent=1))


if __name__ == "__main__":
    main()
