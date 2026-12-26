"""Digitization of two published figures.

Figure 4.1 of OSTI report 491393 (measurements of Hall and Waters) and figure 23 of the UC Davis condenser study.
Marker positions come from three passes: a visual reading, listed below, and two template matches on the page image
with different thresholds and search windows. Axes are calibrated by an affine fit to grid-line intersections located
on the image. The model points drawn in figure 4.1 follow a published equation and serve as an independent check.
"""

from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from common import ROOT, save_json
from PIL import Image

OUT = ROOT / "data" / "digitized"
OFFSET = (509, 396)

# Visual readings in pixels of the 300 dpi page, relative to OFFSET. "coincident" marks symbols drawn over each other,
# whose position is taken from the visible one.
HALL_WATERS = [
    # x_over_h, z0_over_h, marker, column, row, status
    *[
        (1.2, 0.004, "circle", x, y, s)
        for x, y, s in (
            (466, 911, "ok"),
            (569, 911, "ok"),
            (665, 917, "ok"),
            (784, 923, "ok"),
            (875, 978, "ok"),
            (982, 1041, "ok"),
            (1081, 1145, "ok"),
            (1196, 1184, "coincident"),
        )
    ],
    *[
        (12.0, 0.004, "square", x, y, s)
        for x, y, s in (
            (665, 974, "coincident"),
            (874, 1059, "ok"),
            (982, 1161, "ok"),
            (1079, 1213, "ok"),
            (1185, 1444, "ok"),
        )
    ],
    *[
        (40.0, 0.004, "triangle", x, y, s)
        for x, y, s in (
            (463, 1086, "coincident"),
            (663, 1096, "coincident"),
            (782, 1088, "ok"),
            (873, 1210, "coincident"),
            (980, 1335, "ok"),
        )
    ],
    *[
        (1.2, 0.012, "plus", x, y, s)
        for x, y, s in (
            (466, 911, "ok"),
            (569, 911, "ok"),
            (665, 917, "ok"),
            (784, 942, "ok"),
            (982, 1010, "ok"),
            (1081, 1087, "ok"),
            (1187, 1216, "ok"),
        )
    ],
    *[(12.0, 0.012, "star", x, y, s) for x, y, s in ((873, 1002, "ok"), (979, 1136, "ok"))],
    *[
        (40.0, 0.012, "hash", x, y, s)
        for x, y, s in ((463, 1092, "ok"), (662, 1104, "ok"), (782, 1090, "ok"), (873, 1217, "ok"), (980, 1343, "ok"))
    ],
]
HALL_WATERS_MODEL = [
    (1.2, x, y) for x, y in ((465, 859), (569, 867), (666, 878), (784, 900), (876, 925), (982, 971), (1081, 1043))
] + [
    (12.0, x, y)
    for x, y in ((464, 964), (568, 971), (665, 983), (783, 1007), (874, 1040), (981, 1119), (1080, 1235), (1187, 1407))
]
GRID = {
    "x": {-4: (471, 458), -3: (676, 663), -2: (882, 869), -1: (1090, 1076), 0: (1297, 1282)},
    "y": {3: (380, 397), 2: (560, 573), 1: (736, 748), 0: (911, 925), -1: (1083, 1098), -2: (1257, 1272), -3: (1432, 1447)},
}


def page(pdf: Path, number: int, dpi: int, gray: bool) -> np.ndarray:
    with tempfile.TemporaryDirectory() as folder:
        command = ["pdftoppm", "-f", str(number), "-l", str(number), "-r", str(dpi), "-png", str(pdf), f"{folder}/p"]
        subprocess.run(command[:-2] + (["-gray"] if gray else []) + command[-2:], check=True)
        return np.asarray(Image.open(next(Path(folder).glob("p*.png"))).convert("L" if gray else "RGB")).astype(float)


def intersections(dark: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Refine grid-line intersections by the centroid of dark pixels across each line near its expected position."""
    pixels, values = [], []
    left, right, top, bottom = 262, 1494, 388, 1613
    for ey, (yl, yr) in GRID["y"].items():
        for ex, (xt, xb) in GRID["x"].items():
            x = xt + (xb - xt) * ((yl + yr) / 2 - top) / (bottom - top)
            y = yl + (yr - yl) * (x - left) / (right - left)
            columns = [c for c in (*range(int(x) - 26, int(x) - 9), *range(int(x) + 10, int(x) + 27))]
            rows = [r for r in (*range(int(y) - 26, int(y) - 9), *range(int(y) + 10, int(y) + 27))]
            band_y = dark[int(y) - 6 : int(y) + 7, columns].sum(axis=1)
            band_x = dark[rows][:, int(x) - 6 : int(x) + 7].sum(axis=0)
            if band_y.max() < 0.7 * len(columns) or band_x.max() < 0.7 * len(rows):
                continue
            pixels.append(
                (
                    np.average(np.arange(-6, 7), weights=band_x) + int(x),
                    np.average(np.arange(-6, 7), weights=band_y) + int(y),
                )
            )
            values.append((ex, ey))
    return np.array(pixels), np.array(values, dtype=float)


def template(kind: str) -> np.ndarray:
    r = np.hypot(*np.mgrid[-14:15, -14:15])
    y, x = np.mgrid[-14:15, -14:15]
    shapes = {
        "circle": np.abs(r - 10.5) < 1.6,
        "square": np.abs(np.maximum(abs(x), abs(y)) - 10.0) < 1.6,
        "triangle": (np.abs(y - 8) < 1.6) & (abs(x) < 10) | (np.abs(abs(x) * 1.7 + (-y) * 1.0 - 9) < 2.2) & (y < 9),
        "plus": (abs(x) < 1.6) & (abs(y) < 11) | (abs(y) < 1.6) & (abs(x) < 11),
        "star": r < 6,
        "hash": (np.abs(abs(x + 0.35 * y) - 4) < 1.4) & (abs(y) < 11) | (np.abs(abs(y) - 4) < 1.2) & (abs(x) < 9),
    }
    t = shapes[kind].astype(float)
    return t - t.mean()


def match(dark: np.ndarray, kind: str, x: int, y: int, reach: int) -> tuple[float, float]:
    """Position of best correlation within ``reach`` pixels of a reading."""
    t = template(kind)
    score = np.array(
        [
            [(dark[y + dy - 14 : y + dy + 15, x + dx - 14 : x + dx + 15] * t).sum() for dx in range(-reach, reach + 1)]
            for dy in range(-reach, reach + 1)
        ]
    )
    weight = np.clip(score - 0.9 * score.max(), 0, None)
    grid_y, grid_x = np.mgrid[-reach : reach + 1, -reach : reach + 1]
    return x + float((weight * grid_x).sum() / weight.sum()), y + float((weight * grid_y).sum() / weight.sum())


def published_response(f: np.ndarray, x_over_h: float) -> np.ndarray:
    return np.exp(-6 * f**0.4) / (0.037 + 0.03 * x_over_h**2 + f**2 * x_over_h**4) ** (1 / 3)


def hall_waters(pdf: Path) -> dict[str, float]:
    image = page(pdf, 24, 300, True)[OFFSET[1] : OFFSET[1] + 2079, OFFSET[0] : OFFSET[0] + 1655]
    masks = [(image < level).astype(float) for level in (110, 170)]
    pixels, values = intersections(masks[1])
    design = np.c_[pixels, np.ones(len(pixels))]
    affine, *_ = np.linalg.lstsq(design, values, rcond=None)
    residual = design @ affine - values
    rows = []
    for x_h, z0_h, kind, x, y, status in HALL_WATERS:
        passes = [(float(x), float(y)), match(masks[0], kind, x, y, 4), match(masks[1], kind, x, y, 6)]
        if status == "coincident":
            passes = passes[:1] * 3
        logs = np.array([np.array([*p, 1.0]) @ affine for p in passes])
        spread = logs[:, 1].std(ddof=1)
        floor = 0.06 if status == "coincident" else 0.02
        rows.append(
            {
                "source_id": "S02",
                "figure": "4.1",
                "x_over_h": x_h,
                "z0_over_h": z0_h,
                "marker": kind,
                "status": status,
                **{f"px{i}": round(p[0], 2) for i, p in enumerate(passes)},
                **{f"py{i}": round(p[1], 2) for i, p in enumerate(passes)},
                "f_star": 10 ** np.median(logs[:, 0]),
                "c_star": 10 ** np.median(logs[:, 1]),
                "u_ln_c": float(np.log(10) * np.hypot(spread, np.hypot(floor, residual[:, 1].std()))),
            }
        )
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "hall_waters_fig4_1.csv", index=False, float_format="%.5g")
    check = []
    for x_h, x, y in HALL_WATERS_MODEL:
        lf, lc = np.array([x, y, 1.0]) @ affine
        check.append(lc - np.log10(published_response(10**lf, x_h)))
    return {
        "grid_points": len(pixels),
        "axis_rms_decades": float(np.sqrt((residual**2).mean())),
        "model_check_bias_decades": float(np.mean(check)),
        "model_check_rms_decades": float(np.sqrt(np.mean(np.square(check)))),
        "points": len(table),
    }


def condenser(pdf: Path) -> dict[str, float]:
    """Markers of figure 23 are separated by colour; positions are centroids of their widest rows."""
    image = page(pdf, 39, 300, False)
    colours = {"N": (0, 0, 128), "W": (255, 0, 255), "SW": (0, 128, 0), "S": (255, 0, 0)}
    s = 300 / 200
    x0, x15, y0, y30 = (396.5 + 150) * s, (1047.0 + 150) * s, (853.5 + 900) * s, (363.5 + 900) * s
    expected = (0.2, 2.8, 4.9, 8.9, 14.6)
    rows = []
    for name, colour in colours.items():
        mask = np.abs(image - np.array(colour)).max(axis=2) < 70
        for category, mph in zip(("calm", "mild", "moderate", "strong", "extreme"), expected, strict=True):
            centre = x0 + mph / 15 * (x15 - x0)
            columns = slice(int(centre) - 12, int(centre) + 13)
            window = mask[int(y30) : int(y0) + 1, columns]
            heights = []
            for need in (8, 11, 14):
                full = np.flatnonzero(window.sum(axis=1) >= need)
                if len(full):
                    heights.append(30 * (y0 - (int(y30) + full.mean())) / (y0 - y30))
            rows.append(
                {
                    "source_id": "S05",
                    "figure": "23",
                    "direction": name,
                    "category": category,
                    "wind_10m_m_s": mph * 0.44704,
                    "reentrainment_percent": float(np.median(heights)) if heights else np.nan,
                    "u_percent": float(max(0.2, np.std(heights))) if heights else np.nan,
                }
            )
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "condenser_fig23.csv", index=False, float_format="%.4g")
    return {"points": int(table.reentrainment_percent.notna().sum())}


def main(folder: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    root = Path(folder)
    report = {"hall_waters": hall_waters(root / "hgsys.pdf"), "condenser": condenser(root / "ucdavis_acc.pdf")}
    save_json("digitization", report)
    print(report)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "data" / "raw" / "literature"))
