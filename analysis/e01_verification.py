"""E01 to E03: order of accuracy, logarithmic law, plume similarity. Writes results/e01_e03.json and profiles."""

from __future__ import annotations

import json
import sys

import numpy as np
from ventles import Grid
from ventles.verification import bent_plume, log_law, round_plume

from common import RESULTS, ROOT, save_json

sys.path.insert(0, str(ROOT / "packages" / "ventles" / "tests"))


def orders() -> dict[str, float]:
    from test_kernel import advect, taylor_green

    out = {}
    for plane in ("xy", "xz", "yz"):
        errors = [taylor_green(n, plane)[0] for n in (16, 32, 64)]
        out[f"momentum_{plane}"] = float(np.polyfit(np.log([16, 32, 64]), -np.log(errors), 1)[0])
    errors = [advect(n) for n in (32, 64, 128)]
    out["scalar"] = float(np.polyfit(np.log([32, 64, 128]), -np.log(errors), 1)[0])
    return out


def surface_layer() -> dict[str, dict[str, float]]:
    out, curves = {}, {}
    for closure, z0 in (("amd", 0.03), ("amd", 0.1), ("amd", 0.5), ("smagorinsky", 0.1)):
        scale = 2.0 if z0 > 0.3 else 1.0  # the first cell centre has to lie above the roughness length
        grid = Grid(192.0 * scale, 96.0 * scale, 64.0 * scale, 1.5 * scale, 1.0 * scale, z_uniform_m=9.0 * scale)
        r = log_law(grid, z0, closure, turnovers=(6.0, 8.0))
        band = (r["face"] >= 3 * grid.dx_m) & (r["face"] <= 0.2 * grid.height_m)
        shear = r["shear"][band]
        k10 = int(np.argmin(np.abs(r["z"] - 10)))
        tag = f"{closure}_z0_{z0:g}"
        out[tag] = {
            "shear_mean": float(shear.mean()), "shear_min": float(shear.min()), "shear_max": float(shear.max()),
            "wind_10m_over_log_law": float(np.interp(10.0, r["z"], r["u"]) / np.interp(10.0, r["z"], r["u_log"])),
            "sigma_u_over_ustar_10m": float(np.sqrt(r["variance_u"][k10])), "sigma_w_over_ustar_10m": float(np.sqrt(r["variance_w"][k10])),
        }  # fmt: skip
        curves |= {
            f"{tag}_z": r["face"],
            f"{tag}_shear": r["shear"],
            f"{tag}_zc": r["z"],
            f"{tag}_u": r["u"],
            f"{tag}_log": r["u_log"],
        }
        print(tag, out[tag], flush=True)
    np.savez_compressed(RESULTS / "e02_profiles.npz", **curves)
    return out


def plumes() -> dict[str, dict[str, float]]:
    out, curves = {}, {}
    for closure in ("amd", "smagorinsky"):
        still, bent = round_plume(closure=closure), bent_plume(closure=closure)
        out[closure] = {k: v for k, v in still.items() if isinstance(v, float)} | {
            "bent_exponent": bent["exponent"],
            "bent_coefficient": bent["coefficient"],
        }
        if closure == "amd":
            rough = bent_plume(closure=closure, noise=0.2)
            out[closure] |= {"bent_exponent_noise": rough["exponent"], "bent_coefficient_noise": rough["coefficient"]}
        curves |= {f"still_{closure}_{k}": still[k] for k in ("z", "w_centre", "theta_centre", "fit")}
        curves |= {f"bent_{closure}_{k}": bent[k] for k in ("x", "rise", "fit")}
        print(closure, out[closure], flush=True)
    np.savez_compressed(RESULTS / "e03_profiles.npz", **curves)
    return out


def main() -> None:
    parts = {"order": orders, "surface_layer": surface_layer, "plumes": plumes}
    path = RESULTS / "e01_e03.json"
    payload = json.loads(path.read_text()) if path.exists() else {}
    for name in sys.argv[1:] or parts:
        payload[name] = parts[name]()
        save_json("e01_e03", payload)


if __name__ == "__main__":
    main()
