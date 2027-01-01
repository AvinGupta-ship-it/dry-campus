"""All figures of the manuscript and supplement, from result files. Figures whose inputs are missing are skipped."""

from __future__ import annotations

import json
import sys
from collections.abc import Callable
from itertools import pairwise

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

from common import FIGURES, LES, RESULTS, ROOT, STATIONS
from les_table import load

INK, MUTED, GRID = "#191919", "#666666", "#dddddd"
BLUE, ORANGE, AQUA, MAGENTA, GREEN = "#257de0", "#f47230", "#00b894", "#ee7fac", "#008a17"
RAMP = ("#84b9f3", "#6aabf1", "#519ced", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
SINGLE, DOUBLE = 3.5, 7.2
mpl.rcParams.update(
    {
        "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 7.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.8, "axes.linewidth": 0.6, "axes.edgecolor": MUTED,
        "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
        "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
        "legend.frameon": False, "lines.linewidth": 1.5, "lines.markersize": 4, "pdf.fonttype": 42, "svg.fonttype": "none",
        "figure.constrained_layout.use": True, "savefig.dpi": 300,
    }
)  # fmt: skip


def read(name: str) -> dict:
    return json.loads((RESULTS / f"{name}.json").read_text())


def save(fig: plt.Figure, name: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    for kind in ("pdf", "svg"):
        fig.savefig(FIGURES / f"{name}.{kind}")
    fig.savefig(FIGURES / f"{name}.png", dpi=170)
    plt.close(fig)


def panel(ax: plt.Axes, letter: str, title: str = "") -> None:
    ax.set_title(f"{letter}  {title}" if title else letter, loc="left", fontweight="bold" if not title else "normal", color=INK)


def fig1() -> None:
    fig, ax = plt.subplots(figsize=(DOUBLE, 2.5))
    ax.set(xlim=(-3, 121), ylim=(-5, 40))
    ax.axis("off")
    ax.grid(False)
    ax.plot([-3, 121], [0, 0], color=MUTED, lw=1)

    def arrow(a: tuple[float, float], b: tuple[float, float], color: str, bend: float = 0.0, lw: float = 1.3) -> None:
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=7, lw=lw, color=color, connectionstyle=f"arc3,rad={bend}"))

    for i in range(5):
        x = 20 + 9 * i
        ax.add_patch(Rectangle((x, 2.6), 4.2, 2.2, facecolor="#c9c9c9", edgecolor=MUTED, lw=0.5))
        arrow((x + 2.1, 5.2), (x + 4.4 + 0.5 * i, 13.5 + 0.8 * i), ORANGE)
        if i < 4:
            arrow((x + 6.6, 10.5), (x + 6.6, 3.0), BLUE)
    for z, length in ((6, 7), (13, 10), (22, 13), (31, 14)):
        arrow((-2, z), (-2 + length, z), INK, lw=1.0)
    arrow((8, 1.3), (19, 1.3), BLUE)
    ax.add_patch(Rectangle((88, 0), 16, 12, facecolor="#ececec", edgecolor=MUTED, lw=0.6))
    ax.add_patch(Rectangle((90, 12), 12, 1.8, facecolor="#c9c9c9", edgecolor=MUTED, lw=0.5))
    s = np.linspace(0, 1, 60)
    x = 42 + 78 * s
    middle, half = 14 + 19 * s**0.75, 5 + 6 * s
    ax.fill_between(x, middle - half, middle + half, color=ORANGE, alpha=0.13, lw=0)
    ax.plot(x, middle, color=ORANGE, lw=1.0, ls=(0, (4, 3)))
    arrow((82, 21), (89, 14.6), ORANGE, 0.25, lw=1.0)
    label = {"fontsize": 7, "color": INK}
    ax.text(-2, 34, "wind $U$", **label)
    ax.text(-3, -4.4, "supply along the layer", **label)
    ax.text(40.5, 17.8, "discharge $w_0$, warmer by $\\Delta T_0$", ha="right", **label)
    ax.text(66.5, 6.0, "downdraft through lanes", ha="left", **label)
    ax.annotate("", (56.5, 6.6), (66.0, 6.8), arrowprops={"arrowstyle": "-", "lw": 0.5, "color": MUTED})
    ax.text(72, 36.5, "buoyant plume, velocity $u_B$", ha="center", **label)
    ax.text(63.5, 12.6, "part of the plume caught\nin the building wake", ha="left", va="center", **label)
    ax.annotate("", xy=(20, 7.6), xytext=(65, 7.6), arrowprops={"arrowstyle": "<->", "lw": 0.0, "color": MUTED})
    ax.text(40.2, -4.4, "array length $L$", ha="center", **label)
    ax.annotate("", (20, -1.4), (60.4, -1.4), arrowprops={"arrowstyle": "<->", "lw": 0.6, "color": MUTED})
    ax.text(96, 5.5, "next\nbuilding", ha="center", va="center", **label)
    save(fig, "fig1_mechanism")


def fig2() -> None:
    sim, obs, summary = pd.read_csv(RESULTS / "e04_simulated.csv"), pd.read_csv(ROOT / "data/digitized/hall_waters_fig4_1.csv"), read("e04")
    from drywake.wake import response

    fig, axes = plt.subplots(1, 4, figsize=(DOUBLE, 2.45), width_ratios=(1, 1, 1, 1))
    grid = np.geomspace(6e-5, 0.6, 200)
    for ax, x, letter in zip(axes, (1.2, 12.0, 40.0), "abc", strict=False):
        for z0, marker, name in ((0.004, "o", "smooth"), (0.012, "s", "rough")):
            o = obs[(obs.x_over_h == x) & (obs.z0_over_h == z0)]
            ax.errorbar(o.f_star, o.c_star, yerr=[o.c_star * (1 - np.exp(-1.96 * o.u_ln_c)), o.c_star * (np.exp(1.96 * o.u_ln_c) - 1)],
                        fmt=marker, color=INK, mfc="white", ms=4, lw=0.8, label=f"measured, {name} ground")  # fmt: skip
            s = sim[(sim.series == name) & (sim.x_over_h == x)].sort_values("f_star")
            s = s[s.c_star > 3e-4]
            ax.plot(s.f_star, s.c_star, color=BLUE if z0 < 0.01 else ORANGE, marker=marker, ms=3, label=f"simulated, {name} ground")
        ax.plot(grid, response(grid, x), color=MUTED, lw=1, ls="--", label="published fit")
        ax.set(xscale="log", yscale="log", xlabel="$F_{**}$", ylim=(5e-4, 5))
        panel(ax, letter, f"$x/H$ = {x:g}")
    axes[0].set_ylabel("$\\theta\\,\\rho c_p U R^2/Q_r$")
    ax = axes[3]
    for x, marker in ((1.2, "o"),):
        o = obs[(obs.x_over_h == x) & (obs.z0_over_h == 0.004)]
        r = (np.pi * o.f_star) ** (1 / 3)
        ax.plot(r, r * o.c_star, marker, color=INK, mfc="white")
        s = sim[(sim.series == "smooth") & (sim.x_over_h == x)].sort_values("f_star")
        q = (np.pi * s.f_star) ** (1 / 3)
        ax.plot(q, q * s.c_star, color=BLUE, marker=marker, ms=3)
    lam = summary["worst_ratio"]
    ax.axvspan(*lam["measured_bracket_x1.2"], color="#ececec", lw=0)
    ax.set(xlabel="$\\Lambda = u_B/U$", ylabel="$\\Lambda\\,\\theta\\,\\rho c_p U R^2/Q_r$")
    panel(ax, "d", "$x/H$ = 1.2, fixed heat")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3)
    save(fig, "fig2_wind_tunnel")


def fig3() -> None:
    e, t = read("e08"), load("E08_*")
    base = t[t.name.str.match(r"E08_q") & t.buoyancy]
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.6))
    ax = axes[0]
    for color, (q, g) in zip(RAMP, base.groupby("q"), strict=False):
        g = g.sort_values("wind")
        ax.plot(g.wind, g.theta, color=color, marker="o", ms=3)
        c = e["series"]["base"][str(q)]
        ax.plot(c["wind"], c["rise"], "v", color=color, mec="white", mew=0.5, ms=6)
        ax.text(g.wind.iloc[-1] * 1.06, g.theta.iloc[-1], f"{q / 1e3:g}", va="center", fontsize=6.5)
    ax.text(15, base.theta.max() * 1.02, "kW m$^{-2}$", fontsize=6.5, ha="center", va="bottom")
    ax.set(xscale="log", xlabel="wind speed $U$ (m s$^{-1}$)", ylabel="mean intake rise $\\bar\\theta$ (K)", xlim=(0.9, 19))
    ax.set_xticks([1, 2, 5, 10], ["1", "2", "5", "10"])
    ax.minorticks_off()
    ax.set_ylim(0, None)
    panel(ax, "a")
    ax = axes[1]
    for color, (_, g) in zip(RAMP, base.groupby("q"), strict=False):
        g = g.sort_values("ratio")
        theta_b = g.q / 1107 * g.along / (g.intake * g.u_b)
        ax.plot(g.ratio, g.theta / theta_b, color=color, marker="o", ms=3)
    ax.set(xscale="log", xlabel="$\\Lambda = u_B/U$", ylabel="$\\bar\\theta/\\theta_B$", ylim=(0, None))
    ax.set_xticks([0.2, 0.5, 1, 2], ["0.2", "0.5", "1", "2"])
    ax.minorticks_off()
    panel(ax, "b")
    ax = axes[2]
    styles = {"base": (BLUE, "o", "$\\Delta T_0$ = 12 K"), "air_rise_8": (ORANGE, "s", "8 K"), "air_rise_16": (AQUA, "D", "16 K"),
              "lane_9": (INK, "^", "12 K, wide lanes")}  # fmt: skip
    for name, (color, marker, label) in styles.items():
        s = e["series"].get(name)
        if not s:
            continue
        q = sorted(float(k) for k in s if k not in ("local_n", "overall"))
        fr = [np.sqrt(s[str(a)]["froude"] * s[str(b)]["froude"]) for a, b in pairwise(q)]
        ax.plot(fr, list(s["local_n"].values()), color=color, marker=marker, ms=4, lw=1, label=label)
    for p in e["tests"]["H1c_momentum"]:
        ax.errorbar(p["froude"], p["n"], yerr=1.96 * p["se"], fmt="x", color=INK, ms=5, lw=0.8)
    for level, name in ((4 / 3, "side supply"), (2 / 3, "buoyancy"), (0, "momentum")):
        ax.axhline(level, color=MUTED, lw=0.8, ls=":")
        ax.text(0.99, level + 0.02, name, transform=ax.get_yaxis_transform(), ha="right", fontsize=6.5, color=MUTED)
    ax.set(
        xscale="log", xlabel="array Froude number $\\mathrm{Fr}_a$", ylabel="local exponent of $\\theta_{\\max}$ in $q$", ylim=(-0.95, 1.5)
    )
    ax.set_xticks([0.2, 0.5, 1, 2, 5], ["0.2", "0.5", "1", "2", "5"])
    ax.minorticks_off()
    ax.legend(loc="lower left", fontsize=6.2)
    panel(ax, "c")
    save(fig, "fig3_worst_wind")


def fig4() -> None:
    from dataclasses import replace

    from drywake.intake import default_closure, mean_rise

    from consequences import compound

    e, t = read("e09"), load("E09_*")
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.6), width_ratios=(1.15, 1))
    ax = axes[0]
    lengths = np.linspace(18, 220, 60)
    closure = default_closure()
    for color, marker, u in ((BLUE, "o", 4), (ORANGE, "s", 7), (AQUA, "D", 10)):
        s = e["series"][f"L_q20_U{u}"]
        ax.plot(s["length"], s["rise"], marker, color=color, label=f"{u} m s$^{{-1}}$")
        ax.plot(lengths, [float(mean_rise(compound(20e3, x), u, closure)) for x in lengths], color=color, lw=1.2)
    ax.plot(lengths, 8.7 * np.maximum((lengths - 38.9) / 26.8, -1) + 9.0, color=MUTED, ls="--", lw=1)
    ax.text(128, 31.5, "published line,\n10 m s$^{-1}$", fontsize=6.5, color=MUTED)
    ax.set(xlabel="array length $L$ (m)", ylabel="mean intake rise $\\bar\\theta$ (K)", ylim=(0, 38), xlim=(0, 225))
    ax.legend(title="20 kW m$^{-2}$, wind", loc="lower right")
    panel(ax, "a")
    ax = axes[1]
    for color, name in ((RAMP[0], "E09_L63_q20_U7"), (RAMP[3], "E09_L99_q20_U7"), (RAMP[6], "E09_L198_q20_U7")):
        path = LES / f"{name}.npz"
        if not path.exists():
            continue
        d, row = np.load(path), t[t.name == name].iloc[0]
        case = json.loads(path.with_suffix(".json").read_text())["case"]
        a = case["arrays"][0]
        start = a["x_m"] - row.length / 2
        mask = np.where(d["intake_mask"] > 0, d["theta_xy_intake"], np.nan)
        n = round(row.length / 9.0)
        rows = [np.nanmean(mask[:, (d["x"] >= start + 9 * i) & (d["x"] < start + 9 * (i + 1))]) for i in range(n)]
        ax.plot(9 * (np.arange(n) + 0.25), rows, "o", color=color, ms=3, label=f"$L$ = {row.length:g} m")
        from drywake.intake import profile

        curve = profile(compound(20e3, row.length), 7.0, replace(closure))
        ax.plot((np.arange(len(curve)) + 0.5) / len(curve) * row.length, curve, color=color, lw=1.2)
    ax.set(xlabel="distance from upwind edge (m)", ylabel="section-mean rise (K)", ylim=(0, None))
    ax.legend(loc="lower right")
    panel(ax, "b", "7 m s$^{-1}$")
    save(fig, "fig4_length")


def fig5() -> None:
    t, e = pd.read_csv(RESULTS / "e13_receptors.csv"), read("e13_e14")
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.5))
    ax = axes[0]
    for color, marker, (u, g) in zip((BLUE, ORANGE, AQUA, INK), "osD^", t[(t.z < 3) & (t.x_over_block == 4)].groupby("wind"), strict=False):
        g = g.sort_values("q")
        ax.errorbar(g.q / 1e3, g.theta, yerr=1.96 * g.se, color=color, marker=marker, ms=4, lw=1.3, label=f"{u:g} m s$^{{-1}}$")
    ax.set(
        xscale="log", xlabel="heat density of the upwind block (kW m$^{-2}$)", ylabel="rise at 2 m height, $x/H_b$ = 4 (K)", ylim=(0, None)
    )
    ax.set_xticks([4, 8, 16, 32], ["4", "8", "16", "32"])
    ax.minorticks_off()
    ax.legend()
    panel(ax, "a")
    ax = axes[1]
    d = pd.DataFrame(e["elasticity"])
    d = d[(d.z < 3) & (d.theta > 0.05)]
    for color, marker, x in ((BLUE, "o", 2.0), (ORANGE, "s", 4.0), (AQUA, "D", 15.0)):
        g = d[d.x_over_block == x].sort_values("f_star")
        ax.errorbar(g.f_star, g.elasticity, yerr=1.96 * g.se, fmt=marker, color=color, ms=4, lw=0.7, label=f"$x/H_b$ = {x:g}")
    m = read("e04")["worst_ratio"].get("measured_elasticity_x1.2", {})
    ax.plot([float(k) for k in m], list(m.values()), color=INK, lw=1, marker="v", mfc="white", ms=4, label="wind tunnel, $x/H$ = 1.2")
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axhline(1, color=MUTED, lw=0.8, ls=":")
    ax.set(xscale="log", xlabel="$F_{**}$", ylabel="elasticity of rise to heat", ylim=(-2.9, 1.6))
    ax.legend(fontsize=6.2, loc="lower left")
    panel(ax, "b")
    ax = axes[2]
    runs = [r for r in e["superposition_ground_constants"]["runs"] if "extra" in r and r["layout"].startswith("line")]
    for color, marker, rule, size, fill in ((ORANGE, "s", "linear", 6.5, "white"), (BLUE, "o", "pooled", 3.5, BLUE)):
        x = np.concatenate([np.array(r["extra"])[1:] for r in runs])
        y = np.concatenate([np.array(r[rule])[1:] for r in runs])
        ax.plot(x, y, marker, color=color, ms=size, mfc=fill, mew=1, label="pooled buoyancy" if rule == "pooled" else "linear sum")
    top = max(ax.get_xlim()[1], ax.get_ylim()[1])
    low = min(ax.get_xlim()[0], ax.get_ylim()[0])
    ax.plot([low, top], [low, top], color=MUTED, lw=0.8)
    ax.set(xlabel="simulated added rise (K)", ylabel="predicted added rise (K)")
    ax.legend()
    panel(ax, "c")
    save(fig, "fig5_downwind")


def fig6() -> None:
    e = read("e15")["traverses"]
    fig, axes = plt.subplots(1, len(e), figsize=(DOUBLE, 2.5), sharey=True)
    order = ["published_passive_k", "passive", "neutral", "fragmented", "full", "published_lofted_k"]
    names = {"published_passive_k": "fit, no lift-off", "passive": "simulated, no buoyancy", "neutral": "neutral air",
             "fragmented": "many small sources", "full": "convective air", "published_lofted_k": "fit, with lift-off"}  # fmt: skip
    for ax, letter, s in zip(axes, "abc", e.values(), strict=True):
        values = [s.get(k, s["simulated_k"].get(k)) for k in order]
        shown = [max(v, 1.2e-4) if v is not None else np.nan for v in values]
        colors = [MUTED if k.startswith("published") else BLUE for k in order]
        ax.hlines(range(len(order)), 5e-5, shown, color=colors, lw=1)
        ax.scatter(shown, range(len(order)), color=colors, s=22, zorder=3)
        for i, v in enumerate(values):
            if v is not None and v < 1.2e-4:
                ax.text(1.6e-4, i, "< 0.0001", fontsize=6.2, va="center", color=MUTED)
        ax.axvline(s["observed_k"], color=ORANGE, lw=1.5)
        ax.set(xscale="log", xlim=(5e-5, 250), xlabel="rise downwind (K)")
        ax.set_yticks(range(len(order)), [names[k] for k in order])
        ax.grid(axis="y", visible=False)
        panel(ax, letter, s["site"])
    axes[0].text(e["a"]["observed_k"] * 1.4, 1.5, "measured", color=INK, fontsize=6.5, va="center")
    save(fig, "fig6_field")


def fig7() -> None:
    e = read("e16")["evaluation"]
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.6), width_ratios=(1, 1.05, 1.05))
    ax = axes[0]
    p = e["pairs"]
    o, m = np.array(p["observed"]), np.array(p["predicted"])
    ax.errorbar(o, m, yerr=[np.maximum(m - p["low"], 0), np.maximum(np.array(p["high"]) - m, 0)], fmt="o", color=BLUE, ms=4, lw=0.8)
    top = max(o.max(), m.max()) * 1.35
    ax.plot([0, top], [0, top], color=MUTED, lw=0.8)
    ax.set(
        xlabel="simulated $\\bar\\theta$, held-out runs (K)", ylabel="predicted $\\bar\\theta$ (K)", xlim=(0, o.max() * 1.1), ylim=(0, top)
    )
    panel(ax, "a")

    def bars(ax: plt.Axes, items: dict[str, float], reference: str) -> None:
        names = list(items)
        ax.barh(range(len(names)), list(items.values()), height=0.62, color=[BLUE if n == reference else "#b6b6b6" for n in names])
        for i, v in enumerate(items.values()):
            ax.text(v, i, f" {v:.1f}", va="center", fontsize=6.5)
        ax.set_yticks(range(len(names)), names)
        ax.invert_yaxis()
        ax.grid(axis="y", visible=False)
        ax.set_xlim(0, max(items.values()) * 1.18)

    base = {k: v["rmse_k"] for k, v in e["baselines"].items() if not k.startswith("B1 allowance") or "5 K" in k}
    bars(
        axes[1],
        {"intake-layer model": e["model"]["rmse_k"], **{k.split(" ", 1)[1] if k[0] == "B" else k: v for k, v in base.items()}},
        "intake-layer model",
    )
    axes[1].set_xlabel("error on held-out runs (K)")
    panel(axes[1], "b")
    bars(axes[2], {"full model": e["model"]["rmse_k"], **{k: v["rmse_k"] for k, v in e["ablation"].items()}}, "full model")
    axes[2].set_xlabel("error on held-out runs (K)")
    panel(axes[2], "c")
    save(fig, "fig7_prediction")


def fig8() -> None:
    from consequences import climate

    e = read("e17")["climates"]
    fig, axes = plt.subplots(3, 3, figsize=(DOUBLE, 5.0), sharex=True, sharey=True)
    cmap = mpl.colors.LinearSegmentedColormap.from_list("b", ["#ffffff", "#cce3fd", "#6aabf1", "#1757ac"])
    for ax, name in zip(axes.flat, STATIONS, strict=True):
        h = climate(name)
        ax.hist2d(
            h.wind_m_s,
            h.t_c,
            bins=[np.arange(0, 14.5, 0.75), np.arange(-20, 50, 2)],
            cmap=cmap,
            norm=mpl.colors.PowerNorm(0.5),
            rasterized=True,
        )
        hot = h[h.t_c >= h.t_c.quantile(0.996)]
        ax.plot(hot.wind_m_s, hot.t_c, ".", color=ORANGE, ms=1.6, alpha=0.5, rasterized=True)
        ten, twenty = e[f"{name}_q10"], e[f"{name}_q20"]
        ax.axvspan(*sorted((ten["worst_wind_m_s"], twenty["worst_wind_m_s"])), color=INK, alpha=0.18, lw=0)
        ax.text(13.6, -16.5, f"$\\Omega$ = {twenty['omega']:.2f} ({twenty['low']:.2f} to {twenty['high']:.2f})", ha="right", fontsize=6.5)
        ax.set_title(name, loc="left")
        ax.grid(False)
    for ax in axes[-1]:
        ax.set_xlabel("wind speed (m s$^{-1}$)")
    for ax in axes[:, 0]:
        ax.set_ylabel("temperature (°C)")
    save(fig, "fig8_climate")


def fig9() -> None:
    e = read("e18")
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.3), width_ratios=(1.25, 1))
    ax = axes[0]
    rng = np.random.default_rng(1)
    for i, (key, c) in enumerate(e["cases"].items()):
        y = np.array(c["samples"]["loss_t996"]) * 100
        ax.plot(y, i + 0.22 + 0.16 * rng.uniform(-1, 1, len(y)), ".", color=RAMP[1], ms=2.2, alpha=0.6)
        q = c["loss_t996"]
        ax.plot([100 * q["p5"], 100 * q["p95"]], [i - 0.12] * 2, color=BLUE, lw=1.3)
        ax.plot([100 * q["p25"], 100 * q["p75"]], [i - 0.12] * 2, color=BLUE, lw=4)
        ax.plot(100 * q["median"], i - 0.12, "o", color="white", mec=BLUE, ms=5)
        for a, v in e["loss_for_fixed_rise"][key].items():
            if a in ("2", "5"):
                ax.plot([100 * v] * 2, [i - 0.38, i - 0.26], color=MUTED, lw=1)
                ax.text(100 * v, i - 0.44, f"{a} K", ha="center", va="top", fontsize=6, color=MUTED)
    ax.axvline(2, color=MUTED, ls=":", lw=0.8)
    ax.set_yticks(range(len(e["cases"])), [f"{k}  {c['climate']}\n{c['site_mw']:.0f} MW" for k, c in e["cases"].items()])
    ax.set(xlabel="IT power lost in the hottest 0.4% of hours (%)", ylim=(-0.75, 2.55), xlim=(0, None))
    ax.grid(axis="y", visible=False)
    panel(ax, "a")
    ax = axes[1]
    for color, marker, (key, c) in zip((BLUE, ORANGE, AQUA), "osD", e["cases"].items(), strict=True):
        ax.plot(c["samples"]["rise"], np.array(c["samples"]["loss_t996"]) * 100, marker, color=color, ms=2.5, alpha=0.6, lw=0, label=key)
    ax.set(xlabel="median intake rise in the same hours (K)", ylabel="IT power lost (%)", xlim=(0, 95), ylim=(0, None))
    ax.legend(markerscale=1.8)
    panel(ax, "b")
    save(fig, "fig9_capacity")


def fig10() -> None:
    e = read("e19")
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 3.0), width_ratios=(1, 1.1))
    ax = axes[0]
    names = list(STATIONS)
    y = np.arange(len(names))
    for color, marker, key, label in ((INK, "o", None, "none"), (BLUE, "s", "q5", "5"), (ORANGE, "D", "q20", "20")):
        v = [e["leverage"][f"{n}_40"]["hours_without_rise"] if key is None else e["hours"][f"{n}_40_{key}"]["hours"] for n in names]
        ax.plot(np.maximum(v, 5), y, marker, color=color, ms=4.5, label=label)
    ax.set(xscale="log", xlabel="hours per year above 34 °C at the intake", xlim=(5, 9000))
    ax.set_yticks(y, names)
    ax.invert_yaxis()
    ax.legend(title="heat density (kW m$^{-2}$)", loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=3)
    ax.grid(axis="y", visible=False)
    panel(ax, "a", "40 °C coolant supply")
    ax = axes[1]
    allowed = (0, 1, 10, 100)
    table = np.full((len(names), 3 * len(allowed)), np.nan)
    text = []
    for i, n in enumerate(names):
        for j, s in enumerate((35, 40, 45)):
            for k, a in enumerate(allowed):
                r = e["density_limit"][f"{n}_{s}_a{a}"]
                q = r["q_max"]
                value = 0.0 if not r["feasible"] else 40.0 if q is None else q / 1e3
                table[i, 4 * j + k] = value
                text.append((i, 4 * j + k, "–" if not r["feasible"] else ">40" if q is None else f"{q / 1e3:.0f}"))
    cmap = mpl.colors.LinearSegmentedColormap.from_list("b", ["#ffffff", "#b6d5f8", "#338ced"])
    ax.imshow(table, cmap=cmap, aspect="auto", vmin=0, vmax=40)
    for i, j, s in text:
        ax.text(j, i, s, ha="center", va="center", fontsize=6.3)
    for x in (3.5, 7.5):
        ax.axvline(x, color="white", lw=3)
    ax.set_xticks(range(12), [str(a) for a in allowed] * 3)
    ax.set_yticks(y, [])
    ax.set_xlabel("allowed hours per year above the limit")
    for j, s in enumerate((35, 40, 45)):
        ax.text(4 * j + 1.5, -0.75, f"{s} °C supply", ha="center", fontsize=6.8)
    ax.grid(False)
    ax.set_title("b  largest heat density (kW m$^{-2}$)", loc="left", pad=16)
    save(fig, "fig10_chiller_free")


def fig11() -> None:
    runs = {r["name"]: r for r in read("e13_e14")["superposition_ground_constants"]["runs"]}
    e = pd.DataFrame(read("e21")["map"])
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.5), width_ratios=(1, 1.15))
    ax = axes[0]
    for color, marker, u in ((BLUE, "o", 4), (ORANGE, "s", 8)):
        spacing = (2, 6, 12)
        pair = [np.mean(runs[f"E14_line2_S{s}_q15_U{u}"]["rise"]) for s in spacing]
        ax.plot(spacing, pair, color=color, marker=marker, ms=4, label=f"{u} m s$^{{-1}}$")
        ax.plot(0, runs[f"E14_merged2_q15_U{u}"]["rise"][0], marker, color="white", mec=color, mew=1.3, ms=5)
    ax.text(0.5, 9.75, "merged", fontsize=6.5, color=MUTED)
    ax.set(xlabel="spacing over block height", ylabel="heat-weighted rise (K)", xlim=(-0.8, 12.8), ylim=(0, 11))
    ax.legend(title="two blocks, wind")
    panel(ax, "a", "simulated")
    ax = axes[1]
    for color, (q, g) in zip((RAMP[1], RAMP[3], RAMP[6]), e[e["count"] == 2].groupby("q"), strict=True):
        band = g.groupby("wind").net_k.agg(["min", "max"])
        ax.fill_between(band.index, band["min"], band["max"], color=color, alpha=0.45, lw=0)
        ax.plot(band.index, g.groupby("wind").net_k.median(), color=color, lw=1.4, label=f"{q / 1e3:g}")
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set(xscale="log", xlabel="wind speed (m s$^{-1}$)", ylabel="merged minus separated (K)", ylim=(-0.5, 11.5))
    ax.set_xticks([1.5, 3, 5, 8, 14], ["1.5", "3", "5", "8", "14"])
    ax.minorticks_off()
    ax.legend(title="kW m$^{-2}$", loc="upper left", ncol=3)
    panel(ax, "b", "reduced model, all spacings")
    save(fig, "fig11_consolidation")


def figs1() -> None:
    d, e = np.load(RESULTS / "e02_profiles.npz"), read("e01_e03")["surface_layer"]
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.95))
    for color, tag in zip((BLUE, ORANGE, AQUA, INK), e, strict=False):
        label = tag.replace("_z0_", ", $z_0$ = ").replace("smagorinsky", "Smagorinsky").replace("amd", "minimum dissipation") + " m"
        axes[0].plot(d[f"{tag}_u"] / 0.4, d[f"{tag}_zc"], color=color, label=label)
        axes[0].plot(d[f"{tag}_log"] / 0.4, d[f"{tag}_zc"], color=color, lw=0.8, ls="--")
        axes[1].plot(d[f"{tag}_shear"], d[f"{tag}_z"], color=color)
    axes[0].set(yscale="log", xlabel="$u/u_*$", ylabel="height (m)", ylim=(0.4, 60))
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncol=2)
    axes[1].axvspan(0.85, 1.15, color="#ececec", lw=0)
    axes[1].axhspan(4.5, 12.8, color="#cce3fd", alpha=0.5, lw=0)
    axes[1].set(yscale="log", xlabel="dimensionless shear", xlim=(0.5, 2.5), ylim=(0.4, 60))
    panel(axes[0], "a")
    panel(axes[1], "b")
    save(fig, "figS1_surface_layer")


def figs2() -> None:
    d = np.load(RESULTS / "e03_profiles.npz")
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.4))
    for color, c, name in ((BLUE, "amd", "minimum dissipation"), (ORANGE, "smagorinsky", "Smagorinsky")):
        z, f = d[f"still_{c}_z"], d[f"still_{c}_fit"]
        axes[0].plot(z[f], d[f"still_{c}_w_centre"][f], color=color, label=name)
        axes[1].plot(z[f], d[f"still_{c}_theta_centre"][f], color=color)
        x, f = d[f"bent_{c}_x"], d[f"bent_{c}_fit"]
        axes[2].plot(x[f], d[f"bent_{c}_rise"][f], color=color)
    z = d["still_amd_z"][d["still_amd_fit"]]
    axes[0].plot(z, d["still_amd_w_centre"][d["still_amd_fit"]][0] * (z / z[0]) ** (-1 / 3), color=MUTED, ls="--", lw=1)
    axes[1].plot(z, d["still_amd_theta_centre"][d["still_amd_fit"]][0] * (z / z[0]) ** (-5 / 3), color=MUTED, ls="--", lw=1)
    x = d["bent_amd_x"][d["bent_amd_fit"]]
    axes[2].plot(x, d["bent_amd_rise"][d["bent_amd_fit"]][0] * (x / x[0]) ** (2 / 3), color=MUTED, ls="--", lw=1)
    for ax, letter, xl, yl in zip(
        axes,
        "abc",
        ("height (m)", "height (m)", "distance (m)"),
        ("center velocity (m s$^{-1}$)", "center rise (K)", "plume rise (m)"),
        strict=True,
    ):
        ax.set(xscale="log", yscale="log", xlabel=xl, ylabel=yl)
        panel(ax, letter)
    ticks = (((20, 40, 80), (2.2, 2.6, 3.0, 3.5)), ((20, 40, 80), (1, 2, 5, 10)), ((100, 200, 300), (15, 20, 30, 40)))
    for ax, (xt, yt) in zip(axes, ticks, strict=True):
        ax.minorticks_off()
        ax.set_xticks(xt, [f"{v:g}" for v in xt])
        ax.set_yticks(yt, [f"{v:g}" for v in yt])
    axes[0].legend(fontsize=6)
    save(fig, "figS2_plumes")


def figs3() -> None:
    e = read("e05")
    runs = pd.DataFrame(e["runs"])
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.5))
    x = np.linspace(12, 110, 50)
    ax = axes[0]
    ax.plot(x, 8.7 * np.maximum((x - 38.9) / 26.8, -1) + 9, color=MUTED, ls="--", label="published line, 10 m s$^{-1}$")
    for color, marker, angle, name in ((BLUE, "o", 90.0, "along"), (ORANGE, "s", 0.0, "across")):
        g = runs[runs.angle == angle]
        ax.plot(g.length_along, g.theta, marker, color=color, label=f"simulated, wind {name} the lanes")
    ax.set(xlabel="compound length (m)", ylabel="mean intake rise (K)", xlim=(0, 110), ylim=(0, None))
    ax.legend()
    panel(ax, "a")
    ax = axes[1]
    c = pd.DataFrame(e.get("cross_code", []))
    if len(c):
        own = c.drop_duplicates("case")
        for k, color, marker, name in ((0, BLUE, "o", "ventles, same subgrid model"), (1, AQUA, "D", "ventles, minimum dissipation")):
            column = ("ventles", "ventles_amd")[k]
            ax.plot(own.dx_m, own[f"{column}_k"], color=color, marker=marker, label=name)
        for scheme, color, marker in (("central", ORANGE, "s"), ("blended", MUTED, "^")):
            g = c[c.scheme == scheme]
            ax.plot(g.dx_m, g.openfoam_k, color=color, marker=marker, label=f"OpenFOAM, {scheme} momentum scheme")
        ax.set(xlabel="horizontal spacing (m)", ylabel="mean intake rise (K)", ylim=(0, 12.5), xlim=(0.8, 2.2))
        ax.set_xticks([1, 2])
        ax.legend(loc="lower left")
    panel(ax, "b")
    save(fig, "figS3_codes")


def figs4() -> None:
    e = pd.DataFrame(read("e06")["pairs"])
    fig, ax = plt.subplots(figsize=(SINGLE, 2.6))
    for color, marker, (d, g) in zip((BLUE, ORANGE, AQUA), "osD", e.groupby("direction"), strict=True):
        g = g.sort_values("wind")
        ax.plot(g.wind, g.percent, color=color, marker=marker, label=f"{d}, simulated")
        ax.plot(g.wind, g.observed, color=color, marker=marker, mfc="white", ls="--", label=f"{d}, measured")
    ax.set(xlabel="wind speed at 10 m (m s$^{-1}$)", ylabel="re-entrained share of discharge (%)", ylim=(0, 58))
    ax.legend(ncol=2, fontsize=6.2)
    save(fig, "figS4_condenser")


def figs5() -> None:
    e = read("e11_e12")
    g = e["geometry"]
    names = {"lane3": "lanes 3 m", "lane12": "lanes 12 m", "intake3": "intake 3 m", "intake4": "intake 4 m", "screen3": "screen 3 m", "dir90": "wind along lanes", "dir45": "wind at 45°"}  # fmt: skip
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.6), width_ratios=(1.3, 1, 1))
    ax = axes[0]
    y = np.arange(len(names))
    v, s = np.array([g[k]["ln_ratio"] for k in names]), np.array([g[k]["se"] for k in names])
    ax.errorbar(100 * (np.exp(v) - 1), y, xerr=100 * 1.96 * s, fmt="o", color=BLUE)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_yticks(y, names.values())
    ax.invert_yaxis()
    ax.set_xlabel("change of mean rise (%)")
    ax.grid(axis="y", visible=False)
    panel(ax, "a")
    p = e["pitch"]
    axes[1].plot(p["strip_m"], p["theta"], color=BLUE, marker="o")
    axes[1].set(xlabel="strip width at equal area share (m)", ylabel="mean rise (K)", ylim=(0, 12))
    panel(axes[1], "b")
    for color, marker, u in ((BLUE, "o", "3"), (ORANGE, "s", "6"), (AQUA, "D", "10")):
        m = e["mounting"]
        axes[2].plot(
            [0, 12, 20],
            [m[f"H12_U{u}"]["yard"], m[f"H12_U{u}"]["theta"], m.get(f"H20_U{u}", {"theta": np.nan})["theta"]],
            color=color,
            marker=marker,
            label=f"{u} m s$^{{-1}}$",
        )
    axes[2].set(xlabel="mounting height (m)", ylabel="mean rise (K)", ylim=(0, 16))
    axes[2].legend()
    panel(axes[2], "c")
    save(fig, "figS5_geometry")


def figs6() -> None:
    e = read("e07")
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.4))
    for color, marker, (tag, g) in zip((BLUE, ORANGE, AQUA), "osD", e["grid"].items(), strict=True):
        axes[0].plot(
            [0.75, 1.125, 1.5],
            [g["theta"][k] / g["theta"]["fine"] for k in ("fine", "medium", "coarse")],
            color=color,
            marker=marker,
            label=tag,
        )
    axes[0].set(xlabel="horizontal spacing (m)", ylabel="mean rise relative to finest grid", ylim=(0.7, 1.3))
    axes[0].legend(title="condition")
    panel(axes[0], "a")
    r = np.array(list(e["closure"]["runs"].values()))
    axes[1].hist(100 * (np.exp(r) - 1), bins=8, color=BLUE, edgecolor="white")
    axes[1].set(xlabel="Smagorinsky minus minimum dissipation (%)", ylabel="runs")
    panel(axes[1], "b")
    save(fig, "figS6_convergence")


def figs7() -> None:
    e = read("e20")
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.7))
    names = sorted(
        {n for c in e.values() for n in c["sobol"]["loss"]}, key=lambda n: -e["Phoenix"]["sobol"]["loss"].get(n, {"total": 0})["total"]
    )
    for ax, letter, (climate, c) in zip(axes, "abc", e.items(), strict=True):
        s = c["sobol"]["loss"]
        y = np.arange(len(names))
        total = [s.get(n, {"total": np.nan})["total"] for n in names]
        first = [s.get(n, {"first": np.nan})["first"] for n in names]
        ax.errorbar(total, y, xerr=[s.get(n, {"total_ci": np.nan})["total_ci"] for n in names], fmt="o", color=BLUE, label="total")
        ax.plot(first, y, "|", color=ORANGE, ms=8, mew=1.5, label="first order")
        ax.set_yticks(y, names if ax is axes[0] else [])
        ax.invert_yaxis()
        ax.set(xlabel="index for IT power lost", xlim=(-0.05, None))
        ax.grid(axis="y", visible=False)
        panel(ax, letter, climate)
    axes[0].legend(loc="lower right")
    save(fig, "figS7_sensitivity")


FIGURE_LIST: dict[str, Callable[[], None]] = {
    "1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5, "6": fig6, "7": fig7, "8": fig8, "9": fig9, "10": fig10, "11": fig11,
    "S1": figs1, "S2": figs2, "S3": figs3, "S4": figs4, "S5": figs5, "S6": figs6, "S7": figs7,
}  # fmt: skip


def main() -> None:
    chosen = sys.argv[1:] or list(FIGURE_LIST)
    missing = []
    for name in chosen:
        try:
            FIGURE_LIST[name]()
        except (FileNotFoundError, KeyError) as error:
            missing.append(f"{name}: {error!r}")
    print("made", len(chosen) - len(missing), "figures")
    if missing:
        print("missing inputs:", *missing, sep="\n  ")
        if len(sys.argv) == 1:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
