"""Definition of every simulation in the program.

Each function returns cases for one campaign. ``all_cases`` returns them in the order in which they are run. Names
encode the campaign and the varied factors, and the case files written to ``results/les`` hold the full definition.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import qmc
from ventles import RHO_CP, Building, Case, Compound, Grid, Receptor, SurfaceSource

STRIP = 4.5
UNIT = dict(intake_m=2.0, casing_m=1.0, unit_length_m=12.0)
DOMAINS = {"S": (270.0, 162.0, 110.0), "M": (324.0, 216.0, 130.0), "L": (432.0, 270.0, 160.0), "X": (540.0, 270.0, 160.0)}
DOWNWIND = (10.0, 20.0, 40.0, 80.0, 120.0)


def grid(domain: str, roof: float = 0.0, dx: float = 1.5, dz: float = 1.0) -> Grid:
    length, width, height = DOMAINS[domain]
    return Grid(length, width, height, dx, dz, z_uniform_m=26.0 if roof else 9.0)


def sampling(wind: float, domain_length: float) -> dict[str, float]:
    """Spin-up and averaging windows scaled with the advection time."""
    return {"spin_s": float(np.clip(0.9 * domain_length / wind, 60.0, 130.0)), "average_s": float(np.clip(300.0 / wind, 60.0, 130.0))}


def compound_case(
    name: str,
    wind: float,
    q_kw: float,
    *,
    length: float = 63.0,
    width: float = 63.0,
    rise: float = 12.0,
    strip: float = STRIP,
    lane: float = STRIP,
    base: float = 0.0,
    angle: float = 0.0,
    domain: str | None = None,
    campaign: str = "C2",
    split: str = "train",
    dx: float = 1.5,
    dz: float = 1.0,
    intake: float = 2.0,
    screen: float = 0.0,
    layout: str = "side",
    **options,
) -> Case:
    """Single array, in a yard or on a roof with a 6 m margin."""
    along, across = (length, width) if angle % 180 < 60 else (width, length)
    if angle % 90:
        along = across = abs(length * np.cos(np.deg2rad(angle))) + abs(width * np.sin(np.deg2rad(angle)))
    if domain is None:
        domain = (
            "S" if along <= 66 and across <= 66 and base <= 12 else "M" if along <= 100 and across <= 90 else "L" if along <= 160 else "X"
        )
    g = grid(domain, base, dx, dz)
    fetch = 45.0 if base == 0 else 45.0 + 3.0 * base
    x0, y0 = fetch + along / 2, g.ny * g.dx_m / 2
    unit = {**UNIT, "intake_m": intake}
    array = Compound(x0, y0, length, width, 1e3 * q_kw, rise, strip, lane, base, angle_deg=angle, screen_m=screen, intake=layout, **unit)
    actual = array.rows * array.pitch_m
    buildings = ()
    if base:
        extra = 12.0
        buildings = (Building(x0, y0, actual + extra, width + extra, base, angle),)
    edge = x0 + along / 2
    limit = g.nx * g.dx_m * 0.8 - 6.0
    receptors = tuple(
        Receptor(f"d{int(d)}_z{int(z)}", edge + d, y0, across, z)
        for d in DOWNWIND
        if edge + d < limit
        for z in ((2.0,) if base == 0 else (2.0, base + 2.0))
    )
    window = sampling(wind, g.nx * g.dx_m) | {k: options.pop(k) for k in ("spin_s", "average_s") if k in options}
    return Case(
        name,
        g,
        wind,
        arrays=(array,),
        buildings=buildings,
        receptors=receptors,
        campaign=campaign,
        split=split,
        **window,
        **options,
    )


def e07() -> list[Case]:
    """Grid, domain, sampling time and time step."""
    out = []
    conditions = {"a": (20.0, 5.0), "b": (20.0, 10.0), "c": (8.0, 4.0), "d": (12.0, 7.0)}
    for tag, (q, u) in conditions.items():
        for dx, dz in ((1.5, 1.0), (1.125, 2 / 3), (0.75, 0.5)):
            g = Grid(162.0, 108.0, 80.0, dx, dz, z_uniform_m=9.0)
            a = Compound(30 + 18, 54, 36, 36, 1e3 * q, 12.0, STRIP, STRIP, **UNIT)
            rec = (Receptor("d20_z2", 86.0, 54.0, 36.0),)
            out.append(
                Case(
                    f"E07_grid_{tag}_dx{dx:g}",
                    g,
                    u,
                    arrays=(a,),
                    receptors=rec,
                    campaign="C2",
                    split="convergence",
                    spin_s=60.0,
                    average_s=120.0 if dx > 0.8 else 90.0,
                )
            )
    for tag, (q, u) in {"a": (20.0, 5.0), "e": (20.0, 2.0)}.items():
        out.append(compound_case(f"E07_domain_{tag}_M", u, q, domain="M", split="convergence"))
        out.append(compound_case(f"E07_domain_{tag}_L", u, q, domain="L", split="convergence"))
    out.append(compound_case("E07_time_a", 5.0, 20.0, average_s=480.0, split="convergence"))
    out.append(compound_case("E07_courant_a", 5.0, 20.0, courant=0.65, split="convergence"))
    out.append(compound_case("E07_seed_a", 5.0, 20.0, seed=2, split="convergence"))
    for tag, (q, u) in {**conditions, "e": (20.0, 2.0)}.items():
        out.append(compound_case(f"E07_base_{tag}", u, q, split="convergence"))
    out += [
        compound_case(f"E07_step_q{q:g}_U{u:g}", u, q, split="convergence") for q, u in ((4.0, 2.0), (14.0, 5.0), (18.0, 10.0), (22.0, 7.0))
    ]
    pairs = [(q, u) for q in (4.0, 7.0, 11.0) for u in (1.0, 2.0, 3.5, 5.0, 7.0, 10.0, 14.0) if (q, u) not in ((11.0, 10.0), (11.0, 14.0))]
    pairs += [(18.0, 5.0), (18.0, 10.0), (27.0, 3.5), (27.0, 7.0), (27.0, 14.0)]
    out += [compound_case(f"E07_smag_q{q:g}_U{u:g}", u, q, closure="smagorinsky", split="convergence") for q, u in pairs]
    return out


Q_LEVELS = (4.0, 7.0, 11.0, 14.0, 18.0, 22.0, 27.0)
U_LEVELS = (1.0, 2.0, 3.5, 5.0, 7.0, 10.0, 14.0)


def e08() -> list[Case]:
    """Heat density and wind speed at fixed geometry; air-side rise; lane width; no-buoyancy control."""
    out = [compound_case(f"E08_q{q:g}_U{u:g}", u, q) for q in Q_LEVELS for u in U_LEVELS]
    crest = (3.5, 5.0, 7.0, 10.0)
    out += [compound_case(f"E08_dT{r:g}_q{q:g}_U{u:g}", u, q, rise=r) for r in (8.0, 16.0) for q in (7.0, 14.0, 22.0) for u in crest]
    out += [compound_case(f"E08_lane9_q{q:g}_U{u:g}", u, q, lane=9.0, length=67.5) for q in (4.0, 11.0, 22.0) for u in crest]
    out += [compound_case(f"E08_passive_U{u:g}", u, 18.0, buoyancy=False) for u in (1.0, 2.0, 3.5, 5.0, 7.0, 10.0, 14.0)]
    return out


def e09() -> list[Case]:
    """Array length at fixed width and with width equal to length."""
    lengths = (18.0, 36.0, 99.0, 198.0)
    out = [compound_case(f"E09_L{length:g}_q20_U{u:g}", u, 20.0, length=length) for u in (4.0, 7.0, 10.0) for length in (*lengths, 63.0)]
    out += [compound_case(f"E09_L{length:g}_q10_U7", 7.0, 10.0, length=length) for length in (*lengths, 63.0)]
    out += [compound_case(f"E09_sq{length:g}_q20_U7", 7.0, 20.0, length=length, width=length) for length in (36.0, 99.0, 144.0)]
    return out


def e10() -> list[Case]:
    """Array Froude number through air-side rise and discharge fraction."""
    out = []
    for q, length, rise, lane in ((20, 27, 6, 9), (27, 27, 6, 13.5), (27, 18, 6, 13.5), (12, 27, 6, 9), (40, 27, 6, 13.5)):
        pitch = STRIP + lane
        n = max(1, round(length / pitch))
        out += [
            compound_case(
                f"E10_q{q}_L{length}_dT{rise}_lane{lane:g}_U{u:g}",
                u,
                float(q),
                length=n * pitch,
                width=36.0,
                rise=float(rise),
                lane=lane,
            )
            for u in (4.0, 8.0, 14.0)
        ]
    return out


def e11() -> list[Case]:
    """Lane width, intake height, screens and wind direction at equal heat density and airflow."""
    u, q = 6.0, 15.0
    out = [
        compound_case(f"E11_lane{lane:g}", u, q, lane=lane, length=round(63.0 / (STRIP + lane)) * (STRIP + lane))
        for lane in (3.0, 4.5, 6.0, 12.0)
    ]
    out += [compound_case(f"E11_intake{h:g}", u, q, intake=h) for h in (3.0, 4.0, 6.0)]
    out += [compound_case(f"E11_screen{s:g}", u, q, screen=s) for s in (1.0, 3.0)]
    out += [
        compound_case("E11_dir90", u, q, angle=90.0),
        compound_case("E11_dir45", u, q, angle=45.0, dx=1.125, domain="M"),
        compound_case("E11_dir0fine", u, q, dx=1.125, domain="M"),
    ]
    return out


def e12() -> list[Case]:
    """Mounting height, side intake and open deck."""
    out = [compound_case(f"E12_H{h:g}_U{u:g}", u, 15.0, base=h, domain="M") for h in (12.0, 20.0) for u in (3.0, 6.0, 10.0)]
    out += [compound_case(f"E12_H0_U{u:g}", u, 15.0, domain="M") for u in (3.0, 6.0, 10.0)]
    return out


def pitch() -> list[Case]:
    """Strip width from 9 m to 2.2 m at fixed discharge fraction and heat density."""
    out = []
    for strip in (2.25, 3.375, 4.5, 9.0):
        g = Grid(144.0, 81.0, 65.0, 0.5625, 0.5, z_uniform_m=7.0)
        length = round(36 / (2 * strip)) * 2 * strip
        a = Compound(27 + length / 2, 40.5, length, 36.0, 20e3, 12.0, strip, strip, **UNIT)
        out.append(Case(f"E11_pitch{strip:g}", g, 6.0, arrays=(a,), campaign="C2", split="convergence", spin_s=50.0, average_s=90.0))
    return out


def c1() -> list[Case]:
    """Space-filling design over compounds; the held-out set uses a separate sequence."""
    out = []
    for split, n, seed in (("train", 40, 20261), ("heldout", 16, 77003)):
        points = qmc.Sobol(8, scramble=True, seed=seed).random(64 if split == "train" else 32)[:n]
        for m, p in enumerate(points):
            lane = (3.0, 4.5, 6.0, 9.0, 12.0)[int(p[3] * 5)]
            pitch_m = STRIP + lane
            length = max(1, round(np.exp(np.log(20) + p[0] * np.log(200 / 20)) / pitch_m)) * pitch_m
            width = 3.0 * round(np.exp(np.log(21) + p[1] * np.log(120 / 21)) / 3.0)
            q = float(np.exp(np.log(3) + p[2] * np.log(30 / 3)))
            u = float(np.exp(np.log(1.5) + p[4] * np.log(14 / 1.5)))
            rise = 6 + 10 * p[5]
            base = 0.0 if p[6] < 0.6 else (6.0, 12.0, 20.0)[int((p[6] - 0.6) / 0.4 * 3)]
            angle = 90.0 if p[7] > 0.67 else 0.0
            if base:
                length = min(length, pitch_m * int(130 // pitch_m))
            out.append(
                compound_case(
                    f"C1_{split}_{m:02d}",
                    round(u, 3),
                    round(q, 3),
                    length=length,
                    width=width,
                    rise=round(rise, 2),
                    lane=lane,
                    base=base,
                    angle=angle,
                    campaign="C1",
                    split=split,
                    seed=100 + m,
                )
            )
    return out


WIND_TUNNEL_F = (1e-4, 3.2e-4, 1e-3, 3.6e-3, 1e-2, 3.3e-2, 1e-1, 3.3e-1)


def v3() -> list[Case]:
    """Buoyant release from the faces and roof of a block, W = 2H, after Hall and Waters (1986)."""
    height, wind = 10.0, 5.0
    out = []

    def case(name: str, f: float, z0: float, *, depth: float = 10.0, dx: float = 1.25, closure: str = "amd") -> Case:
        g = Grid(600.0, 160.0, 200.0, dx, 0.8 * dx, z_uniform_m=15.0)
        flux = np.pi * f * wind**3 * 2 * height
        heat = flux * RHO_CP * 313.0 / 9.81
        edge = 65.0 + depth
        rec = tuple(Receptor(f"x{x:g}", edge + x * height, 80.0, 0.4 * height, 0.4) for x in (1.2, 3.0, 6.0, 12.0, 20.0, 40.0))
        block = Building(65.0 + depth / 2, 80.0, depth, 2 * height, height)
        return Case(
            name,
            g,
            wind,
            z0,
            buildings=(block,),
            releases=(SurfaceSource(0, heat),),
            receptors=rec,
            closure=closure,
            spin_s=110.0,
            average_s=110.0,
            campaign="V",
            split="validation",
        )

    out += [case(f"V3_smooth_F{f:g}", f, 0.04) for f in WIND_TUNNEL_F]
    out += [case(f"V3_rough_F{f:g}", f, 0.12) for f in (1e-3, 1e-2, 3.3e-2, 1e-1)]
    out += [case(f"V3_smag_F{f:g}", f, 0.04, closure="smagorinsky") for f in (1e-4, 1e-2, 1e-1)]
    out += [case(f"V3_deep_F{f:g}", f, 0.04, depth=20.0) for f in (1e-3, 1e-2)]
    return out


def v3_fine() -> list[Case]:
    """The wind-tunnel block on half the spacing in a shorter domain, with a coarse run in the same domain."""
    height, wind, out = 10.0, 5.0, []
    for dx, tag in ((1.25, "short"), (0.625, "fine")):
        g = Grid(300.0, 120.0, 120.0, dx, 0.8 * dx, z_uniform_m=15.0)
        heat = np.pi * 1e-2 * wind**3 * 2 * height * RHO_CP * 313.0 / 9.81
        rec = tuple(Receptor(f"x{x:g}", 65.0 + x * height, 60.0, 0.4 * height, 0.4) for x in (1.2, 3.0, 6.0, 12.0))
        block = Building(60.0, 60.0, 10.0, 20.0, height)
        out.append(
            Case(f"V3_{tag}_F0.01", g, wind, 0.04, buildings=(block,), releases=(SurfaceSource(0, heat),), receptors=rec, campaign="V",
                 split="validation", spin_s=60.0, average_s=90.0)
        )  # fmt: skip
    return out


def v5() -> list[Case]:
    """Chiller compounds of Watson and de Charentenay (2019), selection B/750 kW, units resolved individually."""
    heat, airflow = 998e3, 72.0
    unit_area = (9.52 + 1.1) * 4.5
    out = []

    def case(n: int, u: float, direction: int) -> Case:
        long, wide = n * (9.52 + 1.1), n * 4.5
        along = long if direction == 1 else wide
        g = Grid(
            35.0 + along + 75.0 if along > 40 else 126.0,
            81.0 if direction == 1 else 126.0,
            60.0,
            0.5625,
            0.5,
            z_uniform_m=6.0,
        )
        a = Compound(
            27.0 + along / 2,
            g.ny * g.dx_m / 2,
            wide,
            long,
            heat / unit_area,
            heat / (RHO_CP * airflow),
            2.25,
            2.25,
            angle_deg=90.0 if direction == 1 else 0.0,
            intake_m=1.5,
            casing_m=1.0,
            unit_length_m=10.62,
        )
        return Case(
            f"V5_N{n}_dir{direction}_U{u:g}",
            g,
            u,
            arrays=(a,),
            campaign="V",
            split="validation",
            spin_s=45.0,
            average_s=75.0,
            fringe_fraction=0.15,
        )

    for n in (2, 3, 4, 6):
        out.append(case(n, 10.0, 1))
    out += [case(4, 5.0, 1), case(6, 5.0, 1), case(6, 10.0, 3)]
    return out


CONDENSER_WINDS = (1.252, 2.19, 3.979, 6.527)


def v6() -> list[Case]:
    """Raised condenser of the UC Davis wind-tunnel study: 71 m by 59 m deck at 19.2 m, screens 8.4 m, 30 fans.

    The plant buildings on the north side are represented by one block whose size is not documented in the source.
    """
    out = []
    flow, area = 18_400.0, 71.0 * 59.0
    for buoyant in (False, True):
        for direction, angle in (("N", 90.0), ("W", 0.0), ("SW", 45.0)):
            for u in CONDENSER_WINDS if not buoyant else (2.19, 6.527):
                g = Grid(576.0, 288.0, 220.0, 3.0, 2.0, z_uniform_m=36.0)
                rise = 16.0
                a = Compound(
                    200.0,
                    144.0,
                    59.0,
                    71.0,
                    flow * RHO_CP * rise / area,
                    rise,
                    59.0,
                    0.0,
                    19.2,
                    1.5,
                    8.4,
                    angle,
                    intake="deck",
                    unit_length_m=12.0,
                )
                blocks = (Building(130.0, 144.0, 36.0, 72.0, 26.0),) if direction == "N" else ()
                tag = "buoyant" if buoyant else "neutral"
                out.append(
                    Case(
                        f"V6_{tag}_{direction}_U{u:g}",
                        g,
                        u,
                        0.5,
                        arrays=(a,),
                        buildings=blocks,
                        buoyancy=buoyant,
                        campaign="V",
                        split="validation",
                        spin_s=float(np.clip(500 / u, 80, 260)),
                        average_s=200.0,
                    )
                )
    return out


BLOCK = dict(length=36.0, width=72.0, height=12.0)


def campus_case(
    name: str,
    centres: list[tuple[float, float]],
    q_kw: float,
    wind: float,
    *,
    array_length: float = 27.0,
    receptors: tuple[Receptor, ...] = (),
    length: float = BLOCK["length"],
    split: str = "train",
) -> Case:
    """Identical roof-mounted blocks at the given plan positions relative to the first block."""
    g = Grid(594.0, 270.0, 200.0, 2.25, 1.5, z_uniform_m=18.0)
    x0, y0 = 72.0 + length / 2, g.ny * g.dx_m / 2
    buildings = tuple(Building(x0 + x, y0 + y, length, BLOCK["width"], BLOCK["height"]) for x, y in centres)
    arrays = tuple(Compound(x0 + x, y0 + y, array_length, 63.0, 1e3 * q_kw, 12.0, 4.5, 4.5, BLOCK["height"], 1.5, 1.5) for x, y in centres)
    window = {"spin_s": float(np.clip(560 / wind, 80, 170)), "average_s": float(np.clip(500 / wind, 90, 140))}
    return Case(name, g, wind, buildings=buildings, arrays=arrays, receptors=receptors, campaign="C3", split=split, **window)


def e13() -> list[Case]:
    """Warming downwind of one roof-mounted block as a function of heat and wind."""
    height, edge = BLOCK["height"], 72.0 + BLOCK["length"]
    rec = tuple(
        Receptor(f"x{x:g}_z{z:g}", edge + x * height, 135.0, 36.0, z) for x in (1.0, 2.0, 4.0, 8.0, 15.0, 28.0) for z in (2.0, 13.0)
    )
    return [
        campus_case(f"E13_q{q:g}_U{u:g}", [(0.0, 0.0)], q, u, receptors=rec) for u in (3.0, 5.0, 8.0, 12.0) for q in (4.0, 8.0, 16.0, 32.0)
    ]


def e14() -> list[Case]:
    """Two to four blocks in line, abreast and staggered, and merged blocks of equal heat."""
    step = lambda s: BLOCK["length"] + s * BLOCK["height"]
    side = lambda s: BLOCK["width"] + s * BLOCK["height"]
    layouts = {
        "line2_S2": [(0, 0), (step(2), 0)],
        "line2_S6": [(0, 0), (step(6), 0)],
        "line2_S12": [(0, 0), (step(12), 0)],
        "line3_S2": [(0, 0), (step(2), 0), (2 * step(2), 0)],
        "line3_S6": [(0, 0), (step(6), 0), (2 * step(6), 0)],
        "line4_S2": [(n * step(2), 0) for n in range(4)],
        "abreast2_S2": [(0, -side(2) / 2), (0, side(2) / 2)],
        "stagger3_S4": [(0, -side(4) / 2), (0, side(4) / 2), (step(4), 0)],
    }
    held = {"line2_S6", "line3_S6"}
    out = [
        campus_case(f"E14_{name}_q15_U{u:g}", centres, 15.0, u, split="heldout" if name in held else "train")
        for name, centres in layouts.items()
        for u in (4.0, 8.0)
    ]
    out += [campus_case(f"E14_merged2_q15_U{u:g}", [(0, 0)], 15.0, u, array_length=54.0, length=72.0) for u in (4.0, 8.0)]
    out += [campus_case(f"E14_dense2_q30_U{u:g}", [(0, 0)], 30.0, u) for u in (4.0, 8.0)]
    return out


# Conditions of the field traverses whose facilities have a published capacity. Surface heat fluxes are estimates for the
# date and hour. Building arrangements are generic and do not represent the facilities.
FIELD = {
    "a": {"wind": 2.1, "flux": 300.0, "temperature": 315.9, "heat": 220e6, "blocks": 8, "mixed": 1500.0},
    "b": {"wind": 1.5, "flux": 250.0, "temperature": 312.3, "heat": 220e6, "blocks": 8, "mixed": 1000.0},
    "e": {"wind": 1.5, "flux": 150.0, "temperature": 298.0, "heat": 47e6, "blocks": 1, "mixed": 700.0},
}


def e15() -> list[Case]:
    """Plume of a facility in the daytime boundary layer, with one mechanism changed at a time.

    The passive variant releases one thousandth of the heat, so that the plume is a tracer in unchanged turbulence. Its
    rise is multiplied by 1000 in the analysis.
    """
    out = []
    for tag, f in FIELD.items():
        for variant in ("full", "neutral", "flat", "fragmented", "passive"):
            top = 1.4 * f["mixed"] if variant != "neutral" else 700.0
            g = Grid(3000.0, 1500.0, top, 15.0, 7.5, z_uniform_m=45.0, stretch=1.08, dz_max_m=45.0)
            y0 = g.ny * g.dx_m / 2
            if f["blocks"] == 8:
                centres = [(700.0 + 300.0 * i, y0 + dy) for i in range(2) for dy in (-225.0, -75.0, 75.0, 225.0)]
                size, edge = (150.0, 75.0), 1075.0
            else:
                centres, size, edge = [(850.0, y0)], (105.0, 60.0), 905.0
            height = 7.5 if variant == "flat" else 15.0
            blocks = tuple(Building(x, y, *size, height) for x, y in centres)
            if variant == "fragmented":
                blocks = tuple(
                    Building(bx + dx, by + dy, 30.0, 30.0, 7.5) for bx, by in centres for dx in (-45.0, 45.0) for dy in (-37.5, 37.5)
                )
            releases = tuple(
                SurfaceSource(
                    n,
                    f["heat"] * (1e-3 if variant == "passive" else 1.0) / len(blocks),
                    roof=True,
                    walls=variant == "fragmented",
                )
                for n in range(len(blocks))
            )
            rec = tuple(Receptor(f"d{d}", edge + d, y0, 300.0, 2.0) for d in (100, 200, 300, 400, 500, 800, 1200))
            convective = variant != "neutral"
            out.append(
                Case(
                    f"E15_{tag}_{variant}",
                    g,
                    f["wind"],
                    0.3,
                    f["temperature"],
                    blocks,
                    (),
                    releases,
                    rec,
                    surface_heat_flux_w_m2=f["flux"] if convective else 0.0,
                    mixed_layer_m=f["mixed"] if convective else 1000.0,
                    spin_s=1400.0,
                    average_s=1800.0,
                    campaign="C4",
                    split="validation",
                )
            )
    return out


ORDER = ("e08", "v3", "e07", "e09", "c1", "e13", "v5", "e12", "e14", "e11", "v6", "e15", "e10", "pitch", "v3_fine")


def by_name() -> dict[str, Case]:
    return {c.name: c for c in all_cases()}


def cost_core_s(case: Case) -> float:
    """Rough cost from the cell count and the expected time step."""
    fan = max((a.discharge_m_s for a in case.arrays), default=2.0)
    dt = case.courant / (1.6 * case.wind_m_s / case.grid.dx_m + (1.6 * fan + 2.0) / case.grid.dz.min())
    return case.grid.cells * (case.spin_time + case.average_s) / dt * 60e-9


def all_cases() -> list[Case]:
    cases = [c for name in ORDER for c in globals()[name]()]
    names = [c.name for c in cases]
    if len(set(names)) != len(names):
        raise ValueError("duplicate case names")
    return cases


if __name__ == "__main__":
    total = 0.0
    for name in ORDER:
        cases = globals()[name]()
        hours = sum(map(cost_core_s, cases)) / 3600
        total += hours
        print(f"{name:6s} {len(cases):4d} cases {hours:6.2f} core hours")
    everything = all_cases()
    grids = {(c.grid.nx, c.grid.ny, c.grid.nz, c.grid.dx_m, c.roughness_m, c.closure) for c in everything}
    print(f"total  {len(everything):4d} cases {total:6.2f} core hours, {len(grids)} precursor fields")
