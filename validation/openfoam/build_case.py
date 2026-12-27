"""Writes an OpenFOAM v2412 case with the mesh, array and boundary data of a ventles case.

The casing cells are removed from the mesh. Their lower faces form an outflow patch at the unit airflow and their
upper faces an inflow patch whose temperature is that of the matching lower face plus the unit air temperature rise.

Momentum advection is either the blend of 75 percent central and 25 percent second-order upwind that is common in large-eddy
simulation with this code, or purely central as in ventles. On the collocated grid the velocity at the centres of the cells
below the casing and next to the ground is undamped with central fluxes. A porous resistance therefore acts on the vertical
component in the cells below the casing. It does not change the airflow, which the boundary fixes.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from ventles import Case, precursor, rasterize

HEADER = "FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"


def write(path: Path, cls: str, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(HEADER.format(cls=cls, obj=path.name) + body)


def listing(values) -> str:
    return f"{len(values)}\n(\n" + "\n".join(values) + "\n)\n"


def mesh(case: Case, columns: int, root: Path) -> dict[str, int]:
    g = case.grid
    nx, ny, nz = columns, g.ny, g.nz
    kind = rasterize(g, case.buildings, case.arrays).cell_type[:, :, :nx]
    keep = kind == 0
    label = np.full(keep.shape, -1, np.int64)
    label[keep] = np.arange(keep.sum())
    point = lambda i, j, k: k * (ny + 1) * (nx + 1) + j * (nx + 1) + i
    xs, ys = np.arange(nx + 1) * g.dx_m, np.arange(ny + 1) * g.dx_m
    points = [f"({x:.6g} {y:.6g} {z:.8g})" for z in g.z_face for y in ys for x in xs]
    inner, groups = (
        [],
        {n: [] for n in ("inlet", "outlet", "south", "north", "ground", "top", "intake", "exhaust", "casing")},
    )
    k, j, i = np.meshgrid(np.arange(nz), np.arange(ny), np.arange(nx), indexing="ij")

    def add(axis: int) -> None:
        shape = [nz, ny, nx]
        shape[2 - axis] += 1
        for kk, jj, ii in np.ndindex(*shape):
            idx = [ii, jj, kk]
            low = list(idx)
            low[axis] -= 1
            a = label[low[2], low[1], low[0]] if low[axis] >= 0 else -2
            b = label[kk, jj, ii] if idx[axis] < (nx, ny, nz)[axis] else -2
            if a < 0 and b < 0:
                continue
            if axis == 0:
                p = [point(ii, jj, kk), point(ii, jj + 1, kk), point(ii, jj + 1, kk + 1), point(ii, jj, kk + 1)]
            elif axis == 1:
                p = [point(ii, jj, kk), point(ii, jj, kk + 1), point(ii + 1, jj, kk + 1), point(ii + 1, jj, kk)]
            else:
                p = [point(ii, jj, kk), point(ii + 1, jj, kk), point(ii + 1, jj + 1, kk), point(ii, jj + 1, kk)]
            if a >= 0 and b >= 0:
                inner.append((a, b, p))
                continue
            owner, p = (a, p) if a >= 0 else (b, [p[0], *p[:0:-1]])
            if -2 in (a, b):
                name = (("inlet", "outlet"), ("south", "north"), ("ground", "top"))[axis][0 if a == -2 else 1]
            elif axis == 2:
                name = "intake" if a >= 0 else "exhaust"
            else:
                name = "casing"
            groups[name].append((owner, p))

    for axis in range(3):
        add(axis)
    inner.sort(key=lambda f: (f[0], f[1]))
    faces = [f[2] for f in inner]
    owner = [f[0] for f in inner]
    boundary = []
    for name, items in groups.items():
        kind_name = {"south": "cyclic", "north": "cyclic", "ground": "wall", "casing": "wall"}.get(name, "patch")
        extra = {"south": " neighbourPatch north;", "north": " neighbourPatch south;"}.get(name, "")
        boundary.append(f"{name} {{ type {kind_name};{extra} nFaces {len(items)}; startFace {len(faces)}; }}")
        faces += [f[1] for f in items]
        owner += [f[0] for f in items]
    where = root / "constant" / "polyMesh"
    write(where / "points", "vectorField", listing(points))
    write(where / "faces", "faceList", listing([f"4({p[0]} {p[1]} {p[2]} {p[3]})" for p in faces]))
    write(where / "owner", "labelList", listing([str(o) for o in owner]))
    write(where / "neighbour", "labelList", listing([str(f[1]) for f in inner]))
    write(where / "boundary", "polyBoundaryMesh", listing(boundary))
    below = np.zeros(keep.shape, dtype=bool)
    below[:-1] = keep[:-1] & (kind[1:] == 2)
    zone = label[below]
    write(
        where / "cellZones",
        "regIOobject",
        "1\n(\nintakeCells\n{\n    type cellZone;\n    cellLabels List<label> "
        + listing([str(c) for c in zone])
        + ";\n}\n)\n",
    )
    np.savez(root / "layout.npz", cell_j=j[keep], cell_i=i[keep], cell_k=k[keep], columns=nx)
    return {name: len(v) for name, v in groups.items()} | {"cells": int(keep.sum())}


def approach_flow(case: Case) -> np.ndarray:
    """Turbulent approach flow of the ventles run, shape (3, nz, ny, nx)."""
    g = case.grid
    flow = precursor(g, case.roughness_m, case.closure) * case.friction_velocity
    offset = np.random.default_rng(case.seed).integers(0, (g.ny, g.nx))
    flow = np.roll(flow, tuple(offset), axis=(2, 3))
    flow[0] += case.wind_profile(g.z)[:, None, None]
    return flow


def inlet_series(case: Case, flow: np.ndarray, root: Path) -> None:
    """Inlet velocity at a sequence of times: planes of the same field, carried past the inlet at the same speed."""
    g = case.grid
    speed = float(np.interp(20.0, g.z, case.wind_profile(g.z)))
    where = root / "constant" / "boundaryData" / "inlet"
    y, z = np.meshgrid(g.y, g.z)
    # Points on the edges of the plane keep the interpolation from extrapolating.
    ye, ze = np.r_[0.0, g.y, g.ny * g.dx_m], np.r_[0.0, g.z, g.z_face[-1]]
    yy, zz = np.meshgrid(ye, ze)
    where.mkdir(parents=True, exist_ok=True)
    (where / "points").write_text(listing([f"(0 {a:.6g} {b:.6g})" for a, b in zip(yy.ravel(), zz.ravel(), strict=True)]))
    end, step = case.spin_time + case.average_s, g.dx_m / speed
    for n in range(int(end / step) + 3):
        t = n * step
        sx, sy = speed * t / g.dx_m, 0.1 * speed * t / g.dx_m
        i = int(np.floor(-sx)) % g.nx
        j = (np.arange(g.ny) - sy) % g.ny
        j0 = np.floor(j).astype(int) % g.ny
        w = j - np.floor(j)
        plane = flow[:, :, j0, i] * (1 - w) + flow[:, :, (j0 + 1) % g.ny, i] * w
        plane = np.pad(plane, ((0, 0), (1, 1), (1, 1)), mode="edge")
        values = plane.reshape(3, -1).T
        folder = where / f"{t:.6g}"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "U").write_text(listing([f"({a:.5g} {b:.5g} {c:.5g})" for a, b, c in values]))
    del y, z


def fields(case: Case, columns: int, root: Path) -> None:
    g, a = case.grid, case.arrays[0]
    raster = rasterize(g, case.buildings, case.arrays)
    w0 = float(raster.w_unit.max())
    wind = case.wind_profile(g.z)
    wet = raster.cell_type[:, :, :columns] == 0
    inside = np.broadcast_to(wind[:, None, None], wet.shape)[wet]
    inlet = "\n".join(f"({u:.6g} 0 0)" for u in np.repeat(wind, g.ny))
    initial = "\n".join(f"({u:.6g} 0 0)" for u in inside)
    inlet_type = f"type fixedValue; value nonuniform List<vector> {g.ny * g.nz} ({inlet});"
    if case.inflow == "turbulent":
        flow = approach_flow(case)
        inlet_series(case, flow, root)
        start = flow[:, :, :, :columns][:, wet].T
        initial = "\n".join(f"({a:.5g} {b:.5g} {c:.5g})" for a, b, c in start)
        inlet_type = "type timeVaryingMappedFixedValue; setAverage off; offset (0 0 0); mapMethod planar;"
    sides = "south { type cyclic; } north { type cyclic; }"
    write(
        root / "0" / "U",
        "volVectorField",
        f"""
dimensions [0 1 -1 0 0 0 0];
internalField nonuniform List<vector> {len(inside)} ({initial});
boundaryField
{{
    inlet {{ {inlet_type} }}
    outlet {{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }}
    {sides}
    ground {{ type noSlip; }}
    top {{ type slip; }}
    intake {{ type fixedValue; value uniform (0 0 {w0:.8g}); }}
    exhaust {{ type fixedValue; value uniform (0 0 {w0:.8g}); }}
    casing {{ type noSlip; }}
}}
""",
    )
    t0 = case.temperature_k
    write(
        root / "0" / "T",
        "volScalarField",
        f"""
dimensions [0 0 0 1 0 0 0];
internalField uniform {t0};
boundaryField
{{
    inlet {{ type fixedValue; value uniform {t0}; }}
    outlet {{ type inletOutlet; inletValue uniform {t0}; value uniform {t0}; }}
    {sides}
    ground {{ type zeroGradient; }}
    top {{ type zeroGradient; }}
    intake {{ type zeroGradient; }}
    exhaust
    {{
        type codedFixedValue;
        value uniform {t0};
        name unitHeating;
        code
        #{{
            const label below = patch().boundaryMesh().findPatchID("intake");
            const volScalarField& t = static_cast<const volScalarField&>(internalField());
            operator==(t.boundaryField()[below].patchInternalField() + {a.air_rise_k});
        #}};
    }}
    casing {{ type zeroGradient; }}
}}
""",
    )
    write(
        root / "0" / "p_rgh",
        "volScalarField",
        f"""
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{{
    "(inlet|ground|top|intake|exhaust|casing)" {{ type fixedFluxPressure; rho rhok; value uniform 0; }}
    outlet {{ type fixedValue; value uniform 0; }}
    {sides}
}}
""",
    )
    write(
        root / "0" / "nut",
        "volScalarField",
        f"""
dimensions [0 2 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{{
    "(inlet|outlet|top|intake|exhaust)" {{ type calculated; value uniform 0; }}
    {sides}
    ground {{ type atmNutUWallFunction; z0 uniform {case.roughness_m}; boundNut false; value uniform 0; }}
    casing {{ type nutUSpaldingWallFunction; value uniform 0; }}
}}
""",
    )
    write(
        root / "0" / "alphat",
        "volScalarField",
        f"""
dimensions [0 2 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{{
    "(inlet|outlet|top|intake|exhaust|ground|casing)" {{ type calculated; value uniform 0; }}
    {sides}
}}
""",
    )
    write(root / "constant" / "g", "uniformDimensionedVectorField", "\ndimensions [0 1 -2 0 0 0 0];\nvalue (0 0 -9.81);\n")
    write(
        root / "constant" / "fvOptions",
        "dictionary",
        """
intakeResistance
{
    type explicitPorositySource; active yes;
    explicitPorositySourceCoeffs
    {
        selectionMode cellZone; cellZone intakeCells; type DarcyForchheimer;
        DarcyForchheimerCoeffs
        {
            d (0 0 1e6); f (0 0 0);
            coordinateSystem { origin (0 0 0); rotation { type axes; e1 (1 0 0); e2 (0 1 0); } }
        }
    }
}
""",
    )
    ce = 1.048
    ck = (0.13**2 * np.sqrt(ce)) ** (2 / 3)
    write(
        root / "constant" / "transportProperties",
        "dictionary",
        f"\ntransportModel Newtonian;\nnu 1.7e-05;\nbeta {1 / t0:.8g};\nTRef {t0};\nPr 0.7;\nPrt {case.prandtl_t};\n",
    )
    write(
        root / "constant" / "turbulenceProperties",
        "dictionary",
        f"""
simulationType LES;
LES
{{
    LESModel Smagorinsky; turbulence on; printCoeffs on; delta cubeRootVol;
    cubeRootVolCoeffs {{ deltaCoeff 1; }}
    SmagorinskyCoeffs {{ Ck {ck:.8g}; Ce {ce}; }}
}}
""",
    )


def controls(case: Case, root: Path, scheme: str = "blended") -> None:
    end = case.spin_time + case.average_s
    write(
        root / "system" / "controlDict",
        "dictionary",
        f"""
application buoyantBoussinesqPimpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime {end}; deltaT 0.02;
writeControl adjustableRunTime; writeInterval {end}; purgeWrite 2; writeFormat ascii; writePrecision 7;
timeFormat general; timePrecision 8; runTimeModifiable no; adjustTimeStep yes; maxCo 0.6; maxDeltaT 0.5;
functions
{{
    intakeMean
    {{
        type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name intake; operation areaAverage;
        fields (T); writeFields no; log no; writeControl adjustableRunTime; writeInterval 1;
    }}
    average
    {{
        type fieldAverage; libs (fieldFunctionObjects); timeStart {case.spin_time}; writeControl writeTime;
        fields ( T {{ mean on; prime2Mean off; base time; }} U {{ mean on; prime2Mean off; base time; }} );
    }}
}}
""",
    )
    write(
        root / "system" / "fvSchemes",
        "dictionary",
        """
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss SCHEME;
    div(phi,T) Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""".replace("SCHEME", {"blended": "LUST grad(U)", "central": "linear"}[scheme]),
    )
    write(
        root / "system" / "fvSolution",
        "dictionary",
        """
solvers
{
    "p_rgh.*" { solver GAMG; smoother DICGaussSeidel; tolerance 1e-5; relTol 0.02; }
    p_rghFinal { $p_rgh; relTol 0; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-6; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; }
""",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="ventles case in TOML format")
    parser.add_argument("directory", type=Path)
    parser.add_argument("--scheme", default="blended", choices=("blended", "central"), help="momentum scheme")
    options = parser.parse_args()
    case = Case.from_toml(options.case)
    columns = round(case.grid.nx * (1 - case.fringe_fraction))
    print(mesh(case, columns, options.directory))
    fields(case, columns, options.directory)
    controls(case, options.directory, options.scheme)


if __name__ == "__main__":
    main()
