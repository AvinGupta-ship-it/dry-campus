"""Buildings, heat-rejection arrays and their representation on the grid."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np

from .errors import CaseError
from .grid import Grid

RHO_CP = 1107.0  # J m-3 K-1, air at 313 K and 100 kPa


@dataclass(frozen=True)
class Building:
    """Solid block. ``x_m`` and ``y_m`` give the plan centre; ``angle_deg`` rotates it about that centre."""

    x_m: float
    y_m: float
    length_m: float
    width_m: float
    height_m: float
    angle_deg: float = 0.0


@dataclass(frozen=True)
class Compound:
    """Array of parallel unit strips separated by lanes.

    Strips are ``strip_m`` wide in the local x direction and span ``width_m`` in local y. The plan area used for
    ``heat_density_w_m2`` is ``length_m`` times ``width_m`` with ``length_m`` a whole number of pitches. Air enters
    each unit at its base, is heated by ``air_rise_k`` and leaves upward. With ``intake="deck"`` the casing is a
    raised platform and air is drawn from the open space below it.
    """

    x_m: float
    y_m: float
    length_m: float
    width_m: float
    heat_density_w_m2: float
    air_rise_k: float = 12.0
    strip_m: float = 4.5
    lane_m: float = 4.5
    base_m: float = 0.0
    intake_m: float = 1.5
    casing_m: float = 1.5
    angle_deg: float = 0.0
    intake: Literal["side", "deck"] = "side"
    screen_m: float = 0.0
    unit_length_m: float = 12.0

    @property
    def pitch_m(self) -> float:
        return self.strip_m + self.lane_m

    @property
    def rows(self) -> int:
        return max(1, round(self.length_m / self.pitch_m))

    @property
    def area_m2(self) -> float:
        return self.rows * self.pitch_m * self.width_m

    @property
    def heat_w(self) -> float:
        return self.heat_density_w_m2 * self.area_m2

    @property
    def discharge_fraction(self) -> float:
        return self.strip_m / self.pitch_m

    @property
    def airflow_m3_s(self) -> float:
        return self.heat_w / (RHO_CP * self.air_rise_k)

    @property
    def discharge_m_s(self) -> float:
        return self.airflow_m3_s / (self.discharge_fraction * self.area_m2)


@dataclass(frozen=True)
class SurfaceSource:
    """Buoyant release spread uniformly over the outer faces and roof of a building, without added momentum."""

    building: int
    heat_w: float
    roof: bool = True
    walls: bool = True


@dataclass
class Raster:
    """Grid representation passed to the kernel."""

    cell_type: np.ndarray
    w_unit: np.ndarray
    source_index: np.ndarray
    source_rate: np.ndarray
    probe_index: np.ndarray
    probe_array: np.ndarray
    probe_unit: np.ndarray
    heat_k_m3_s: float
    array_masks: list[np.ndarray]


def _local(
    grid: Grid, x0: float, y0: float, angle_deg: float
) -> tuple[np.ndarray, np.ndarray]:
    """Plan coordinates of cell centres in the frame of a rotated object. Shapes are (ny, nx)."""
    a = np.deg2rad(angle_deg)
    dx, dy = np.meshgrid(grid.x - x0, grid.y - y0)
    return dx * np.cos(a) + dy * np.sin(a), -dx * np.sin(a) + dy * np.cos(a)


def _layers(grid: Grid, low: float, high: float) -> np.ndarray:
    """Indices of cells whose centres lie between two heights."""
    return np.flatnonzero((grid.z > low) & (grid.z < high))


def rasterize(
    grid: Grid,
    buildings: tuple[Building, ...],
    arrays: tuple[Compound, ...],
    releases: tuple[SurfaceSource, ...] = (),
) -> Raster:
    """Convert buildings, arrays and surface releases to cell types, sources and probes."""
    kind = np.zeros(grid.shape, dtype=np.uint8)
    speed = np.zeros(grid.shape, dtype=np.float32)
    rate = np.zeros(grid.shape, dtype=np.float64)
    footprints = []
    for b in buildings:
        lx, ly = _local(grid, b.x_m, b.y_m, b.angle_deg)
        plan = (np.abs(lx) < b.length_m / 2) & (np.abs(ly) < b.width_m / 2)
        layers = _layers(grid, 0.0, b.height_m)
        if not plan.any() or not len(layers):
            raise CaseError("a building is not resolved on the grid")
        kind[np.ix_(layers, np.arange(grid.ny), np.arange(grid.nx))] |= plan.astype(
            np.uint8
        )
        footprints.append(plan)

    probes, owner, unit, heat, masks = [], [], [], 0.0, []
    column = grid.dx_m**2
    for number, a in enumerate(arrays):
        lx, ly = _local(grid, a.x_m, a.y_m, a.angle_deg)
        along = lx + a.rows * a.pitch_m / 2
        inside = (
            (along >= 0) & (along < a.rows * a.pitch_m) & (np.abs(ly) < a.width_m / 2)
        )
        strip = inside & (np.mod(along, a.pitch_m) < a.strip_m - 1e-9)
        masks.append(inside)
        low = _layers(grid, a.base_m, a.base_m + a.intake_m)
        cas = _layers(grid, a.base_m + a.intake_m, a.base_m + a.intake_m + a.casing_m)
        if a.intake == "deck":
            cas = _layers(grid, a.base_m, a.base_m + a.casing_m)
            low = np.arange(max(0, cas[0] - 1), cas[0]) if len(cas) else cas
        if not strip.any() or not len(low) or not len(cas):
            raise CaseError("an array is not resolved on the grid")
        if (
            a.strip_m < 2 * grid.dx_m - 1e-9
            or a.lane_m < 2 * grid.dx_m - 1e-9
            and a.lane_m > 0
        ):
            raise CaseError("strips and lanes need at least two cells")
        w = a.airflow_m3_s / (strip.sum() * column)
        depth = grid.dz[cas].sum()
        for k in cas:
            if (kind[k][strip] != 0).any():
                raise CaseError("an array overlaps a building or another array")
            kind[k][strip] = 2
            speed[k][strip] = w
            rate[k][strip] += w * a.air_rise_k / depth
        if a.screen_m > 0:
            ring = (
                (np.abs(lx) < a.rows * a.pitch_m / 2 + grid.dx_m)
                & (np.abs(ly) < a.width_m / 2 + grid.dx_m)
                & ~inside
            )
            start = cas[0] if a.intake == "deck" else cas[-1] + 1
            for k in _layers(
                grid, grid.z_face[start], grid.z_face[cas[-1] + 1] + a.screen_m
            ):
                kind[k][ring] = 1
        j, i = np.nonzero(strip)
        probes.append(
            np.ravel_multi_index((np.full(len(i), low[-1]), j, i), grid.shape)
        )
        owner.append(np.full(len(i), number))
        row = np.floor(along[strip] / a.pitch_m).astype(int)
        segment = np.floor((ly[strip] + a.width_m / 2) / a.unit_length_m).astype(int)
        unit.append(row * 10_000 + segment)
        heat += a.heat_w / RHO_CP

    for r in releases:
        plan, b = footprints[r.building], buildings[r.building]
        solid = np.zeros(grid.shape, dtype=bool)
        solid[_layers(grid, 0.0, b.height_m)] = plan
        skin = np.zeros(grid.shape, dtype=float)
        volume = np.broadcast_to(grid.dz[:, None, None] * column, grid.shape)
        if r.walls:
            for axis, step in ((1, 1), (1, -1), (2, 1), (2, -1)):
                side = np.roll(solid, step, axis=axis) & ~solid & (kind == 0)
                skin += side * grid.dz[:, None, None] * grid.dx_m
        if r.roof:
            lid = np.zeros_like(solid)
            lid[1:] = solid[:-1] & ~solid[1:] & (kind[1:] == 0)
            skin += lid * column
        rate += r.heat_w / RHO_CP * skin / skin.sum() / volume
        heat += r.heat_w / RHO_CP

    index = np.flatnonzero(rate)
    return Raster(
        cell_type=kind,
        w_unit=speed,
        source_index=index.astype(np.int64),
        source_rate=rate.ravel()[index].astype(np.float32),
        probe_index=np.concatenate(probes).astype(np.int64)
        if probes
        else np.zeros(0, np.int64),
        probe_array=np.concatenate(owner).astype(np.int32)
        if owner
        else np.zeros(0, np.int32),
        probe_unit=np.concatenate(unit).astype(np.int64)
        if unit
        else np.zeros(0, np.int64),
        heat_k_m3_s=heat,
        array_masks=masks,
    )
