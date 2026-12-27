"""Rise at every block of a campus."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from numpy.typing import NDArray

from .intake import IntakeClosure, mean_rise, oriented_extent
from .types import Ambient, Block, Campus
from .wake import Superposition, WakeClosure, wake_rise


def wind_frame(campus: Campus, wind_from_deg: float) -> NDArray[np.float64]:
    """Block centres in coordinates along and across the wind. ``wind_from_deg`` is the meteorological direction."""
    a = np.deg2rad(wind_from_deg)
    east, north = np.array([[b.east_m, b.north_m] for b in campus.blocks]).T
    return np.stack([-(east * np.sin(a) + north * np.cos(a)), -east * np.cos(a) + north * np.sin(a)], axis=1)


def relative_angle(block: Block, wind_from_deg: float) -> float:
    """Angle between the wind and the length axis of a block, folded to [0, 90] degrees."""
    angle = abs((wind_from_deg - block.bearing_deg) % 180.0)
    return min(angle, 180.0 - angle)


def influence(
    campus: Campus, ambient: Ambient, wake: WakeClosure | None = None, superposition: Superposition = "pooled"
) -> NDArray[np.float64]:
    """Matrix of warming at block i caused by block j, K. ``ambient.direction_deg`` is the direction the wind comes from."""
    n = len(campus.blocks)
    where = wind_frame(campus, ambient.direction_deg)
    angles = [relative_angle(b, ambient.direction_deg) for b in campus.blocks]
    extent = [oriented_extent(b.array, a) for b, a in zip(campus.blocks, angles, strict=True)]
    edge = np.array([where[j, 0] + extent[j][0] / 2 for j in range(n)])
    out = np.zeros((n, n))
    for i in range(n):
        upwind = [j for j in range(n) if j != i and where[i, 0] - edge[j] > 0]
        for j in upwind:
            gain = 1.0
            if superposition == "pooled":
                flux = [
                    campus.blocks[m].array.heat_w
                    for m in upwind
                    if abs(where[m, 1] - where[j, 1]) < (extent[m][1] + extent[j][1]) / 2
                ]
                gain = sum(flux) / campus.blocks[j].array.heat_w
            local = replace(ambient, direction_deg=angles[j])
            out[i, j] = float(
                wake_rise(
                    campus.blocks[j].array,
                    local,
                    where[i, 0] - edge[j],
                    where[i, 1] - where[j, 1],
                    wake,
                    buoyancy_scale=gain,
                )
            )
    return out


def campus_rise(
    campus: Campus,
    ambient: Ambient,
    closure: IntakeClosure | None = None,
    wake: WakeClosure | None = None,
    superposition: Superposition = "pooled",
) -> NDArray[np.float64]:
    """Mean intake rise of every block: its own recirculation plus the warming from blocks upwind."""
    own = np.array(
        [
            float(mean_rise(b.array, ambient.wind_m_s, closure, relative_angle(b, ambient.direction_deg)))
            for b in campus.blocks
        ]
    )
    total: NDArray[np.float64] = own + influence(campus, ambient, wake, superposition).sum(axis=1)
    return total


def heat_weighted_rise(
    campus: Campus,
    ambient: Ambient,
    closure: IntakeClosure | None = None,
    wake: WakeClosure | None = None,
    superposition: Superposition = "pooled",
) -> float:
    """Rise averaged over the campus with block heat as weight."""
    heat = np.array([b.array.heat_w for b in campus.blocks])
    return float(np.average(campus_rise(campus, ambient, closure, wake, superposition), weights=heat))
