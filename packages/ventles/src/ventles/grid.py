"""Computational grid."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .errors import CaseError


def good_size(n: int) -> int:
    """Smallest even integer not below ``n`` whose prime factors are 2, 3 and 5."""
    n = max(2, n + n % 2)
    while True:
        m = n
        for p in (2, 3, 5):
            while m % p == 0:
                m //= p
        if m == 1:
            return n
        n += 2


@dataclass(frozen=True)
class Grid:
    """Uniform horizontal spacing; vertical spacing uniform to ``z_uniform`` and then stretched.

    ``length_m`` and ``width_m`` are rounded up so that the transforms are efficient.
    """

    length_m: float
    width_m: float
    height_m: float
    dx_m: float
    dz_m: float
    z_uniform_m: float = 25.0
    stretch: float = 1.07
    dz_max_m: float = 12.0
    nx: int = field(init=False)
    ny: int = field(init=False)
    z_face: np.ndarray = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if min(self.length_m, self.width_m, self.height_m, self.dx_m, self.dz_m) <= 0:
            raise CaseError("grid dimensions must be positive")
        if not 1.0 <= self.stretch <= 1.12:
            raise CaseError("vertical stretching must lie between 1 and 1.12 per cell")
        faces, d = [0.0], self.dz_m
        while faces[-1] < self.height_m:
            faces.append(faces[-1] + d)
            if faces[-1] >= self.z_uniform_m:
                d = min(d * self.stretch, max(self.dz_max_m, self.dz_m))
        object.__setattr__(
            self, "nx", good_size(int(np.ceil(self.length_m / self.dx_m - 1e-9)))
        )
        object.__setattr__(
            self, "ny", good_size(int(np.ceil(self.width_m / self.dx_m - 1e-9)))
        )
        object.__setattr__(self, "z_face", np.asarray(faces))

    @property
    def nz(self) -> int:
        return len(self.z_face) - 1

    @property
    def shape(self) -> tuple[int, int, int]:
        return self.nz, self.ny, self.nx

    @property
    def cells(self) -> int:
        return self.nx * self.ny * self.nz

    @property
    def x(self) -> np.ndarray:
        return (np.arange(self.nx) + 0.5) * self.dx_m

    @property
    def y(self) -> np.ndarray:
        return (np.arange(self.ny) + 0.5) * self.dx_m

    @property
    def z(self) -> np.ndarray:
        return 0.5 * (self.z_face[1:] + self.z_face[:-1])

    @property
    def dz(self) -> np.ndarray:
        return np.diff(self.z_face)
