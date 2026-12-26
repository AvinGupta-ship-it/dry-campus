"""Gaussian-process term for the systematic error of the intake-layer model."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray

from .groups import array_froude, discharge_ratio
from .intake import oriented_extent
from .types import Array


def features(array: Array, wind_m_s: float, angle_deg: float = 0.0) -> list[float]:
    """Transformed inputs of the space-filling design."""
    along, across = oriented_extent(array, angle_deg)
    return [
        np.log(array_froude(array)),
        np.log(float(discharge_ratio(array, wind_m_s))),
        np.log(float(along) / array.intake_height_m),
        np.log(float(across) / float(along)),
        array.lane_width_m / 10.0,
        array.height_m / 10.0,
        abs(np.sin(np.deg2rad(angle_deg))),
    ]


@dataclass
class Discrepancy:
    """Matern-5/2 Gaussian process on ln(simulated / modelled) with one length scale per input."""

    model: Any
    mean: NDArray[np.float64]
    scale: NDArray[np.float64]

    @staticmethod
    def fit(
        x: NDArray[np.float64], log_ratio: NDArray[np.float64], noise: NDArray[np.float64], seed: int = 0
    ) -> Discrepancy:
        from sklearn.gaussian_process import GaussianProcessRegressor
        from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel

        mean, scale = x.mean(axis=0), x.std(axis=0) + 1e-9
        kernel = ConstantKernel(0.02, (1e-4, 1.0)) * Matern(np.ones(x.shape[1]), (0.3, 30.0), nu=2.5) + WhiteKernel(
            0.005, (1e-5, 0.2)
        )
        gp = GaussianProcessRegressor(kernel, alpha=noise**2, n_restarts_optimizer=8, random_state=seed)
        gp.fit((x - mean) / scale, log_ratio)
        return Discrepancy(gp, mean, scale)

    def predict(self, x: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Mean and standard deviation of the log ratio."""
        mean, sd = self.model.predict((x - self.mean) / self.scale, return_std=True)
        return np.asarray(mean), np.asarray(sd)
