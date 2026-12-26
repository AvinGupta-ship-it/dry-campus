"""Sampling statistics for correlated time series."""

from __future__ import annotations

import numpy as np


def integral_time(x: np.ndarray, dt: float) -> float:
    """Integral time scale from the autocorrelation up to its first zero crossing."""
    a = np.asarray(x, dtype=float) - np.mean(x)
    n = len(a)
    if n < 4 or not np.any(a):
        return dt
    spectrum = np.fft.rfft(a, 2 * n)
    r = np.fft.irfft(spectrum * np.conj(spectrum))[:n] / (np.arange(n, 0, -1) * a.var())
    negative = np.flatnonzero(r <= 0)
    stop = int(negative[0]) if len(negative) else n // 4
    return dt * (0.5 + float(r[1:stop].sum()))


def mean_error(x: np.ndarray, dt: float, batches: int = 12) -> float:
    """Standard error of the mean: the larger of the batch-means and integral-time estimates."""
    a = np.asarray(x, dtype=float)
    if len(a) < 2 * batches:
        return float("nan")
    means = np.array([b.mean() for b in np.array_split(a, batches)])
    batch = means.std(ddof=1) / np.sqrt(batches)
    tau = integral_time(a, dt)
    spectral = a.std(ddof=1) * np.sqrt(2 * tau / (len(a) * dt))
    return float(max(batch, spectral))


def grid_convergence(
    fine: float, medium: float, coarse: float, ratio: float, safety: float = 1.25
) -> dict[str, float]:
    """Observed order, extrapolated value and grid convergence index of the medium grid (Roache, 1994).

    The order is limited to the interval [0.5, 2]; oscillatory sequences use order 1 and are flagged.
    """
    e21, e32 = medium - fine, coarse - medium
    oscillatory = e21 * e32 <= 0
    order = (
        1.0
        if oscillatory or e21 == 0
        else float(np.log(abs(e32 / e21)) / np.log(ratio))
    )
    order = float(np.clip(order, 0.5, 2.0))
    extrapolated = fine - e21 / (ratio**order - 1)
    index = safety * abs(e21) * ratio**order / (ratio**order - 1) / abs(medium)
    return {
        "order": order,
        "extrapolated": extrapolated,
        "gci_medium": index,
        "oscillatory": float(oscillatory),
    }
