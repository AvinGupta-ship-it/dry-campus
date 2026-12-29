"""Bayesian calibration: robust likelihood, ensemble sampler, identifiability."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import least_squares, minimize
from scipy.special import gammaln

from .errors import ConvergenceError

Vector = NDArray[np.float64]


def student_t_loglik(
    residual: NDArray[np.float64], scale: NDArray[np.float64] | float, dof: float = 4.0
) -> NDArray[np.float64]:
    """Sum over the last axis of Student-t log densities with ``scale`` broadcast against ``residual``."""
    z = residual / scale
    constant = gammaln((dof + 1) / 2) - gammaln(dof / 2) - 0.5 * np.log(dof * np.pi)
    return np.asarray(
        np.sum(constant - np.log(np.broadcast_to(scale, residual.shape)) - (dof + 1) / 2 * np.log1p(z**2 / dof), axis=-1)
    )


@dataclass(frozen=True)
class Prior:
    """Independent normal priors on the logarithm of each constant, truncated at ``bounds`` in natural units."""

    names: tuple[str, ...]
    center: Vector
    sd_ln: Vector
    bounds: tuple[Vector, Vector]

    def logpdf(self, theta: Vector) -> Vector:
        """``theta`` holds logarithms; shape (..., n)."""
        z = (theta - np.log(self.center)) / self.sd_ln
        inside = np.all((theta >= np.log(self.bounds[0])) & (theta <= np.log(self.bounds[1])), axis=-1)
        density: Vector = np.where(inside, -0.5 * np.sum(z**2, axis=-1), -np.inf)
        return density


@dataclass(frozen=True)
class Chain:
    """Posterior sample and diagnostics. ``samples`` holds logarithms, shape (draws, n)."""

    samples: Vector
    log_prob: Vector
    autocorrelation: float
    acceptance: float
    effective: float


def _autocorrelation(chains: Vector) -> float:
    """Integrated autocorrelation time, averaged over walkers, largest over parameters; shape (steps, walkers, n)."""
    steps, _, n = chains.shape
    worst = 1.0
    for p in range(n):
        x = chains[:, :, p] - chains[:, :, p].mean(axis=0)
        f = np.fft.rfft(x, 2 * steps, axis=0)
        rho = np.fft.irfft(f * np.conj(f), axis=0)[:steps].mean(axis=1)
        rho /= rho[0]
        tau = 2 * np.cumsum(rho) - 1
        window = np.flatnonzero(np.arange(steps) >= 5 * tau)
        worst = max(worst, float(tau[window[0]] if len(window) else tau[-1]))
    return worst


def ensemble_sample(
    log_prob: Callable[[Vector], Vector],
    start: Vector,
    spread: Vector | float = 0.05,
    walkers: int = 64,
    steps: int = 6000,
    burn: int = 1500,
    seed: int = 0,
    minimum_times: float = 50.0,
) -> Chain:
    """Ensemble sampler with a vectorized log density.

    One third of the updates are affine-invariant stretch moves (Goodman and Weare, 2010). The others move a walker by the
    scaled difference of two walkers of the other half, which crosses narrow ridges faster.
    """
    rng = np.random.default_rng(seed)
    n = len(start)
    x = start + spread * rng.standard_normal((walkers, n))
    lp = log_prob(x)
    for _ in range(100):
        bad = ~np.isfinite(lp)
        if not bad.any():
            break
        x[bad] = start + 0.3 * spread * rng.standard_normal((int(bad.sum()), n))
        lp[bad] = log_prob(x[bad])
    half = walkers // 2
    groups = (np.arange(half), np.arange(half, walkers))
    kept, probabilities, accepted = np.empty((steps, walkers, n)), np.empty((steps, walkers)), 0
    for step in range(-burn, steps):
        for active, other in (groups, groups[::-1]):
            partner = x[rng.choice(other, len(active))]
            if rng.random() < 1 / 3:
                z = (1 + rng.random(len(active))) ** 2 / 2
                proposal, weight = partner + z[:, None] * (x[active] - partner), (n - 1) * np.log(z)
            else:
                scale = 1.0 if rng.random() < 0.1 else 2.38 / np.sqrt(2 * n) * rng.uniform(0.5, 1.2)
                difference = partner - x[rng.choice(other, len(active))]
                proposal = x[active] + scale * difference + 1e-4 * rng.standard_normal((len(active), n))
                weight = np.zeros(len(active))
            new = log_prob(proposal)
            accept = np.log(rng.random(len(active))) < weight + new - lp[active]
            x[active[accept]], lp[active[accept]] = proposal[accept], new[accept]
            accepted += int(accept.sum()) if step >= 0 else 0
        if step >= 0:
            kept[step], probabilities[step] = x, lp
    tau = _autocorrelation(kept)
    if steps < minimum_times * tau:
        raise ConvergenceError(
            f"chain of {steps} steps is shorter than {minimum_times:g} autocorrelation times ({tau:.0f} steps)"
        )
    return Chain(kept.reshape(-1, n), probabilities.ravel(), tau, accepted / (steps * walkers), steps * walkers / tau)


def maximum_a_posteriori(residual: Callable[[Vector], Vector], prior: Prior, starts: int = 20, seed: int = 0) -> Vector:
    """Robust least squares from random starts; ``residual`` returns standardized residuals for one parameter vector."""
    rng = np.random.default_rng(seed)
    low, high = np.log(prior.bounds[0]), np.log(prior.bounds[1])
    centre = np.log(prior.center)

    def full(theta: Vector) -> Vector:
        r = residual(theta)
        robust = np.sign(r) * np.sqrt(5 * np.log1p(r**2 / 4))
        return np.concatenate([robust, (theta - centre) / prior.sd_ln])

    best = None
    for s in range(starts):
        first = centre if s == 0 else np.clip(centre + prior.sd_ln * rng.standard_normal(len(centre)), low, high)
        fit = least_squares(full, np.clip(first, low + 1e-9, high - 1e-9), bounds=(low, high), max_nfev=400)
        best = fit if best is None or fit.cost < best.cost else best
    if best is None:
        raise ConvergenceError("no start converged")
    return np.asarray(best.x)


def laplace_sd(negative_log_posterior: Callable[[Vector], float], mode: Vector, step: float = 1e-2) -> Vector:
    """Standard deviations from the inverse Hessian at the mode."""
    n = len(mode)
    hessian = np.empty((n, n))
    unit = np.eye(n) * step
    for i in range(n):
        for j in range(i, n):
            f = negative_log_posterior
            value = (
                f(mode + unit[i] + unit[j])
                - f(mode + unit[i] - unit[j])
                - f(mode - unit[i] + unit[j])
                + f(mode - unit[i] - unit[j])
            ) / (4 * step**2)
            hessian[i, j] = hessian[j, i] = value
    covariance = np.linalg.pinv(hessian)
    deviation: Vector = np.sqrt(np.clip(np.diag(covariance), 0, None))
    return deviation


@dataclass(frozen=True)
class ProfileInterval:
    """Profile-likelihood interval of one constant in natural units."""

    name: str
    low: float
    high: float
    identified: bool


def profile_interval(
    negative_log_likelihood: Callable[[Vector], float],
    mode: Vector,
    index: int,
    name: str,
    bounds: tuple[Vector, Vector],
    drop: float = 1.92,
    span: float = 5.0,
    points: int = 25,
) -> ProfileInterval:
    """Range over which the profiled likelihood stays within ``drop`` of its maximum.

    A constant is identified when the range spans less than a factor of ``span``.
    """
    others = [i for i in range(len(mode)) if i != index]
    low, high = np.log(bounds[0]), np.log(bounds[1])
    best = negative_log_likelihood(mode)
    limits = []
    for direction, stop in ((-1.0, low[index]), (1.0, high[index])):
        guess, edge, inside = mode[others].copy(), float(mode[index]), 0.0
        for value in np.linspace(mode[index], stop, points)[1:]:

            def objective(free: Vector, fixed: float = float(value)) -> float:
                theta = mode.copy()
                theta[others], theta[index] = free, fixed
                if np.any(theta < low) or np.any(theta > high):
                    return 1e9
                return negative_log_likelihood(theta)

            fit = minimize(objective, guess, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-3, "fatol": 1e-3})
            excess = float(fit.fun - best)
            if excess > drop:
                edge += (float(value) - edge) * (drop - inside) / (excess - inside)
                break
            guess, edge, inside = fit.x, float(value), excess
        limits.append(edge)
        del direction
    lo, hi = float(np.exp(limits[0])), float(np.exp(limits[1]))
    return ProfileInterval(name, lo, hi, hi / lo < span)


def scores(predicted: Sequence[float], observed: Sequence[float], floor: float = 0.3) -> dict[str, float]:
    """Performance measures. Pairs with observations below ``floor`` count only toward the error in kelvin."""
    p, o = np.asarray(predicted, dtype=float), np.asarray(observed, dtype=float)
    keep = (o >= floor) & (p > 0)
    ratio = p[keep] / o[keep]
    return {
        "n": float(len(o)),
        "rmse_k": float(np.sqrt(np.mean((p - o) ** 2))),
        "mean_observed_k": float(o.mean()),
        "fac2": float(np.mean((ratio >= 0.5) & (ratio <= 2.0))),
        "fractional_bias": float(2 * (p.mean() - o.mean()) / (p.mean() + o.mean())),
        "geometric_bias": float(np.exp(np.mean(np.log(ratio)))),
        "nmse": float(np.mean((p - o) ** 2) / (p.mean() * o.mean())),
        "rms_ln": float(np.sqrt(np.mean(np.log(ratio) ** 2))),
    }
