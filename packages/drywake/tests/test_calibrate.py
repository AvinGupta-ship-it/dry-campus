import numpy as np
import pytest

from drywake.calibrate import (
    Prior,
    ensemble_sample,
    laplace_sd,
    maximum_a_posteriori,
    profile_interval,
    scores,
    student_t_loglik,
)


def test_student_t_density():
    from scipy.stats import t

    r = np.array([[0.1, -0.4, 2.0]])
    assert student_t_loglik(r, 0.5)[0] == pytest.approx(t.logpdf(r[0], 4, scale=0.5).sum())


def problem():
    rng = np.random.default_rng(0)
    x = np.linspace(1, 5, 40)
    y = np.log(2.0 * x**0.7) + 0.05 * rng.standard_normal(40)
    prior = Prior(("a", "b"), np.array([1.0, 1.0]), np.array([1.0, 1.0]), (np.array([0.05, 0.05]), np.array([20.0, 20.0])))
    model = lambda p: p[..., :1] + np.exp(p[..., 1:2]) * np.log(x)  # noqa: E731
    return x, y, prior, model


def test_sampler_map_and_laplace_agree():
    _, y, prior, model = problem()
    log_posterior = lambda p: np.where(
        np.isfinite(prior.logpdf(p)), prior.logpdf(p) + student_t_loglik(model(p) - y, 0.05), -np.inf
    )  # noqa: E731
    mode = maximum_a_posteriori(lambda p: (model(p) - y) / 0.05, prior, 5)
    assert np.exp(mode) == pytest.approx([2.0, 0.7], rel=0.05)
    chain = ensemble_sample(log_posterior, mode, 0.02, walkers=32, steps=4000, burn=500)
    assert chain.samples.mean(axis=0) == pytest.approx(mode, abs=0.02)
    sd = laplace_sd(lambda p: -float(log_posterior(p[None])[0]), mode)
    assert chain.samples.std(axis=0) == pytest.approx(sd, rel=0.2)
    assert chain.effective > 500


def test_profile_flags_an_unused_constant():
    _, y, prior, model = problem()
    bounds = (np.append(prior.bounds[0], 0.1), np.append(prior.bounds[1], 10.0))
    objective = lambda p: -float(student_t_loglik((model(p[None]) - y), 0.05)[0])  # noqa: E731
    mode = np.append(maximum_a_posteriori(lambda p: (model(p) - y) / 0.05, prior, 3), 0.0)
    assert profile_interval(objective, mode, 0, "a", bounds).identified
    unused = profile_interval(objective, mode, 2, "c", bounds)
    assert not unused.identified and unused.high / unused.low > 50


def test_scores():
    s = scores([1.0, 2.0, 5.0, 0.1], [1.0, 4.0, 2.0, 0.05])
    assert s["fac2"] == pytest.approx(2 / 3)
    assert s["n"] == 4
    assert scores([2.0, 3.0], [2.0, 3.0])["rmse_k"] == 0
