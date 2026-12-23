"""Numerical and observation-support regressions for the count likelihoods."""

import math

import numpy as np
import pytest

import growthpredict as gp
from growthpredict.counts import validate_count_observations


@pytest.mark.parametrize("method, power, expected", [
    (3, 1, 4.8977144837760156),
    (4, 2, 4.8928194305484394),
    (5, 1, 4.8977144837760156),
    (5, 2, 4.8928194305484394),
    (5, 1.6, 4.8976653794475092),
    (5, 5, .41985241672036166),
])
def test_high_count_likelihood_contrast(method, power, expected):
    # Independent 80-digit references. For each mean mu, substitute
    # m=mu**(2-power)/alpha in the log PMF and sum before differencing.
    y = np.tile([99800, 100200], 50)

    def nll(mu):
        return gp.growthObjectiveValue(np.full(y.shape, mu), y, method, 1e-8, power)

    assert 2 * (nll(100070) - nll(100000)) == pytest.approx(expected, abs=5e-6, rel=0)


@pytest.mark.parametrize("method", [1, 3, 4, 5])
def test_count_support_conditioning_and_exact_zeros(method):
    for bad in (-5, 1.5, np.inf, np.nan):
        with pytest.raises(gp.GrowthPredictError, match="InvalidCount.*row 2"):
            gp.growthObjectiveValue([.01, 1], [.01, bad], method, condition_on_first=True)
        with pytest.raises(gp.GrowthPredictError, match="InvalidCount.*row 2"):
            gp.growthAICcCountAdjustment(method, [.01, bad], 1)
    with pytest.raises(gp.GrowthPredictError, match="InvalidCount.*row 1"):
        gp.growthObjectiveValue([.01, 1], [.01, 0], method)
    assert gp.growthObjectiveValue([.01, 0], [.01, 0], method, condition_on_first=True) == 0
    assert gp.growthObjectiveValue([0], [0], method) == 0
    assert gp.growthObjectiveValue([0], [1], method) == math.inf
    assert gp.growthAICcCountAdjustment(method, [0, 1], 1, conditioned=False)[0] == 0


def test_signed_gaussian_observations_and_exact_zero_sse():
    validate_count_observations([-.25, -1, 0], 0)
    assert gp.growthObjectiveValue([1, 0], [1, 0], 0) == 0
    assert gp.growthObjectiveValue([1, 0], [1, -.25], 0) == .0625


def test_count_laws_keep_their_support_and_limits():
    mu = np.array([1e-8, .5, 255.99, 256, 256.01, 1e5])
    y = [0, 1, 256, 254, 255, 99800]
    for alpha in (1e-14, 1e-8, .005, 1, 1e4):
        for method, power in [(3, 1), (4, 2)]:
            expected = gp.growthObjectiveValue(mu, y, method, alpha)
            assert gp.growthObjectiveValue(mu, y, 5, alpha, power) == expected
    poisson = gp.growthObjectiveValue(mu, y, 1)
    for d in (.6, 1, 1.5, 2, 5):
        assert gp.growthObjectiveValue(mu, y, 5, 1e-40, d) == pytest.approx(poisson, abs=1e-8, rel=0)
    assert gp.growthObjectiveValue([1e-10], [1], 1) == pytest.approx(1e-10 - math.log(1e-10))


@pytest.mark.parametrize("dist", [1, 2, 3, 4, 5])
def test_zero_increments_generate_only_zero_counts(dist):
    samples = gp.AddErrorStructure([0, 1, 1], 2000, dist, 1.5, 1.3, rng=7, fixI0=0)
    assert np.all(samples[[0, 2]] == 0)
    assert samples[1].sum() > 0


def test_submilliscale_means_are_passed_to_noise_without_a_floor(monkeypatch):
    import growthpredict.noise as noise

    def inspect(rng, means, variances, n):
        np.testing.assert_array_equal(means, [1e-8, 0.])
        return np.zeros((means.size, n))

    monkeypatch.setattr(noise, "_negbin", inspect)
    for dist in (2, 3, 4, 5):
        gp.AddErrorStructure([1e-8, 1e-8], 1, dist, 1.5, 1.3, rng=7, fixI0=0)


def test_fractional_curve_cannot_be_fitted_with_poisson():
    # The exact-mean recovery fixture in test_K_bounds uses least squares.
    t = np.arange(12)
    y = np.diff(9 / (1 + (9 / 5 - 1) * np.exp(-0.6 * t)), prepend=0)
    with pytest.raises(gp.GrowthPredictError, match="InvalidCount.*row 2"):
        gp.fit_model(np.c_[t, y], gp.initialParams(y, gp.LM), 1, 3, 1,
                     gp.LM, 0, None, method1=1, rng=1)
