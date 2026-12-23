"""Regression checks for latent saturation levels, including bootstrap refits."""

import numpy as np
import pytest
from scipy.io import loadmat

import growthpredict as gp


COUNTS = np.array([5, 4, 6, 9, 10, 9, 5, 3, 1, 2, 1, 3, 2], dtype=float)


def _fit(y, flag=gp.LM, fixed=1, **opts):
    data = np.column_stack((np.arange(len(y)), y))
    return gp.fit_model(data, gp.initialParams(y, flag), fixed, 3, 1, flag, 0,
                        opts, method1=1, rng=1)


@pytest.mark.parametrize("flag", [gp.GLM, gp.GRM, gp.LM, gp.RICH])
@pytest.mark.parametrize("fixed", [0, 1])
def test_saturation_domain_and_starts(flag, fixed):
    fit = _fit(COUNTS, flag, fixed)
    d = fit.fitDiagnostics
    margin = 1e-6 * max(1, d.LB[4])
    assert d.LB[3] == pytest.approx(d.LB[4] + margin, abs=1e-10)
    assert d.UB[4] == (5 if fixed else 25)
    assert d.conditionOnFirst == bool(fixed)
    points = np.vstack([d.seed, fit.initialguess, fit.P])
    assert np.all(points[:, 3] >= points[:, 4] + margin - 1e-10)
    assert np.all(points[:, 3] <= d.UB[3] + 1e-8)


@pytest.mark.parametrize("counts, expected_k", [
    (COUNTS, 57.4265),
    (np.array([2, 1, 2, 3, 2, 1, 1, 0, 1, 1, 0, 1]), 14.5147),
])
def test_poisson_can_fit_below_total_and_twenty(counts, expected_k):
    # Independent reference from minimizing the Poisson NLL using increments
    # of C(t) = K / (1 + (K/C0 - 1) exp(-rt)) with C0 = counts[0].
    observed = _fit(counts)
    old = _fit(counts, kBoundMode="legacy")
    assert observed.P[3] == pytest.approx(expected_k, rel=2e-3)
    assert observed.P[3] < counts.sum()
    assert old.fitDiagnostics.LB[3] == max(20, counts.sum())
    assert old.P[3] == pytest.approx(old.fitDiagnostics.LB[3], rel=1e-5)
    assert observed.fval < old.fval


@pytest.mark.parametrize("logscale", [False, True])
@pytest.mark.parametrize("fixed_k", [False, True])
def test_supplied_bounds_are_physical_with_free_initial_state(logscale, fixed_k):
    t = np.arange(12)
    y = np.diff(9 / (1 + (9 / 5 - 1) * np.exp(-0.6 * t)), prepend=0)
    # Both boxes overlap the region I0 >= K. Every evaluated start must be
    # feasible, even with a fixed K and an initial-state upper bound above it.
    lower = [0.1, 1, 1, 9 if fixed_k else 4, 2, 0, 0]
    upper = [1.5, 1, 1, 9 if fixed_k else 12, 10, 0, 0]
    # These are exact, fractional means. Use least squares for this
    # deterministic recovery fixture. Poisson observations must be counts.
    fit = gp.fit_model(np.column_stack((t, y)), gp.initialParams(y, gp.LM), 0, 3, 1,
                       gp.LM, 0, dict(LB=lower, UB=upper, logscale=logscale),
                       method1=0, rng=1)
    points = np.vstack([fit.initialguess, fit.P])
    assert np.all(points[:, 3] > points[:, 4])
    assert np.all(points >= np.array(lower) - 1e-10)
    assert np.all(points <= np.array(upper) + 1e-10)
    assert fit.fitDiagnostics.nFree == (2 if fixed_k else 3)
    assert fit.P[3] == pytest.approx(9, abs=0.025)
    assert fit.P[4] == pytest.approx(5, abs=0.025)


def test_reject_impossible_domain_and_unknown_policy():
    with pytest.raises(gp.GrowthPredictError):
        _fit(COUNTS, fixed=0, LB=[.1, 1, 1, 4, 5, 0, 0], UB=[1, 1, 1, 5, 8, 0, 0])
    with pytest.raises(gp.GrowthPredictError):
        _fit(COUNTS, kBoundMode="unknown")


@pytest.mark.parametrize("fixed", [0, 1])
@pytest.mark.parametrize("mode", ["latent", "legacy"])
def test_runner_exports_physical_k_per_refit(tmp_path, fixed, mode):
    np.savetxt(tmp_path / "counts.txt", np.c_[np.arange(len(COUNTS)), COUNTS])
    opts = gp.options_forecast_pois().replace(cadfilename1="counts", flag1=gp.LM,
                                              fixI0=fixed, numstartpoints=3, B=6)
    gp.Run_Forecasting_GrowthModels(
        1, 1, len(COUNTS), 2, opts, {"kBoundMode": mode}, input_dir=tmp_path,
        output_dir=tmp_path, plot=False, verbose=False, rng=np.random.default_rng(7))
    w = loadmat(next(tmp_path.glob("Forecast-growthModel-*.mat")), squeeze_me=True)
    k, i0 = w["Phatss_model1"][:, 3:5].T
    if fixed:
        np.testing.assert_allclose(i0, COUNTS[0])
    else:
        assert np.ptp(i0) > 0.01
    if mode == "latent":
        assert np.all(k > i0)
        assert np.min(k) < COUNTS.sum()
        margin = 1e-6 * np.maximum(1, w["bootLB"][:, 4])
        np.testing.assert_allclose(w["bootLB"][:, 3], i0 + margin, rtol=0, atol=1e-9)
    else:
        np.testing.assert_allclose(w["bootLB"][:, 3], COUNTS.sum())
        assert np.min(k) >= COUNTS.sum() - 1e-9
    np.testing.assert_allclose(w["param_K"][1:], np.quantile(k, [.025, .975], method="hazen"))
