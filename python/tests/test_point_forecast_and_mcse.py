"""v1.2.0 alignment with QuantDiffForecast: the point forecast scored by MAE and MSE, the Monte
Carlo standard errors of the interval limits, the guarded SCI, the AICc sample-size rule and the
choice of local solver. The first four blocks use the numbers of tests/testPointForecastAndMCSE.m."""

import math

import numpy as np
import pytest

import growthpredict as gp
from growthpredict import GrowthPredictError, fit_model, getAICc, initialParams
from growthpredict.metrics import computeforecastperformance, computeQuantiles, forecastScoresByHorizon


def test_point_forecast_is_the_issued_predictive_median():
    model = np.array([[5, 6, 7], [0, 2, 4], [5, 6, 7]], dtype=float)        # no observation noise
    predictive = np.array([[-3, -1, 1], [-4, -2, 1], [10, 12, 15]], dtype=float)
    obs = np.array([[1, 3], [2, 1], [3, 4]], dtype=float)
    cal = obs[:1]
    point = gp.pointForecast(predictive)
    assert point.shape == (3, 1) and point.ravel().tolist() == [0, 0, 12]
    _, qf, _ = computeQuantiles(cal, predictive, 2)
    np.testing.assert_array_equal(point[1:, 0], qf[:, 11])                  # the 0.50 quantile that is issued
    perf = computeforecastperformance(cal, obs, point, predictive, 2)
    np.testing.assert_allclose(perf[7][:, 1], [1, 4.5], atol=1e-12)         # MAE through leads 1 and 2
    np.testing.assert_allclose(perf[6][:, 1], [1, 32.5], atol=1e-12)        # MSE
    np.testing.assert_allclose(perf[5][:, 1], np.sqrt([1, 32.5]), atol=1e-12)
    # the former convention (median of the model trajectories) gives other errors
    old = computeforecastperformance(cal, obs, model, predictive, 2)
    np.testing.assert_allclose(old[7][:, 1], [1, 1.5], atol=1e-12)


def test_scores_by_horizon_use_the_point_forecast_of_each_step():
    y = np.array([3, 5, 4, 6, 8, 7, 9, 12, 10, 13, 15, 14], dtype=float)
    n, h = 10, 2
    data = np.column_stack([np.arange(y.size), y])
    noisy = np.vstack([np.tile(y[:n, None], (1, 5)), [[10, 11, 12, 13, 14], [11, 13, 15, 17, 19]]])
    S, _ = forecastScoresByHorizon(data[:n], data, gp.pointForecast(noisy), noisy, h, 1)
    rows = S[S[:, 0] == 1]
    np.testing.assert_array_equal(rows[:, 8], np.abs(y[n:n + h] - [12, 15]))
    np.testing.assert_allclose(rows[:, 2], np.cumsum(rows[:, 8]) / np.arange(1, h + 1), atol=1e-12)


def test_interval_log_width_needs_positive_limits():
    w = gp.intervalLogWidth([0, 1, -1, 2, 1], [1, 10, 2, 2, 0])
    assert np.isnan(w[[0, 2, 4]]).all() and math.isclose(w[1], 1) and w[3] == 0


def test_quantile_mcse():
    r = np.random.default_rng(7)
    M = 400
    P = np.column_stack([r.standard_normal(M), np.exp(r.standard_normal(M)), np.ones(M), np.full(M, np.nan)])
    expected = gp.rng(11).random(3)
    gp.rng(11)
    lo, hi, sci = gp.quantileMCSE(P, 500)
    np.testing.assert_array_equal(gp.utils.get_rng().random(3), expected)   # the toolbox stream is not advanced
    again = gp.quantileMCSE(P, 500)
    for a, b in zip((lo, hi, sci), again):
        np.testing.assert_array_equal(a, b)                                 # repeatable
    assert np.isnan(np.r_[lo[2:], hi[2:], sci[2:]]).all()                   # fixed and missing columns
    assert np.isnan(sci[0]) and sci[1] > 0                                  # limits of opposite sign: no log width
    # large-sample value for the 2.5% quantile of a standard normal sample: 0.134
    assert 0.05 < lo[0] < 0.35 and 0.05 < hi[0] < 0.35
    # it exceeds the standard error of the bootstrap mean, the former MCSE column
    assert lo[0] > 2 * np.std(P[:, 0], ddof=1) / np.sqrt(M)
    # an independent resampling gives the same value within its own Monte Carlo error
    x = P[:, 0]
    q = np.array([gp.quantile(x[r.integers(0, M, M)], 0.025) for _ in range(2000)])
    assert abs(lo[0] / np.std(q, ddof=1) - 1) < 0.15
    assert all(np.isnan(a).all() for a in gp.quantileMCSE(P[:1], 500))      # one draw: not defined


def test_aicc_stops_with_too_few_informative_observations():
    assert math.isfinite(getAICc(0, 0, 1, 1, 10.0, 7)[0])
    for args in ((0, 0, 1, 1, 10.0, 6), (3, 3, 1, 1, 10.0, 6, 0, 4)):
        with pytest.raises(GrowthPredictError) as e:
            getAICc(*args)
        assert e.value.identifier == "GrowthPredict:getAICc:tooFewData"


def test_local_solver_can_be_selected(mpox):
    data1 = mpox[:20, :]
    params0 = initialParams(data1[:, 1], 1)
    fits = {}
    for algorithm in ("SLSQP", "L-BFGS-B"):
        gp.rng(1)
        fits[algorithm] = fit_model(data1, params0, 1, 10, 1, 1, 0, {"optimOptions": {"Algorithm": algorithm}}, method1=0)
        assert fits[algorithm].flagg > 0
    # on the default log scale both solvers reach the same least-squares optimum
    np.testing.assert_allclose(fits["L-BFGS-B"].fval, fits["SLSQP"].fval, rtol=1e-5)
    np.testing.assert_allclose(fits["L-BFGS-B"].P[[0, 1, 3]], fits["SLSQP"].P[[0, 1, 3]], rtol=1e-2)
    gp.rng(1)
    default = fit_model(data1, params0, 1, 10, 1, 1, 0, None, method1=0)
    assert default.fval == fits["SLSQP"].fval                              # SLSQP remains the default
    with pytest.raises(GrowthPredictError) as e:
        fit_model(data1, params0, 1, 2, 1, 1, 0, {"optimOptions": {"Algorithm": "newton"}}, method1=0)
    assert e.value.identifier == "GrowthPredict:fit_model:Algorithm"
