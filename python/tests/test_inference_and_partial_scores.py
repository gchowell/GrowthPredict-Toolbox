"""Conditions, free-parameter penalties and delayed forecast verification."""
import numpy as np
import pytest
from scipy.io import loadmat
from scipy.stats import nbinom, poisson

import growthpredict as gp
from growthpredict.utils import load_timeseries


@pytest.mark.parametrize("method", [1, 3, 4, 5])
@pytest.mark.parametrize("fixed", [False, True])
def test_count_objective_against_probability_mass(method, fixed):
    t = np.arange(12.)
    z = np.array([.2, 1, 1, 1000, 14, 1.6, 1.3])
    y = np.array([14, 2, 5, 7, 9, 7, 12, 5, 10, 11, 8, 6])
    f, curve, _ = gp.growthObjective(z, t, y, 3, method, full_output=True,
                                     condition_on_first=fixed)
    adj, info = gp.growthAICcCountAdjustment(method, y, fixed)
    mu = curve[int(fixed):]
    obs = y[int(fixed):]
    if method == 1:
        lp = poisson.logpmf(obs, mu)
    else:
        power = {3: 1., 4: 2., 5: z[6]}[method]
        size = mu ** (2 - power) / z[5]
        lp = nbinom.logpmf(obs, size, size / (mu + size))
    assert info.nInformative == len(obs)
    assert f + adj == pytest.approx(-lp.sum())


def test_mpox_dispersion_and_bootstrap(tmp_path):
    o = gp.options_forecast_nb().replace(B=4, numstartpoints=12)
    gp.Run_Forecasting_GrowthModels(1, 1, 20, 4, o, plot=False, verbose=False,
                                    output_dir=tmp_path, rng=np.random.default_rng(111))
    w = loadmat(next(tmp_path.glob("Forecast-growthModel-*.mat")), squeeze_me=True)
    z = w["P_model1d"]
    assert z[5] == pytest.approx(16.93, abs=.15)
    y = load_timeseries(o.cadfilename1)[0][:20, 1]
    mu = w["fitcurve_model1d"][1:]
    size = mu / z[5]
    nll = -nbinom.logpmf(y[1:], size, 1 / (1 + z[5])).sum()
    assert w["part1"] == pytest.approx(2*nll)
    assert w["Phatss_model1"].shape == (4, 7)


def test_fixed_r_and_partial_runner(tmp_path):
    o = gp.options_forecast().replace(B=3, numstartpoints=2)
    y = load_timeseries(o.cadfilename1)[0][:22]
    np.savetxt(tmp_path / "partial.txt", y)
    o = o.replace(cadfilename1="partial")
    a, _, scores, _ = gp.Run_Forecasting_GrowthModels(
        1, 1, 20, 4, o, {"rBounds": [1.73, 1.73]}, input_dir=tmp_path,
        output_dir=tmp_path, plot=False, verbose=False, return_scores=True,
        rng=np.random.default_rng(1))
    assert a[0, 4] == 3
    assert a[0, 3] == pytest.approx(7.6)
    assert np.isfinite(scores[[0, 1, 4, 5], 6]).all()
    assert np.isnan(scores[[2, 3, 6, 7], 6]).all()
    w = loadmat(next(tmp_path.glob("Forecast-growthModel-*.mat")), squeeze_me=True)
    assert w["quantilesf"].shape == (4, 23)
    assert np.all(w["quantilesf"][:, 11] > 0)
    assert np.isnan(w["WISFS_model1"][-1, 1])


def test_scores_with_delayed_lead():
    cal = np.column_stack([np.arange(10), np.arange(10.) + 1])
    obs = np.vstack([cal, [10, 18], [11, np.nan], [12, 30]])
    curves = np.tile(np.r_[cal[:, 1], 20, 25, 27, 31][:, None], (1, 12))
    _, wis, _, issued = gp.computeWIS(cal, obs, curves, 4)
    np.testing.assert_array_equal(issued[:, 11], [20, 25, 27, 31])
    np.testing.assert_allclose(wis[:, 1], [2, np.nan, np.nan, np.nan])
    by, _ = gp.forecastScoresByHorizon(cal, obs, curves, curves, 4)
    np.testing.assert_allclose(by[4:, 10], [2, np.nan, 3, np.nan])
    summary, _ = gp.forecastSummaryByHorizon(np.c_[np.ones(8), by], 4)
    model = summary[summary[:, 0] == 1]
    np.testing.assert_allclose(model[:, 10], [2, np.nan, 3, np.nan])
    assert model[2, 2] == 0  # no complete three-lead window yet


def test_conditional_nb5_extreme_shapes():
    # At mu=.5 the NB is at its Poisson limit. At mu=10 the probability
    # of exactly one case approaches the tiny shape parameter.
    f = gp.growthObjectiveValue([14, .5, 10], [14, 4, 1], 5, 1e-4, 450,
                                condition_on_first=True)
    expected = .5 - 4*np.log(.5) + np.log(1e-4) + 448*np.log(10)
    assert f == pytest.approx(expected, abs=1e-9)


def test_estimated_initial_state_preserves_zero(tmp_path):
    o = gp.options_forecast().replace(flag1=5, method1=1, fixI0=0, B=2,
                                      numstartpoints=2, cadfilename1="zero")
    y = np.column_stack([np.arange(12), [0, 2, 4, 7, 12, 18, 19, 17, 14, 10, 8, 6]])
    np.savetxt(tmp_path / "zero.txt", y)
    gp.Run_Forecasting_GrowthModels(1, 1, 10, 2, o, input_dir=tmp_path,
                                    output_dir=tmp_path, plot=False, verbose=False,
                                    rng=np.random.default_rng(1))
    w = loadmat(next(tmp_path.glob("Forecast-growthModel-*.mat")), squeeze_me=True)
    assert w["data1"][0, 1] == 0 and w["nEff"] == 10
    nll = -poisson.logpmf(y[:10, 1], w["fitcurve_model1d"]).sum()
    assert w["part1"] == pytest.approx(2*nll)
