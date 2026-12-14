"""Verify the saved Gaussian scale in both public runners, independently of AICc."""
import numpy as np
import pytest
from scipy.io import loadmat

import growthpredict as gp


@pytest.mark.slow
@pytest.mark.parametrize("forecast", [False, True], ids=["fit", "forecast"])
@pytest.mark.parametrize("fixed, pin_rate", [(1, False), (0, False), (0, True)],
                         ids=["fixed-I0", "estimated-I0", "fixed-rate"])
def test_gaussian_bootstrap_variance(tmp_path, forecast, fixed, pin_rate):
    # The first 17 daily SF influenza counts are calibration observations.
    counts = [4, 5, 5, 7, 9, 10, 4, 13, 9, 20, 18, 30, 29, 36, 57, 48, 58, 124, 150]
    n = 17
    np.savetxt(tmp_path / "flu.txt", np.c_[np.arange(len(counts)), counts])
    opts = gp.Options(cadfilename1="flu", caddisease="Influenza", flag1=-1,
                      method1=0, dist1=0, fixI0=fixed, B=4, numstartpoints=3)
    bounds = {"rBounds": [0.2, 0.2] if pin_rate else [0.001, 1.]}
    kwargs = dict(input_dir=tmp_path, output_dir=tmp_path, rng=np.random.default_rng(1),
                  verbose=False, plot=False)
    if forecast:
        gp.Run_Forecasting_GrowthModels(1, 1, n, 2, opts, bounds, **kwargs)
    else:
        gp.Run_Fit_GrowthModels(1, 1, n, opts, bounds, **kwargs)
    w = loadmat(next(tmp_path.glob("Forecast-growthModel-*.mat")), simplify_cells=True)
    n_eff = n - fixed
    n_free = int(not pin_rate) + (1 - fixed)
    residuals = w["fitcurve_model1d"][fixed:] - np.array(counts[fixed:n])
    sse = residuals @ residuals
    assert w["nEff"] == n_eff
    assert w["fitDiagnostics_model1d"]["nFree"] == n_free
    assert w["factor1"] ** 2 == pytest.approx(sse / (n_eff - n_free), rel=1e-12)

    # The Gaussian variance still counts in the likelihood penalty.
    k = n_free + 1
    assert w["numparams"] == k
    assert w["part2"] == pytest.approx(2*k + 2*k*(k+1)/(n_eff-k-1))
    assert w["AICc"] == pytest.approx(n_eff*(np.log(2*np.pi*sse/n_eff)+1) + w["part2"])
    assert np.isfinite(w["forecast_model12"]).all()


@pytest.mark.slow
def test_no_gaussian_residual_degrees_of_freedom(tmp_path):
    # For a fixed initial observation the GLM has three free curve parameters
    # and only three informative observations in a four-point window.
    np.savetxt(tmp_path / "flu.txt", np.c_[np.arange(6), [4, 5, 5, 7, 9, 10]])
    opts = gp.Options(cadfilename1="flu", caddisease="Influenza", flag1=1,
                      method1=0, dist1=0, fixI0=1, B=4, numstartpoints=2)
    # Since v1.2.0 the run stops at the AICc sample-size rule (k = 4 needs six
    # informative observations), before the residual variance is formed.
    with pytest.raises(gp.GrowthPredictError, match="getAICc:tooFewData"):
        gp.Run_Fit_GrowthModels(1, 1, 4, opts, {"rBounds": [0.001, 1.]},
                                input_dir=tmp_path, output_dir=tmp_path,
                                rng=np.random.default_rng(1), verbose=False, plot=False)
