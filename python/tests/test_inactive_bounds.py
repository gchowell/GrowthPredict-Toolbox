"""Custom bounds must count only parameters used by the selected model and likelihood."""
import re

import numpy as np
import pytest
from scipy.io import loadmat

import growthpredict as gp


NAMES = ("r", "p", "a", "K", "I0", "alpha", "d")
INACTIVE = "GrowthPredict:fit_model:InactiveBounds"


@pytest.mark.parametrize("flag,curve", [
    (gp.EXP, (0,)), (gp.GGM, (0, 1)), (gp.GLM, (0, 1, 3)),
    (gp.GRM, (0, 1, 2, 3)), (gp.LM, (0, 3)), (gp.RICH, (0, 2, 3)),
    (gp.GOM, (0, 2)),
])
@pytest.mark.parametrize("method,noise", [(0, ()), (1, ()), (3, (5,)), (4, (5,)), (5, (5, 6))])
def test_custom_bounds_by_model_and_likelihood(flag, curve, method, noise):
    data = np.c_[np.arange(8), [4, 2, 3, 5, 4, 7, 6, 8]]
    lower = np.array([.2, .99, 1., 1000., 4., .2, 1.])
    free = curve + (4,) + noise  # Custom bounds can free I0 even with fixI0=1.
    upper = lower.copy()
    upper[list(free)] += .01

    def fit(ub):
        return gp.fit_model(data, lower, 1, 0, 1, flag, 0, dict(LB=lower, UB=ub),
                            method1=method, rng=1)

    diag = fit(upper).fitDiagnostics
    assert not diag.conditionOnFirst
    assert diag.nFree == len(free)
    np.testing.assert_array_equal(diag.freeIndex, free)
    for index, name in enumerate(NAMES):
        if index in free:
            continue
        invalid = upper.copy()
        invalid[index] += .01
        with pytest.raises(gp.GrowthPredictError) as exc:
            fit(invalid)
        assert exc.value.identifier == INACTIVE
        assert re.search(rf"\b{name}\b", exc.value.message)


def test_exponential_forecast_parameter_count_and_gaussian_scale(tmp_path):
    # San Francisco influenza, 1918. Fit rows 1-17 and hold out four observations.
    y = [4, 5, 5, 7, 9, 10, 4, 13, 9, 20, 18, 30, 29, 36, 57, 48, 58, 124, 150, 201, 320]
    np.savetxt(tmp_path / "flu.txt", np.c_[np.arange(len(y)), y])
    opts = gp.Options(cadfilename1="flu", caddisease="flu", flag1=gp.EXP, B=3,
                      numstartpoints=6, baselineWindow=7, fixI0=1, method1=0, dist1=0)

    def forecast(a_max, output):
        bounds = dict(LB=[.001, 1, 1, 0, 4, 0, 0], UB=[2, 1, a_max, 0, 4, 0, 0])
        return gp.Run_Forecasting_GrowthModels(
            1, 1, 17, 4, opts, bounds, input_dir=tmp_path, output_dir=output,
            rng=np.random.default_rng(142), plot=False, verbose=False)

    with pytest.raises(gp.GrowthPredictError) as exc:
        forecast(10, tmp_path / "invalid")
    assert exc.value.identifier == INACTIVE
    assert not list((tmp_path / "invalid").rglob("Forecast-*.mat"))

    aicc, _ = forecast(1, tmp_path / "valid")
    saved = loadmat(next((tmp_path / "valid").glob("Forecast-*.mat")), squeeze_me=True)
    assert aicc[0, 4] == 2  # r and Gaussian variance
    assert aicc[0, 1] == pytest.approx(114.860, abs=.001)
    assert saved["factor1"] == pytest.approx(np.sqrt(saved["fval"] / 15))
    assert saved["factor1"] == pytest.approx(7.759, abs=.001)
    assert saved["bootAccepted"].all()
