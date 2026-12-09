"""Tests of the forecast scores at every horizon and of their summary over windows.

Mirrors ``tests/test_forecastScoresByHorizon.m`` of the MATLAB code folder:
scoresAtStep, forecastScoresByHorizon and forecastSummaryByHorizon. The
forecast curves are built from the U.S. mpox series by fixed formulas, with no
random numbers and no fit, so MATLAB and Python score the same input.
"""

import warnings

import numpy as np
import pytest

import growthpredict as gp
from growthpredict import GrowthPredictWarning
from growthpredict.metrics import BYHORIZON_COLUMNS, SUMMARY_COLUMNS


@pytest.fixture(scope="module")
def curves(mpox):
    """Rows 1-24 of the series (20 calibration rows, 4 forecast rows).

    curves1: 15 model trajectories, the observations times 0.82 ... 1.10 (median 0.96).
    curves2: 90 trajectories with "noise", some below zero; the row of forecast
    step 2 is raised so that its 95% interval misses the observation.
    """
    obs = mpox[:24, 1]
    j = np.arange(1, 16)
    k = np.arange(1, 91)
    curves1 = obs[:, None] * (0.80 + 0.02 * j)[None, :]
    curves2 = obs[:, None] * (0.50 + 0.01 * k)[None, :] + (3 * np.mod(7 * k, 11) - 15)[None, :]
    curves2[21, :] *= 2.2
    return curves1, curves2


# Reference table for the curves above (model 0 = baseline, 1 = model; columns of BYHORIZON_COLUMNS).
EXPECTED = np.array([
    [0, 1, 135, 18225, 100, 99.330652173913, 99.330652173913, 1, 135, 100, 99.330652173913],
    [0, 2, 196.5, 42394.5, 100, 148.203804347826, 148.203804347826, 1, 258, 100, 197.076956521739],
    [0, 3, 264.333333333333, 81596.3333333333, 100, 195.042789855072, 195.042789855072, 1, 400, 100, 288.720760869565],
    [0, 4, 317, 117603.5, 100, 229.801222826087, 229.801222826087, 1, 475, 100, 334.07652173913],
    [1, 1, 26.76, 716.097599999999, 100, 46.1073104347826, 99.330652173913, 0.464180083646845, 26.76, 100, 46.1073104347826],
    [1, 2, 24.3, 596.541599999998, 50, 213.241069826087, 148.203804347826, 1.43883668010048, 21.8399999999999, 0, 380.374829217391],
    [1, 3, 21.5866666666666, 484.742933333332, 66.6666666666667, 151.620673217391, 195.042789855072, 0.777371331337364, 16.16, 100, 28.37988],
    [1, 4, 19.48, 406.853599999998, 75, 119.459148173913, 229.801222826087, 0.519836869033197, 13.16, 100, 22.9745730434782],
])  # fmt: skip


def test_scores_at_step():
    values = np.array([[2.0, 4, 9], [1, 1, 7]])
    averages = np.cumsum(values, axis=1) / np.arange(1, 4)

    np.testing.assert_allclose(gp.scoresAtStep(averages), values, atol=1e-12)
    np.testing.assert_allclose(gp.scoresAtStep(averages[0]), values[0], atol=1e-12)  # a single forecast

    # NaN stays NaN, and a single horizon is returned as it is
    assert np.all(np.isnan(gp.scoresAtStep(np.array([[np.nan, np.nan]]))))
    assert np.array_equal(gp.scoresAtStep(np.array([[5.0], [7.0]])), [[5.0], [7.0]])


def test_reference_table(mpox, curves):
    scores, baseline = gp.forecastScoresByHorizon(mpox[:20], mpox, curves[0], curves[1], 4)

    assert scores.shape == (8, 11) and len(BYHORIZON_COLUMNS) == 11
    np.testing.assert_allclose(scores, EXPECTED, rtol=1e-9, atol=1e-9)
    assert baseline.level == 804


def test_agrees_with_the_scoring_functions(mpox, curves):
    """Columns 3-6 are the outputs of computeforecastperformance and computeWIS;
    the values at a single step are the errors written out."""
    curves1, curves2 = curves
    scores, _ = gp.forecastScoresByHorizon(mpox[:20], mpox, curves1, curves2, 4)
    model = scores[scores[:, 0] == 1]
    base = scores[scores[:, 0] == 0]

    perf = gp.computeforecastperformance(mpox[:20], mpox, curves1, curves2, 4)
    _, WISFS, _, _ = gp.computeWIS(mpox[:20], mpox, curves2, 4)
    np.testing.assert_allclose(model[:, 2:6], np.column_stack([perf[7][:, 1], perf[6][:, 1], perf[8][:, 1], WISFS[:, 1]]), rtol=1e-12)

    observed = mpox[20:24, 1]  # 669, 546, 404, 329
    np.testing.assert_allclose(model[:, 8], 0.04 * observed, rtol=1e-9)  # |obs - 0.96*obs|
    np.testing.assert_allclose(base[:, 8], np.abs(observed - 804), rtol=1e-12)  # |obs - last observation|
    assert model[:, 9].tolist() == [100, 0, 100, 100]  # step 2 is outside its interval

    # the averages over steps 1..h are the running means of the single steps
    steps = np.arange(1, 5)
    np.testing.assert_allclose(np.cumsum(model[:, 10]) / steps, model[:, 5], rtol=1e-9)
    np.testing.assert_allclose(np.cumsum(model[:, 9]) / steps, model[:, 4], rtol=1e-9)

    # the baseline relative to itself is 1; the model relative to the baseline is the ratio
    assert np.array_equal(base[:, 7], np.ones(4))
    np.testing.assert_allclose(model[:, 7], model[:, 5] / base[:, 5], rtol=1e-12)


def test_at_step_values_match_an_elementwise_calculation(mpox, curves):
    """WIS of one step as a sum of pinball losses over the 23 quantiles, written independently."""
    curves1, curves2 = curves
    scores, baseline = gp.forecastScoresByHorizon(mpox[:20], mpox, curves1, curves2, 4)
    levels = gp.metrics.ALPHAQUANTILES

    def wis(y, draws):
        q = np.maximum(np.quantile(draws, levels, method="hazen"), 0)
        return np.sum(np.where(y < q, (1 - levels) * (q - y), levels * (y - q))) / 11.5

    observed = mpox[20:24, 1]
    np.testing.assert_allclose(scores[4:, 10], [wis(observed[k], curves2[20 + k]) for k in range(4)], rtol=1e-9)
    np.testing.assert_allclose(scores[:4, 10], [wis(observed[k], baseline.samples[k]) for k in range(4)], rtol=1e-9)


def test_baseline_window_is_passed_on(mpox, curves):
    scores, baseline = gp.forecastScoresByHorizon(mpox[:20], mpox, curves[0], curves[1], 4, 7)

    assert baseline.window == 7
    assert baseline.level == pytest.approx(np.mean(mpox[13:20, 1]), rel=1e-12)
    assert scores[0, 8] == pytest.approx(abs(669 - baseline.level), rel=1e-12)


def test_window_too_short_for_an_interval(mpox, curves):
    """Five observations, two steps: the baseline has 4 and 3 past errors, fewer than 5."""
    curves1, curves2 = curves

    with pytest.warns(GrowthPredictWarning) as record:
        scores, _ = gp.forecastScoresByHorizon(mpox[:5], mpox, curves1[:7], curves2[:7], 2)
    assert [w.message.identifier for w in record] == ["GrowthPredict:BaselineWithoutInterval"]

    assert scores.shape == (4, 11)

    # baseline: point scores only
    np.testing.assert_allclose(scores[:2][:, [2, 3, 8]], [[112, 12544, 112], [221, 60722, 330]], rtol=1e-12)
    assert np.all(np.isnan(scores[:2][:, [4, 5, 6, 7, 9, 10]]))

    # model: its own scores are there, the comparison with the baseline is not
    np.testing.assert_allclose(
        scores[2:][:, [2, 5, 8, 10]],
        [[10.44, 17.9216791304348, 10.44, 17.9216791304348], [14.8, 25.5720730434783, 19.16, 33.2224669565217]],
        rtol=1e-9,
    )
    assert np.all(np.isnan(scores[2:][:, [6, 7]]))


def test_nothing_to_score(mpox, curves):
    # no forecast
    scores, baseline = gp.forecastScoresByHorizon(mpox[:20], mpox, curves[0], curves[1], 0)
    assert scores.shape == (0, 11) and baseline is None

    # the series ends before the horizon does
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        scores, _ = gp.forecastScoresByHorizon(mpox[:20], mpox[:22], curves[0], curves[1], 4)
    assert scores.shape == (8, 11)
    assert np.isfinite(scores[[0, 1, 4, 5], 5]).all()
    assert np.isnan(scores[[2, 3, 6, 7], 5]).all()


def test_summary_over_windows():
    """Two windows, two horizons, written out by hand."""
    # window, model, horizon, MAE, MSE, coverage, WIS, WIS of the baseline
    scores = np.array([
        [10, 0, 1, 4.0, 16, 100, 2.0, 2.0], [10, 0, 2, 5.0, 26, 100, 3.0, 3.0],
        [10, 1, 1, 2.0, 4, 100, 1.0, 2.0], [10, 1, 2, 3.0, 10, 50, 2.0, 3.0],
        [17, 0, 1, 8.0, 64, 0, 6.0, 6.0], [17, 0, 2, 8.0, 64, 50, 6.0, 6.0],
        [17, 1, 1, 9.0, 81, 0, 12.0, 6.0], [17, 1, 2, 7.0, 50, 50, 9.0, 6.0],
    ])  # fmt: skip

    summary, columns = gp.forecastSummaryByHorizon(scores, 2)

    assert columns == list(SUMMARY_COLUMNS) and len(columns) == 15 and summary.shape == (4, 15)

    model = summary[(summary[:, 0] == 1) & (summary[:, 1] == 2)][0]
    assert model[2:6].tolist() == [2, 5, 50, 5.5]
    assert model[6] == pytest.approx(11 / 9)  # ratio of means
    assert model[7] == pytest.approx(np.sqrt((2 / 3) * (9 / 6)))  # geometric mean of the ratios
    assert model[8] == 0.5  # better in one window of two
    assert model[9] == pytest.approx(10 / 13)

    # step 2 alone: 2*score(2) - score(1)
    assert model[10] == pytest.approx(((2 * 2 - 1) + (2 * 9 - 12)) / 2)
    assert model[11] == pytest.approx(((2 * 2 - 1) + (2 * 9 - 12)) / ((2 * 3 - 2) + (2 * 6 - 6)))
    assert model[12] == pytest.approx(((2 * 50 - 100) + (2 * 50 - 0)) / 2)
    assert model[13] == pytest.approx(((2 * 3 - 2) + (2 * 7 - 9)) / 2)
    assert model[14] == pytest.approx(((2 * 3 - 2) + (2 * 7 - 9)) / ((2 * 5 - 4) + (2 * 8 - 8)))

    base = summary[(summary[:, 0] == 0) & (summary[:, 1] == 1)][0]
    assert base[6] == 1 and np.isnan(base[8])

    # further columns (those of the by-horizon table) are ignored
    wider = np.hstack([scores, np.zeros((8, 4))])
    assert np.array_equal(gp.forecastSummaryByHorizon(wider, 2)[0], summary, equal_nan=True)


def test_summary_edge_cases():
    # nothing scored
    summary, columns = gp.forecastSummaryByHorizon(np.zeros((0, 12)), 4)
    assert summary.shape == (0, 15) and len(columns) == 15

    # no baseline rows: the model's own scores, no comparison
    scores = np.array([[10, 1, 1, 2.0, 4, 100, 1.0, np.nan], [10, 1, 2, 3.0, 10, 50, 2.0, np.nan]])
    summary, _ = gp.forecastSummaryByHorizon(scores, 2)
    assert summary[:, [0, 1, 2, 3, 5]].tolist() == [[1, 1, 1, 2, 1], [1, 2, 1, 3, 2]]
    assert np.all(np.isnan(summary[:, [6, 7, 8, 9, 11, 14]]))

    # a baseline without interval: MAE is compared, WIS is not
    scores = np.array([[10, 0, 1, 4.0, 16, np.nan, np.nan, np.nan], [10, 1, 1, 2.0, 4, 100, 1.0, np.nan]])
    summary, _ = gp.forecastSummaryByHorizon(scores, 1)
    model = summary[summary[:, 0] == 1][0]
    assert model[9] == 0.5 and np.isnan(model[6])


def test_baseline_uses_only_the_origin_vintage(mpox, curves):
    cal = mpox[:20].copy()
    revised = mpox.copy()
    revised[:20, 1] += 100
    _, base = gp.forecastScoresByHorizon(cal, revised, curves[0], curves[1], 4, 7)
    expected = gp.baselineForecast(cal[:, 1], 4, 7)
    np.testing.assert_array_equal(base.samples, expected.samples)
    np.testing.assert_array_equal(base.point, expected.point)
