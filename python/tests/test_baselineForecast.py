"""Tests of baselineForecast, the flat forecast the growth model is compared with.

Mirrors ``tests/test_baselineForecast.m`` of the MATLAB code folder.
"""

import numpy as np
import pytest

import growthpredict as gp
from growthpredict import GrowthPredictError


def test_quick_start_window(mpox):
    """Rows 1-20 of the U.S. mpox series, four steps ahead: the README quick start."""
    y = mpox[:20, 1]

    B = gp.baselineForecast(y, 4)

    assert B.level == 804  # the last observation
    assert np.array_equal(B.point, np.full(4, 804.0))
    assert B.window == 1
    assert B.nErrors.tolist() == [19, 18, 17, 16]  # n - h past errors of the rule
    assert not B.borrowed.any()
    assert B.samples.shape == (4, 200) and np.all(B.samples >= 0)

    # errors and their negatives: the median stays at the point forecast
    np.testing.assert_allclose(np.median(B.samples, axis=1), 804, atol=1e-9)

    np.testing.assert_allclose(B.samples[0, [0, 49, 99, 150, 199]], [152, 553.15, 803.62, 1054.85, 1456], atol=1e-9)
    np.testing.assert_allclose(B.samples[3, [0, 49, 99, 150, 199]], [0, 0, 782.4, 2064.94, 3004], atol=1e-9)


def test_rule_written_out():
    """One-step errors of "repeat the last observation" are the differences of the series."""
    y = np.array([3.0, 5, 4, 8, 7, 9, 12, 10])

    B = gp.baselineForecast(y, 2, 1)

    assert B.level == 10 and B.nErrors.tolist() == [7, 6]

    e1 = np.diff(y)
    both = np.sort(np.concatenate([e1, -e1]))
    expected = np.maximum(10 + gp.quantile(both, (np.arange(200) + 0.5) / 200), 0)
    np.testing.assert_allclose(B.samples[0], expected, atol=1e-12)

    # a column gives the same forecast
    assert np.array_equal(gp.baselineForecast(y.reshape(-1, 1), 2, 1).samples, B.samples)


def test_short_history():
    y = np.array([3.0, 5, 4, 8, 7, 9, 12, 10])

    # too few errors at a long horizon: those of the longest shorter horizon are used
    B = gp.baselineForecast(y, 5, 1)
    assert B.nErrors.tolist() == [7, 6, 5, 5, 5]
    assert B.borrowed.tolist() == [False, False, False, True, True]
    assert np.array_equal(B.samples[3], B.samples[2]) and np.array_equal(B.samples[4], B.samples[2])

    # no horizon with five errors: point forecast only
    B = gp.baselineForecast(y[:4], 2, 1)
    assert B.level == 8 and np.all(np.isnan(B.samples)) and B.nErrors.tolist() == [3, 2]

    # a window longer than the series is cut to the series
    B = gp.baselineForecast(y, 1, 50)
    assert B.window == 8 and B.level == pytest.approx(np.mean(y))


def test_averaging_window(mpox):
    """window = 7: the mean of the last seven observations (daily data with a weekly cycle)."""
    y = mpox[:20, 1]

    B = gp.baselineForecast(y, 4, 7)

    assert B.level == pytest.approx(np.mean(y[13:20]), rel=1e-12)
    assert B.level == pytest.approx(1711.142857142857, rel=1e-12)
    assert B.nErrors.tolist() == [13, 12, 11, 10]  # n - h - window + 1
    np.testing.assert_allclose(B.samples[3, [0, 199]], [0, 4553], atol=1e-9)


@pytest.mark.parametrize(
    "args, identifier",
    [
        (([], 1, 1), "GrowthPredict:baselineForecast:series"),
        (([1, np.nan, 3], 1, 1), "GrowthPredict:baselineForecast:series"),
        ((np.ones((3, 2)), 1, 1), "GrowthPredict:baselineForecast:series"),
        (([3, 5, 4, 8], 0, 1), "GrowthPredict:baselineForecast:horizon"),
        (([3, 5, 4, 8], 1.5, 1), "GrowthPredict:baselineForecast:horizon"),
        (([3, 5, 4, 8], 1, 0), "GrowthPredict:baselineForecast:window"),
        (([3, 5, 4, 8], 1, 1, 0), "GrowthPredict:baselineForecast:nSamples"),
    ],
)
def test_invalid_inputs(args, identifier):
    with pytest.raises(GrowthPredictError) as e:
        gp.baselineForecast(*args)
    assert e.value.identifier == identifier
