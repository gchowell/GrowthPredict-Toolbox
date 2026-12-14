"""v1.2.1 clean-up: the score at one step in the summary over windows, with the numbers of
tests/testOptionsAndStepScores.m. The options functions are checked in test_utils_options.py."""

import numpy as np

from growthpredict.metrics import forecastSummaryByHorizon, scoresAtStep


def _scores():
    # One window, model 1, horizons 1 to 3; the interval holds the first held-out observation only.
    steps = np.arange(1, 4)
    cover = 100 * (np.ones(3) / steps)          # as computed by computeforecastperformance
    ae = np.array([2.0, 4, 9])
    wis = np.array([1.5, 2.5, 6.5])
    scores = np.column_stack([np.ones(3), np.ones(3), steps, np.cumsum(ae) / steps, np.cumsum(ae**2) / steps, cover,
                              np.cumsum(wis) / steps, np.full(3, np.nan), np.full(3, np.nan), ae, [100, 0, 0], wis])
    return scores, cover, ae, wis


def test_step_score_is_the_direct_value():
    scores, cover, ae, wis = _scores()
    # differencing the running means leaves -1.4e-14 at step 3, which was printed as -0.0
    assert scoresAtStep(cover[None, :])[0, 2] < 0
    S, _ = forecastSummaryByHorizon(scores, 3)
    np.testing.assert_array_equal(S[:, 12], [100, 0, 0])
    np.testing.assert_array_equal(S[:, 13], ae)
    np.testing.assert_array_equal(S[:, 10], wis)
    np.testing.assert_allclose(S[:, 4], cover, atol=1e-12)

    second = scores.copy()
    second[:, 0] = 2
    second[:, 10] = [100, 100, 0]
    second[:, 5] = [100, 100, 200 / 3]
    S2, _ = forecastSummaryByHorizon(np.vstack([scores, second]), 3)
    np.testing.assert_array_equal(S2[:, 2], [2, 2, 2])
    np.testing.assert_array_equal(S2[:, 12], [100, 50, 0])


def test_step_score_fallbacks():
    scores, cover, ae, wis = _scores()
    # a table without the direct columns: the scores at each step by differencing
    S3, _ = forecastSummaryByHorizon(scores[:, :9], 3)
    np.testing.assert_allclose(S3[:, 12], [100, 0, 0], atol=1e-10)
    np.testing.assert_allclose(S3[:, 13], ae, atol=1e-10)
    # a later step scored directly while an earlier outcome is missing
    partial = scores.copy()
    partial[1, [3, 4, 5, 6, 9, 10, 11]] = np.nan
    partial[2, [3, 4, 5, 6]] = np.nan
    S4, _ = forecastSummaryByHorizon(partial, 3)
    assert np.isnan(S4[1, 12]) and S4[2, 12] == 0 and S4[2, 13] == 9 and S4[2, 10] == 6.5
