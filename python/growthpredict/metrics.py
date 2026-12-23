"""Predictive quantiles, forecast performance metrics and bound diagnostics.

Python port of ``computeQuantiles.m``, ``computeWIS.m``,
``computeforecastperformance.m``, ``boundHitFractions.m``, ``baselineForecast.m``,
``scoresAtStep.m``, ``forecastScoresByHorizon.m`` and ``forecastSummaryByHorizon.m``.

Matrices of curves have one row per time point and one column per trajectory,
as in MATLAB.
"""

from __future__ import annotations

import warnings

import numpy as np

from .errors import GrowthPredictError, warn
from .utils import Struct, quantile, validate_time_grid

ALPHAQUANTILES = np.array(
    [0.010, 0.025, 0.050, 0.100, 0.150, 0.200, 0.250, 0.300, 0.350, 0.400, 0.450, 0.500,
     0.550, 0.600, 0.650, 0.700, 0.750, 0.800, 0.850, 0.900, 0.950, 0.975, 0.990]
)  # fmt: skip

# Central prediction intervals of the weighted interval score: 98%, 95%, 90%, ..., 10%.
WIS_ALPHAS = np.concatenate(([0.02, 0.05], np.arange(1, 10) / 10.0))


def _clip0(q):
    """MATLAB's ``(q>=0).*q``: negative limits become zero."""
    return np.maximum(q, 0.0)


def _row_quantiles(curves, probs):
    """Quantiles of each row (time point) across the columns (trajectories)."""
    curves = np.atleast_2d(np.asarray(curves, dtype=float))
    probs = np.atleast_1d(probs)
    if curves.shape[0] == 0:
        return np.zeros((0, probs.size))
    return np.asarray(quantile(curves, probs, axis=1)).T  # rows = time points


def computeQuantiles(data1, curvesforecasts2, forecastingperiod):
    """The 23 predictive quantiles of the calibration and forecast periods.

    Port of ``computeQuantiles.m``. Returns ``(quantilesc1, quantilesf1,
    alphaquantiles)``; negative quantiles are set to zero.
    """
    curves = np.atleast_2d(np.asarray(curvesforecasts2, dtype=float))
    tf2 = np.asarray(data1).shape[0]
    forecastingperiod = int(forecastingperiod)

    quantilesc1 = _clip0(_row_quantiles(curves[:tf2, :], ALPHAQUANTILES))

    quantilesf1 = np.zeros((max(forecastingperiod, 0), ALPHAQUANTILES.size))
    if forecastingperiod > 0:
        quantilesf1 = _clip0(_row_quantiles(curves[tf2 : tf2 + forecastingperiod, :], ALPHAQUANTILES))

    return quantilesc1, quantilesf1, ALPHAQUANTILES.copy()


def wis_from_quantiles(quantiles, observed, levels=ALPHAQUANTILES):
    """Per-target WIS from the 23 issued quantiles, using twice the mean quantile loss."""
    q = np.asarray(quantiles, dtype=float)
    y = np.asarray(observed, dtype=float).reshape(-1, 1)
    levels = np.asarray(levels, dtype=float).reshape(-1)
    if levels.size != 23 or q.shape != (y.size, levels.size):
        raise ValueError("Expected one row of 23 quantiles per observation.")
    error = y - q
    return 2 * np.mean((levels - (error < 0)) * error, axis=1)


def _forecast_truth(datalatest, n_calibration, horizon, calibration=None):
    """One outcome per issued lead, with NaN until the outcome is available."""
    validate_time_grid(datalatest)
    cal = np.asarray(calibration)
    if len(datalatest) < n_calibration or (cal.ndim == 2 and cal.shape[1] >= 2 and
            not np.allclose(cal[:, 0], datalatest[:n_calibration, 0], rtol=0, atol=1e-9)):
        raise GrowthPredictError("GrowthPredict:TimeGrid", "Calibration and scoring time labels must agree.")
    truth = np.full(horizon, np.nan)
    observed = datalatest[n_calibration:n_calibration + horizon, 1]
    truth[:observed.size] = observed
    truth[~np.isfinite(truth)] = np.nan
    return truth


def computeWIS(data1, datalatest, curvesforecasts2, forecastingperiod):
    """Weighted interval score of the calibration and forecast periods.

    Port of ``computeWIS.m``.

    Returns
    -------
    WISC : float
        Mean WIS over the calibration period.
    WISFS : ndarray, h-by-2
        Rows ``[horizon, mean WIS of the first `horizon` forecast points]``;
        empty for zero horizon. A running score is NaN until every contributing lead is observed.
    quantilesc1, quantilesf1 : ndarray
        The 23 predictive quantiles of both periods.
    """
    curves = np.atleast_2d(np.asarray(curvesforecasts2, dtype=float))
    datalatest = np.atleast_2d(np.asarray(datalatest, dtype=float))
    tf2 = np.asarray(data1).shape[0]
    forecastingperiod = int(forecastingperiod)

    quantilesc1, quantilesf1, _ = computeQuantiles(data1, curves, forecastingperiod)
    WISC = float(np.mean(wis_from_quantiles(quantilesc1, datalatest[:tf2, 1])))
    WISFS = np.zeros((0, 2))
    if forecastingperiod > 0:
        observed = _forecast_truth(datalatest, tf2, forecastingperiod, data1)
        at_lead = wis_from_quantiles(quantilesf1, observed)
        leads = np.arange(1, forecastingperiod + 1)
        WISFS = np.column_stack((leads, np.cumsum(at_lead) / leads))
    return WISC, WISFS, quantilesc1, quantilesf1


def pointForecast(curvesforecasts2):
    """Point forecast used for MAE, MSE and RMSE: the issued predictive median.

    The median across the trajectories with observation noise, set to zero
    where it is negative. This is the 0.50 quantile written to the quantile
    files and the convention of QuantDiffForecast. Returns a column (n-by-1).
    Port of ``growthPointForecast.m``.
    """
    c2 = np.atleast_2d(np.asarray(curvesforecasts2, dtype=float))
    return _clip0(np.median(c2, axis=1)).reshape(-1, 1)


def quantileMCSE(Phatss, B2=500, seed=20261030):
    """Monte Carlo standard error of the reported bootstrap interval.

    Resamples the rows of ``Phatss`` (M-by-d bootstrap estimates) with
    replacement ``B2`` times, recomputes the 2.5% and 97.5% quantiles and the
    log width ``log10(q97.5/q2.5)`` of every column, and returns the standard
    deviation across resamples. No refits are performed, and the resampling
    uses its own random stream, so the bootstrap draws of later windows are
    not affected. Columns without spread (fixed parameters) give NaN; the log
    width is NaN where a quantile is not positive.

    Same calculation as ``quantile_mcse`` of QuantDiffForecast.

    Returns
    -------
    mcseLB, mcseUB, mcseSCI : ndarray, length d
    """
    Phatss = np.atleast_2d(np.asarray(Phatss, dtype=float))
    M, d = Phatss.shape
    mcseLB = np.full(d, np.nan)
    mcseUB = np.full(d, np.nan)
    mcseSCI = np.full(d, np.nan)
    if M < 2 or B2 < 2:
        return mcseLB, mcseUB, mcseSCI
    rs = np.random.RandomState(seed)
    idx = np.minimum(np.ceil(rs.random_sample((B2, M)).T * M).astype(int), M) - 1  # M x B2
    for k in range(d):
        x = Phatss[:, k]
        if np.all(np.isnan(x)) or np.nanmax(x) - np.nanmin(x) == 0:
            continue
        q = np.asarray(quantile(x[idx], [0.025, 0.975], axis=0))  # 2 x B2
        mcseLB[k] = np.std(q[0], ddof=1)
        mcseUB[k] = np.std(q[1], ddof=1)
        ok = (q[0] > 0) & (q[1] > 0)
        if ok.sum() >= 2:
            mcseSCI[k] = np.std(np.log10(q[1, ok]) - np.log10(q[0, ok]), ddof=1)
    return mcseLB, mcseUB, mcseSCI


def intervalLogWidth(lower, upper):
    """``log10(upper/lower)`` of an interval; NaN unless both limits are positive.

    Before v1.2.0 a zero lower limit gave ``inf`` and a negative one ``nan``
    or a complex value in MATLAB. Same rule as ``quantdiffPII``.
    """
    lower = np.asarray(lower, dtype=float)
    upper = np.asarray(upper, dtype=float)
    out = np.full(np.broadcast(lower, upper).shape, np.nan)
    ok = (lower > 0) & (upper > 0)
    out[ok] = np.log10(upper[ok]) - np.log10(lower[ok])
    return out


def computeforecastperformance(data1, datalatest, curvesforecasts1, curvesforecasts2, forecastingperiod):
    """Point errors, coverage of the 95% prediction interval and mean interval score.

    Port of ``computeforecastperformance.m``.

    Parameters
    ----------
    data1 : array, n-by-2
        Calibration window (only its length is used).
    datalatest : array, N-by-2
        Observations from the start of the window to the end of the series.
    curvesforecasts1 : array
        Point forecast: MAE, MSE and RMSE use the row median of this input.
        The runners pass one column, the issued predictive median
        (:func:`pointForecast`), as QuantDiffForecast does. Before v1.2.0 they
        passed the model trajectories of the bootstrap refits.
    curvesforecasts2 : array
        Trajectories with observation noise; coverage and interval score use them.
    forecastingperiod : int

    Returns
    -------
    RMSECS, MSECS, MAECS, PICS, MISCS : ndarray, 1-by-1
        Calibration metrics.
    RMSEFS, MSEFS, MAEFS, PIFS, MISFS : ndarray, h-by-2
        Rows ``[horizon, metric over the first `horizon` forecast points]``;
        empty for zero horizon. A running score is NaN until every contributing lead is observed.
    """
    c1 = np.atleast_2d(np.asarray(curvesforecasts1, dtype=float))
    c2 = np.atleast_2d(np.asarray(curvesforecasts2, dtype=float))
    datalatest = np.atleast_2d(np.asarray(datalatest, dtype=float))
    tf2 = np.asarray(data1).shape[0]
    forecastingperiod = int(forecastingperiod)

    # **** compute performance metrics ******

    # calibration period

    ycmean = np.median(c1[:tf2, :], axis=1)

    datac = datalatest[:tf2, 1]

    MSEc = np.mean((datac - ycmean) ** 2)
    RMSEc = np.sqrt(MSEc)
    MAEc = np.mean(np.abs(datac - ycmean))

    # 95% prediction coverage
    lims = _clip0(_row_quantiles(c2[:tf2, :], [0.025, 0.975]))
    Lt, Ut = lims[:, 0], lims[:, 1]

    PIc = 100 * (np.count_nonzero((datac >= Lt) & (datac <= Ut)) / datac.size)

    MISc = np.mean((Ut - Lt) + (2 / 0.05) * (Lt - datac) * (datac < Lt) + (2 / 0.05) * (datac - Ut) * (datac > Ut))

    RMSECS = np.array([[RMSEc]])
    MSECS = np.array([[MSEc]])
    MAECS = np.array([[MAEc]])
    PICS = np.array([[PIc]])
    MISCS = np.array([[MISc]])

    # forecasting period

    empty = np.zeros((0, 2))
    RMSEFS, MSEFS, MAEFS, PIFS, MISFS = empty, empty.copy(), empty.copy(), empty.copy(), empty.copy()

    if forecastingperiod > 0:

        rows = slice(tf2, tf2 + forecastingperiod)

        yfmean = np.median(c1[rows, :], axis=1)
        dataf = _forecast_truth(datalatest, tf2, forecastingperiod, data1)

        lims = _clip0(_row_quantiles(c2[rows, :], [0.025, 0.975]))
        Lt, Ut = lims[:, 0], lims[:, 1]

        horizons = np.arange(1, forecastingperiod + 1)

        sq = (dataf - yfmean) ** 2
        ab = np.abs(dataf - yfmean)
        inside = ((dataf >= Lt) & (dataf <= Ut)).astype(float)
        inside[~np.isfinite(dataf)] = np.nan
        score = (Ut - Lt) + (2 / 0.05) * (Lt - dataf) * (dataf < Lt) + (2 / 0.05) * (dataf - Ut) * (dataf > Ut)

        MSEf = np.cumsum(sq) / horizons
        MAEf = np.cumsum(ab) / horizons
        PIf = 100 * np.cumsum(inside) / horizons
        MISf = np.cumsum(score) / horizons

        RMSEFS = np.column_stack([horizons, np.sqrt(MSEf)])
        MSEFS = np.column_stack([horizons, MSEf])
        MAEFS = np.column_stack([horizons, MAEf])
        PIFS = np.column_stack([horizons, PIf])
        MISFS = np.column_stack([horizons, MISf])

    return RMSECS, MSECS, MAECS, PICS, MISCS, RMSEFS, MSEFS, MAEFS, PIFS, MISFS


def boundHitFractions(Phatss, LB, UB, relTol=None):
    """Share of bootstrap parameter estimates sitting on the optimizer box.

    Port of ``boundHitFractions.m``.

    Parameters
    ----------
    Phatss : array, M-by-d
        Bootstrap estimates (rows = draws, columns = parameters).
    LB, UB : array
        Optimizer box: a vector of length d or more (one common box) or an
        M-by-d (or wider) matrix (the per-draw box).
    relTol : float
        Relative tolerance (default 1e-3). A draw P counts as hitting LB when
        ``P <= LB + relTol*|LB|`` and UB when ``P >= UB - relTol*|UB|``.

    Returns
    -------
    fracLB, fracUB : ndarray, length d
        Fractions in [0, 1]; NaN for pinned columns (LB == UB) and for columns
        whose draws are all NaN.
    hitLB, hitUB : ndarray of bool, M-by-d
        The individual hits.
    """
    if relTol is None or np.size(relTol) == 0:
        relTol = 1e-3

    Phatss = np.asarray(Phatss, dtype=float)
    if Phatss.ndim == 1:
        Phatss = Phatss.reshape(-1, 1)
    M, d = Phatss.shape

    def _box(B):
        B = np.asarray(B, dtype=float)
        # Broadcast a common box (given as a vector) to M-by-d. A column whose length
        # already equals M is a per-draw box with d == 1 and is kept as is.
        if B.ndim <= 1:
            B = np.tile(B.reshape(1, -1), (M, 1))
        elif min(B.shape) == 1 and B.shape[0] != M:
            B = np.tile(B.reshape(1, -1), (M, 1))
        return B

    LB = _box(LB)
    UB = _box(UB)

    if LB.shape[0] != M or UB.shape[0] != M or LB.shape[1] < d or UB.shape[1] < d:
        raise GrowthPredictError(
            "boundHitFractions:sizeMismatch",
            "LB/UB must be 1-by-d (or longer) or M-by-d (or wider) to match Phatss (%d-by-%d)." % (M, d),
        )

    # Trim a box longer than Phatss (the box also carries X0 / error-model entries).
    LB = LB[:, :d].copy()
    UB = UB[:, :d].copy()

    # Guard against flipped boxes.
    flipMask = LB > UB
    if np.any(flipMask):
        tmp = LB[flipMask].copy()
        LB[flipMask] = UB[flipMask]
        UB[flipMask] = tmp

    tolLB = relTol * np.abs(LB)
    tolUB = relTol * np.abs(UB)

    with np.errstate(invalid="ignore"):
        hitLB = Phatss <= LB + tolLB
        hitUB = Phatss >= UB - tolUB

    valid = ~np.isnan(Phatss)
    hitLB = hitLB & valid
    hitUB = hitUB & valid

    nValid = valid.sum(axis=0)
    fracLB = hitLB.sum(axis=0) / np.maximum(nValid, 1)
    fracUB = hitUB.sum(axis=0) / np.maximum(nValid, 1)

    # Pinned columns (LB==UB in every draw) and all-NaN columns carry no information.
    pinned = np.all(LB == UB, axis=0) if M > 0 else np.ones(d, dtype=bool)
    mask = pinned | (nValid == 0)
    fracLB = fracLB.astype(float)
    fracUB = fracUB.astype(float)
    fracLB[mask] = np.nan
    fracUB[mask] = np.nan

    return fracLB, fracUB, hitLB, hitUB


# <============================================================================>
# <============== Baseline forecast and scores at every horizon ===============>
# <============================================================================>

# Columns of the table returned by forecastScoresByHorizon (model 0 is the baseline).
BYHORIZON_COLUMNS = (
    "model", "horizon", "MAE", "MSE", "Coverage 95%PI", "WIS", "WIS of the baseline",
    "WIS relative to baseline", "absolute error at this step", "Coverage 95%PI at this step",
    "WIS at this step",
)  # fmt: skip

# Columns of the table returned by forecastSummaryByHorizon.
SUMMARY_COLUMNS = (
    "model", "horizon", "windows", "MAE", "Coverage 95%PI", "WIS",
    "WIS relative to baseline (ratio of means)", "WIS relative to baseline (typical ratio)",
    "share of windows better than baseline", "MAE relative to baseline (ratio of means)",
    "WIS at this step", "WIS at this step relative to baseline", "Coverage 95%PI at this step",
    "MAE at this step", "MAE at this step relative to baseline",
)  # fmt: skip


def _sortedQuantile(x, p):
    """Quantiles of the sorted vector x by the rule of MATLAB's ``quantile``."""
    n = x.size
    position = np.minimum(np.maximum(p * n + 0.5, 1), n)
    lower = np.floor(position).astype(int)
    upper = np.minimum(lower + 1, n)
    weight = position - lower
    return x[lower - 1] * (1 - weight) + x[upper - 1] * weight


def _is_whole_number(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return False
    return np.isfinite(x) and x >= 1 and x == int(x)


def baselineForecast(y, horizon, window=1, nSamples=200):
    """Flat baseline forecast with empirical uncertainty.

    Port of ``baselineForecast.m`` (``subepidemicBaselineForecast.m`` of the
    SubEpiPredict toolbox). It forecasts ``horizon`` steps beyond the series
    ``y`` (the calibration data) without any model, and is the reference a
    model forecast should beat.

    Point forecast: the mean of the last ``window`` observations, for every
    horizon. ``window = 1`` is the last observation; ``window = 7`` smooths
    the weekly reporting cycle of daily data.

    Uncertainty: for horizon h the same rule is applied at every earlier time
    t of the series and its error ``e = y(t+h) - mean(y(t-window+1 : t))`` is
    recorded. The forecast distribution at horizon h is the point forecast
    plus these errors and their negatives; both signs keep the median at the
    point forecast, as in the baseline of the COVID-19 Forecast Hub. Values
    below 0 are set to 0. If fewer than 5 errors exist for a horizon, those of
    the longest shorter horizon that has 5 are used; if none has, the
    uncertainty is not defined (NaN) and only point scores can be computed.

    Returns
    -------
    B : Struct
        ``level`` (the point forecast), ``point`` (one value per horizon),
        ``samples`` (horizon-by-nSamples: evenly spaced quantiles of the
        forecast distribution of each horizon, no random numbers),
        ``nErrors`` (past errors behind each horizon), ``borrowed`` (True
        where a shorter horizon's errors were used) and ``window``.
    """
    try:
        y = np.asarray(y, dtype=float)
        ok = y.size > 0 and (y.ndim <= 1 or (y.ndim == 2 and 1 in y.shape)) and bool(np.all(np.isfinite(y)))
    except (TypeError, ValueError):
        ok = False
    if not ok:
        raise GrowthPredictError(
            "GrowthPredict:baselineForecast:series", "The series must be a non-empty vector of finite numbers."
        )
    if not _is_whole_number(horizon):
        raise GrowthPredictError("GrowthPredict:baselineForecast:horizon", "The horizon must be a positive integer.")
    if not _is_whole_number(window):
        raise GrowthPredictError("GrowthPredict:baselineForecast:window", "The window must be a positive integer.")
    if not _is_whole_number(nSamples):
        raise GrowthPredictError(
            "GrowthPredict:baselineForecast:nSamples", "The number of samples must be a positive integer."
        )

    y = y.ravel()
    n = y.size
    horizon = int(horizon)
    nSamples = int(nSamples)
    window = min(int(window), n)

    B = Struct(
        level=float(np.mean(y[n - window :])), point=None, samples=np.full((horizon, nSamples), np.nan),
        nErrors=np.zeros(horizon, dtype=int), borrowed=np.zeros(horizon, dtype=bool), window=window,
    )  # fmt: skip
    B.point = np.full(horizon, B.level)

    # rolling mean of the last `window` values, available from t = window on
    c = np.concatenate(([0.0], np.cumsum(y)))
    level = (c[window : n + 1] - c[0 : n - window + 1]) / window

    minErrors = 5
    probabilities = (np.arange(1, nSamples + 1) - 0.5) / nSamples
    lastGood = None
    for h in range(1, horizon + 1):
        nOrigins = n - h - window + 1  # origins t = window, ..., n-h
        e = y[window + h - 1 : n] - level[:nOrigins] if nOrigins >= 1 else np.zeros(0)
        B.nErrors[h - 1] = e.size
        if e.size >= minErrors:
            lastGood = e
        elif lastGood is not None:
            e = lastGood
            B.borrowed[h - 1] = True
            B.nErrors[h - 1] = e.size
        else:
            continue  # uncertainty not defined at this horizon
        both = np.sort(np.concatenate([e, -e]))
        B.samples[h - 1, :] = np.maximum(B.level + _sortedQuantile(both, probabilities), 0)
    return B


def scoresAtStep(average):
    """Score at step h alone, from the averages over the first h steps.

    Port of ``scoresAtStep.m``. ``average[..., h-1]`` is the mean of a score
    over forecast steps 1 to h (one row per window, or a single vector); the
    score of step h alone is ``h*average(h) - (h-1)*average(h-1)``.
    """
    average = np.asarray(average, dtype=float)
    steps = np.arange(1, average.shape[-1] + 1, dtype=float)
    previous = np.concatenate([np.zeros(average.shape[:-1] + (1,)), average[..., :-1]], axis=-1)
    return steps * average - (steps - 1) * previous


def forecastScoresByHorizon(data1, datalatest, curvesforecasts1, curvesforecasts2, forecastingperiod, baselineWindow=1):
    """Forecast scores of the model and of the flat baseline at every horizon.

    Port of ``forecastScoresByHorizon.m``. The inputs are those of
    :func:`computeforecastperformance`; the baseline (:func:`baselineForecast`)
    is built from the observations of the calibration window and scored with
    the functions that score the model, on the same held-out observations.

    Returns
    -------
    scores : ndarray, 2h-by-11 (0-by-11 when the data do not cover the horizon)
        One row per model (0 = baseline, 1 = growth model) and horizon; columns
        as in ``BYHORIZON_COLUMNS``. Columns 3 to 6 (MAE, MSE, coverage of the
        95% prediction interval in %, WIS) summarize forecast steps 1 to h
        together, as in ``performance-forecasting-*.csv``; column 7 is the WIS
        of the baseline over the same steps and column 8 the ratio (below 1:
        the model is better than the baseline). Columns 9 to 11 are the
        absolute error, the coverage (0 or 100) and the WIS of step h alone.
    baseline : Struct or None
        Output of :func:`baselineForecast`.
    """
    c1 = np.atleast_2d(np.asarray(curvesforecasts1, dtype=float))
    c2 = np.atleast_2d(np.asarray(curvesforecasts2, dtype=float))
    datalatest = np.atleast_2d(np.asarray(datalatest, dtype=float))
    tf2 = np.asarray(data1).shape[0]
    h = int(forecastingperiod)

    scores = np.zeros((0, len(BYHORIZON_COLUMNS)))
    if h < 1:
        return scores, None

    calibration = np.asarray(data1)
    yc = calibration[:, 1] if calibration.ndim == 2 and calibration.shape[1] >= 2 else datalatest[:tf2, 1]

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        perf = computeforecastperformance(data1, datalatest, c1, c2, h)
        _, WISFS, _, issued = computeWIS(data1, datalatest, c2, h)
        truth = _forecast_truth(datalatest, tf2, h, data1)
        wis_step = wis_from_quantiles(issued, truth)
    MSEFS, MAEFS, PIFS = perf[6], perf[7], perf[8]

    baseline = baselineForecast(yc, h, baselineWindow)

    # curves in the layout of the model curves: calibration rows hold the data
    # (they are not scored), forecast rows hold the baseline
    hasInterval = bool(np.all(np.isfinite(baseline.samples)))
    samples = baseline.samples if hasInterval else np.tile(baseline.point[:, None], (1, 2))
    base1 = np.concatenate([yc, baseline.point])[:, None]
    base2 = np.vstack([np.tile(yc[:, None], (1, samples.shape[1])), samples])

    perfB = computeforecastperformance(data1, datalatest, base1, base2, h)
    MSEFS_base, MAEFS_base, PIFS_base = perfB[6], perfB[7], perfB[8].copy()
    if hasInterval:
        _, WISFS_base, _, issued_base = computeWIS(data1, datalatest, base2, h)
        wis_step_base = wis_from_quantiles(issued_base, truth)
    else:
        # too few past errors for an interval: point scores only
        WISFS_base = np.column_stack([np.arange(1, h + 1), np.full(h, np.nan)])
        PIFS_base[:, 1] = np.nan
        wis_step_base = np.full(h, np.nan)
        issued_base = np.full((h, len(ALPHAQUANTILES)), np.nan)
        warn(
            "GrowthPredict:BaselineWithoutInterval",
            "The calibration window is too short to give the flat baseline an interval "
            "(%d observations, window %d, horizon %d). Its MAE and MSE are reported; its WIS and coverage are not."
            % (tf2, baseline.window, h),
        )

    horizons = np.arange(1, h + 1, dtype=float)

    def block(model, MAE, MSE, PI, WIS, wis_at_lead, point, quantiles):
        lower, upper = quantiles[:, 1], quantiles[:, 21]
        valid = np.isfinite(truth) & np.isfinite(lower) & np.isfinite(upper)
        covered = np.where(valid, 100.0 * ((truth >= lower) & (truth <= upper)), np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            relative = np.where(WISFS_base[:, 1] > 0, WIS / WISFS_base[:, 1], np.nan)
        return np.column_stack([
            np.full(h, float(model)), horizons, MAE, MSE, PI, WIS, WISFS_base[:, 1], relative,
            np.abs(truth - point), covered,
            wis_at_lead,
        ])  # fmt: skip

    scores = np.vstack([
        block(0, MAEFS_base[:, 1], MSEFS_base[:, 1], PIFS_base[:, 1], WISFS_base[:, 1],
              wis_step_base, baseline.point, issued_base),
        block(1, MAEFS[:, 1], MSEFS[:, 1], PIFS[:, 1], WISFS[:, 1],
              wis_step, np.median(c1[tf2:tf2+h], axis=1), issued),
    ])  # fmt: skip

    return scores, baseline


def forecastSummaryByHorizon(scores, horizon):
    """Average forecast scores over the rolling windows, by model and horizon.

    Port of ``forecastSummaryByHorizon.m`` (``subepidemicRollingSummary.m`` of
    the SubEpiPredict toolbox, with the MAE at a single step added).

    Parameters
    ----------
    scores : array, one row per window, model and horizon
        Columns: window start, model, horizon, MAE, MSE, coverage of the 95%
        PI (%), WIS, WIS of the baseline. Direct lead scores, when supplied,\n        support verification with missing earlier outcomes. Model 0
        is the baseline. The scores of horizon h are averages over the first h
        steps of a forecast.
    horizon : int
        The largest horizon.

    Returns
    -------
    summary : ndarray, one row per model and horizon, 15 columns
        1 model; 2 horizon h; 3 number of windows with a score; 4 MAE over the
        first h steps, mean over the windows; 5 coverage of the 95% PI over the
        first h steps (%); 6 WIS over the first h steps; 7 WIS relative to the
        baseline, ratio of means (windows with large counts weigh more); 8 the
        same, typical ratio (geometric mean over the windows of the ratio;
        every window weighs the same); 9 share of windows on which the model's
        WIS is below the baseline's (a tie counts half); 10 MAE relative to the
        baseline, ratio of means; 11 WIS at step h alone; 12 WIS at step h
        alone relative to the baseline; 13 coverage of the 95% PI at step h
        alone (%): the share of windows whose interval held the observation;
        14 MAE at step h alone; 15 MAE at step h alone relative to the baseline.
    columns : list of str
    """
    columns = list(SUMMARY_COLUMNS)
    ncol = len(columns)
    scores = np.asarray(scores, dtype=float)
    if scores.size == 0:
        return np.zeros((0, ncol)), columns
    scores = np.atleast_2d(scores)
    horizon = int(horizon)
    windows = np.unique(scores[:, 0])
    models = np.unique(scores[:, 1])
    nWindows = windows.size

    # scores of each model as window-by-horizon arrays (NaN where there is no row)
    maeOf, covOf, wisOf = [], [], []
    leads = []
    for model in models:
        mae = np.full((nWindows, horizon), np.nan)
        cov = np.full((nWindows, horizon), np.nan)
        wis = np.full((nWindows, horizon), np.nan)
        rowsModel = scores[scores[:, 1] == model, :]
        windowIndex = np.searchsorted(windows, rowsModel[:, 0])
        for k in range(rowsModel.shape[0]):
            h = int(rowsModel[k, 2])
            if 1 <= h <= horizon:
                mae[windowIndex[k], h - 1] = rowsModel[k, 3]
                cov[windowIndex[k], h - 1] = rowsModel[k, 5]
                wis[windowIndex[k], h - 1] = rowsModel[k, 6]
        step = np.stack([scoresAtStep(a) for a in (mae, cov, wis)], axis=-1)
        # Differencing the running means leaves rounding error of the order of 1e-14,
        # which showed as a coverage of -0.0. Where columns 10 to 12 hold the score
        # computed directly for step h, and it agrees with the difference, the direct
        # value is used (v1.2.1). It is also used when a missing earlier outcome
        # prevents differencing. Other content of those columns is ignored, as before.
        if scores.shape[1] >= 12:
            for row, window in zip(rowsModel, windowIndex):
                col = int(row[2]) - 1
                if 0 <= col < horizon:
                    current = step[window, col]
                    direct = row[9:12]
                    missing = ~np.isfinite(current)
                    with np.errstate(invalid="ignore"):
                        agrees = np.isfinite(direct) & ~missing & (np.abs(direct - current) <= 1e-8 * np.maximum(1, np.abs(current)))
                    use = missing | agrees
                    step[window, col, use] = direct[use]
        leads.append(step)
        maeOf.append(mae)
        covOf.append(cov)
        wisOf.append(wis)

    baseIdx = np.flatnonzero(models == 0)
    base = int(baseIdx[0]) if baseIdx.size else None
    nothing = np.full((nWindows, horizon), np.nan)

    def ratioOfSums(a, b, both):
        if np.any(both) and np.sum(b[both]) > 0:
            return np.sum(a[both]) / np.sum(b[both])
        return np.nan

    rows = []
    for m, model in enumerate(models):
        maeM, covM, wisM = maeOf[m], covOf[m], wisOf[m]
        # scores at step h alone
        maeStep, covStep, wisStep = np.moveaxis(leads[m], -1, 0)
        if base is None:
            maeB = wisB = wisStepB = maeStepB = nothing
        else:
            maeB, wisB = maeOf[base], wisOf[base]
            maeStepB, _, wisStepB = np.moveaxis(leads[base], -1, 0)
        for h in range(horizon):
            row = np.full(ncol, np.nan)
            row[0] = model
            row[1] = h + 1
            have = np.isfinite(maeM[:, h])
            row[2] = np.sum(have)
            if np.any(have):
                row[3] = np.mean(maeM[have, h])
            haveCov = np.isfinite(covM[:, h])
            if np.any(haveCov):
                row[4] = np.mean(covM[haveCov, h])
            haveWIS = np.isfinite(wisM[:, h])
            if np.any(haveWIS):
                row[5] = np.mean(wisM[haveWIS, h])
            both = haveWIS & np.isfinite(wisB[:, h])
            if np.any(both):
                row[6] = ratioOfSums(wisM[:, h], wisB[:, h], both)
                positive = both & (wisM[:, h] > 0) & (wisB[:, h] > 0)
                if np.any(positive):
                    row[7] = float(np.exp(np.mean(np.log(wisM[positive, h] / wisB[positive, h]))))
                if model != 0:
                    better = np.sum(wisM[both, h] < wisB[both, h]) + 0.5 * np.sum(wisM[both, h] == wisB[both, h])
                    row[8] = better / np.sum(both)
            row[9] = ratioOfSums(maeM[:, h], maeB[:, h], have & np.isfinite(maeB[:, h]))
            haveStep = np.isfinite(wisStep[:, h])
            if np.any(haveStep):
                row[10] = np.mean(wisStep[haveStep, h])
            row[11] = ratioOfSums(wisStep[:, h], wisStepB[:, h], haveStep & np.isfinite(wisStepB[:, h]))
            haveCovStep = np.isfinite(covStep[:, h])
            if np.any(haveCovStep):
                row[12] = np.mean(covStep[haveCovStep, h])
            haveMaeStep = np.isfinite(maeStep[:, h])
            if np.any(haveMaeStep):
                row[13] = np.mean(maeStep[haveMaeStep, h])
            row[14] = ratioOfSums(maeStep[:, h], maeStepB[:, h], haveMaeStep & np.isfinite(maeStepB[:, h]))
            rows.append(row)

    summary = np.vstack(rows) if rows else np.zeros((0, ncol))
    return summary, columns
