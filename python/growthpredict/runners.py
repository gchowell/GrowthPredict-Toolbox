"""Fit and forecast runners: rolling-window calibration with a parametric bootstrap.

Python port of ``Run_Fit_GrowthModels.m`` and ``Run_Forecasting_GrowthModels.m``.

The two MATLAB runners share almost all of their code; here both call one
implementation, :func:`_run`, and differ only where the MATLAB files differ.

Completed runs are archived separately in ``./output/runs`` with the MATLAB file names: one MAT file
per window (``Forecast-growthModel-*.mat``, written with ``scipy.io.savemat``),
MAT files with the rolling summaries, and the CSV files
``parameters-``, ``MCSES-``, ``SCIS-``, ``diagnostics-``, ``AICcs-``,
``performance-calibration-`` and ``performance-forecasting-rollingwindow``.
``inference-status.csv`` records statistical eligibility at each window start.
Skipped model forecasts and trajectories are NaN, including the last-window
return value. Baseline scores remain available when outcomes are observed.
"""

from __future__ import annotations

import os

import numpy as np

from . import io as gpio
from .aicc import getAICc, growthAICcCountAdjustment
from .errors import GrowthPredictError, warn
from .fitting import fit_model, initialParams
from .inference import growthInferenceValidity, write_inference_status
from .metrics import (
    ALPHAQUANTILES,
    boundHitFractions,
    computeforecastperformance,
    computeQuantiles,
    computeWIS,
    forecastScoresByHorizon,
    forecastSummaryByHorizon,
    intervalLogWidth,
    pointForecast,
    quantileMCSE,
)
from .noise import AddErrorStructure, estimatePearsonDispersion
from .options import options_fit, options_forecast, resolve_options
from .utils import adjustLastWindowStart, get_rng, load_timeseries, quantile, validate_window_data

__all__ = ["Run_Fit_GrowthModels", "Run_Forecasting_GrowthModels"]

# Resamples of the bootstrap estimates behind the Monte Carlo standard errors of the
# interval limits (B2 = 500 in QuantDiffForecast).
MCSE_RESAMPLES = 500

_PARAMLABELS = ["r", "p", "a", "K", "I0", "alpha", "d"]


def Run_Fit_GrowthModels(
    tstart1_pass=None,
    tend1_pass=None,
    windowsize1_pass=None,
    options_pass=None,
    fitopts_pass=None,
    *,
    input_dir="./input",
    output_dir="./output",
    plot=True,
    verbose=True,
    rng=None,
):
    """Fit a growth model to one or more calibration windows, with quantified uncertainty.

    Port of ``Run_Fit_GrowthModels.m``.

    Parameters
    ----------
    tstart1_pass, tend1_pass : int, optional
        One-based row where the first and the last window start. ``None`` uses
        the value of the options.
    windowsize1_pass : int, optional
        Calibration length.
    options_pass : function or Options, optional
        Options function (e.g. ``options_fit_mpox``) or :class:`Options`
        object; default ``options_fit``.
    fitopts_pass : dict, optional
        Optimizer settings added to the defaults, e.g.
        ``{'rBounds': [1e-3, 50]}`` to set the interval of r (see ``fit_model``).
    input_dir, output_dir : str
        Folders for the data file and the results (MATLAB: ``./input``, ``./output``).
    plot : bool
        Draw the figure of each window (figure number 100 + window start).
    verbose : bool
        Print the summary of the run.
    rng : numpy.random.Generator, optional
        Random stream; default is the toolbox stream (``growthpredict.rng(seed)``).

    Returns
    -------
    AICcs : ndarray, one row per window
        ``[window start, AICc, part1, part2, numparams]``.
    fit_model1 : ndarray
        Bootstrap model trajectories of the last window (one column per refit).
    """
    return _run(
        "fit", tstart1_pass, tend1_pass, windowsize1_pass, None, options_pass, fitopts_pass,
        input_dir, output_dir, plot, verbose, rng,
    )[:2]  # fmt: skip


def Run_Forecasting_GrowthModels(
    tstart1_pass=None,
    tend1_pass=None,
    windowsize1_pass=None,
    forecastingperiod_pass=None,
    options_pass=None,
    fitopts_pass=None,
    *,
    input_dir="./input",
    output_dir="./output",
    plot=True,
    verbose=True,
    rng=None,
    return_scores=False,
):
    """Fit a growth model and forecast, for one or more windows, with quantified uncertainty.

    Port of ``Run_Forecasting_GrowthModels.m``. The arguments are those of
    :func:`Run_Fit_GrowthModels` plus ``forecastingperiod_pass``, the forecast
    horizon; the default options are ``options_forecast``.

    Returns
    -------
    AICcs : ndarray, one row per window
        ``[window start, AICc, part1, part2, numparams]``.
    forecast_model1 : ndarray
        Bootstrap model trajectories (calibration and forecast rows) of the
        last window, one column per refit.
    scoresByHorizon, summaryByHorizon : ndarray
        Only with ``return_scores=True`` (the third and fourth outputs of the
        MATLAB function): the forecast scores of the model and of the flat
        baseline at every horizon, one row per window, model and horizon
        (``performance-forecasting-byHorizon-*.csv``), and their averages over
        the windows (``performance-forecasting-summary-*.csv``). See
        :func:`growthpredict.forecastScoresByHorizon` and
        :func:`growthpredict.forecastSummaryByHorizon`. The averaging window of
        the baseline is 1 (the last observation); pass
        ``fitopts_pass={'baselineWindow': 7}`` for daily data with a weekly
        reporting cycle.
    """
    out = _run(
        "forecast", tstart1_pass, tend1_pass, windowsize1_pass, forecastingperiod_pass, options_pass,
        fitopts_pass, input_dir, output_dir, plot, verbose, rng,
    )  # fmt: skip
    return out if return_scores else out[:2]


def _ci(P, Phatss, k):
    """[estimate, 2.5% and 97.5% quantile of the bootstrap refits] of parameter k."""
    return np.array([P[k], quantile(Phatss[:, k], 0.025), quantile(Phatss[:, k], 0.975)])


def _run(
    mode, tstart1_pass, tend1_pass, windowsize1_pass, forecastingperiod_pass, options_pass, fitopts_pass,
    input_dir, output_dir, plot, verbose, rng,
):  # fmt: skip

    forecast_mode = mode == "forecast"

    rng = get_rng(rng)

    if plot:
        import matplotlib.pyplot as plt

        from .plotting import draw_window_figure

        plt.close("all")

    # <============================================================================>
    # <=================== Load parameter values supplied by user =================>
    # <============================================================================>

    opts = resolve_options(options_pass, options_forecast if forecast_mode else options_fit)

    # Results are written to ./output; create it when missing.
    os.makedirs(output_dir, exist_ok=True)

    # <============================================================================>
    # <================================ Datasets properties =======================>
    # <============================================================================>

    DT = 1

    caddisease = opts.caddisease
    datatype = opts.datatype

    # <=============================================================================>
    # <=========================== Parameter estimation ============================>
    # <=============================================================================>

    method1 = opts.method1  # Type of estimation method: 0 = LSQ

    d = 1

    dist1 = opts.dist1  # type of error structure:

    # LSQ=0,
    # MLE Poisson=1,
    # Pearson chi-squard=2,
    # MLE (Neg Binomial)=3, with VAR=mean+alpha*mean;
    # MLE (Neg Binomial)=4, with VAR=mean+alpha*mean^2;
    # MLE (Neg Binomial)=5, with VAR=mean+alpha*mean^d;

    numstartpoints = opts.numstartpoints  # Number of initial guesses for the multi-start optimization

    numstartpoints_boot = 1  # Box-wide start points for each bootstrap refit (a jittered copy of the best fit and the best fit itself are always added)

    fitopts = {"logscale": True, "useParallel": False}  # optimizer settings, see fit_model

    # Optional last input: a dict whose entries are added to (or replace) the optimizer
    # settings above, e.g. {'rBounds': [1e-3, 50]} to set the interval of r.
    if fitopts_pass is not None and (not isinstance(fitopts_pass, dict) or len(fitopts_pass) > 0):
        if not isinstance(fitopts_pass, dict):
            raise GrowthPredictError(
                "GrowthPredict:fitopts", "fitopts_pass must be a dict, e.g. {'rBounds': [1e-3, 50]}."
            )
        fitopts.update(fitopts_pass)

    # Averaging window of the flat baseline the forecasts are compared with (baselineForecast):
    # 1 = the last observation. It travels with the optional settings but is not an optimizer setting.
    baselineWindow = fitopts.pop("baselineWindow", None)
    if baselineWindow is None or np.size(baselineWindow) == 0:
        baselineWindow = opts.baselineWindow
    if not (isinstance(baselineWindow, (int, float, np.integer, np.floating)) and not isinstance(baselineWindow, bool)
            and np.isfinite(baselineWindow) and baselineWindow >= 1 and baselineWindow == int(baselineWindow)):  # fmt: skip
        raise GrowthPredictError(
            "GrowthPredict:baselineWindow", "fitopts_pass['baselineWindow'] must be a positive integer."
        )
    baselineWindow = int(baselineWindow)

    if not np.isfinite(opts.B) or opts.B < 1 or opts.B != int(opts.B):
        raise GrowthPredictError("GrowthPredict:BootstrapSize", "B must be a positive integer.")
    M = int(opts.B)  # number of bootstrap realizations to characterize parameter uncertainty

    # <==============================================================================>
    # <============================== Growth model ==================================>
    # <==============================================================================>

    flag1 = opts.flag1  # growth model
    model_name1 = opts.model_name1

    fixI0 = opts.fixI0  # 0=Estimate the initial number of cases; 1 = Fix it to the first data point

    # <==============================================================================>
    # <======================== Load epidemic data ==================================>
    # <==============================================================================>

    data, cadfilename1 = load_timeseries(opts.cadfilename1, input_dir)

    # <==============================================================================>
    # <========================== Forecasting parameters ============================>
    # <==============================================================================>

    if forecast_mode:
        getperformance = bool(opts.getperformance)
        forecastingperiod = _index(opts.forecastingperiod if forecastingperiod_pass is None else forecastingperiod_pass)
    else:
        getperformance = True
        forecastingperiod = 0

    # <==================================================================================>
    # <========================== Parameters of the rolling window analysis =============>
    # <==================================================================================>

    tstart1 = _index(opts.tstart1 if tstart1_pass is None else tstart1_pass)
    tend1 = _index(opts.tend1 if tend1_pass is None else tend1_pass)
    windowsize1 = _index(opts.windowsize1 if windowsize1_pass is None else windowsize1_pass)


    # <==================================================================================>
    # ============================ Rolling window analysis ==============================>
    # <==================================================================================>

    acc = {
        name: []
        for name in (
            "param_rs", "param_as", "param_ps", "param_Ks", "param_I0s", "param_alphas", "param_ds",
            "MCSES", "MCSE_LBs", "MCSE_UBs", "MCSE_SCIs", "SCIs",
            "param_bootmedians", "estimOutsideCIs", "fracLBs", "fracUBs",
            "startAgreements", "startDiagnostics", "bestFitOnBounds", "RMSECSS", "MSECSS", "MAECSS", "PICSS", "MISCSS",
            "RMSEFSS", "MSEFSS", "MAEFSS", "PIFSS", "MISFSS", "WISCSS", "WISFSS", "quantilescs",
            "quantilesfs", "AICcs", "scoresByHorizon",
        )
    }  # fmt: skip

    if tstart1 < 1 or tend1 < 1 or windowsize1 < 3 or forecastingperiod < 0:
        raise GrowthPredictError("GrowthPredict:windows", "Use positive starts, at least three rows and a nonnegative horizon.")
    nrows = data.shape[0]

    tend1, tend1Adjusted = adjustLastWindowStart(tend1, windowsize1, nrows)

    if tend1Adjusted and verbose:
        print("adjusting tend1")

    if tstart1 > tend1:
        warn(
            "GrowthPredict:windows",
            "incompatible tstart and tend values: the first window starts at row %d, the last possible "
            "window of %d observations starts at row %d. Nothing was run." % (tstart1, windowsize1, tend1),
        )
        return np.zeros((0, 5)), np.zeros((0, 0)), np.zeros((0, 12)), np.zeros((0, 15))

    use_default_initial = validate_window_data(
        data, tstart1, tend1, windowsize1, forecastingperiod, method1, fixI0, fitopts)
    output_dir = gpio.begin_run(output_dir, mode, opts, data, cadfilename1, tstart1, tend1,
                                windowsize1, forecastingperiod, fitopts, baselineWindow, rng)
    names = gpio.OutputNames(
        output_dir, cadfilename1, flag1, fixI0, method1, dist1, windowsize1, forecastingperiod, caddisease, datatype
    )

    windows = list(range(tstart1, tend1 + 1))

    # Bootstrap counts across all rolling windows (reporting only).
    requestedBootstrap = M * len(windows)
    acceptedBootstrap = 0
    status_rows = []
    inference_rows = []

    fit_model1 = np.zeros((0, 0))
    forecast_model1 = np.zeros((0, 0))

    for i in windows:  # rolling window analysis

        if plot and (tend1 - tstart1) > 10:
            plt.close("all")

        t_window = np.arange(i - 1, i - 1 + windowsize1)  # zero-based rows of the window

        # calibration data
        datac = data[t_window, 1].copy()
        timevect1 = DT * data[t_window, 0]

        # calibration and future data
        data_all = data[i - 1 :, 1].copy()
        timevect_all = DT * data[i - 1 :, 0]

        # Screen the actual observations before a zero first point can be
        # replaced by the integration seed. Full bounds may free the state.
        conditioned = use_default_initial
        if fixI0 == 1 and not use_default_initial:
            if np.size(fitopts["LB"]) != 7 or np.size(fitopts["UB"]) != 7:
                raise GrowthPredictError("GrowthPredict:fit_model:SuppliedBounds",
                                         "Expected seven entries per bound.")
            conditioned = bool(np.ravel(fitopts["LB"])[4] == np.ravel(fitopts["UB"])[4] == datac[0])
        info = growthInferenceValidity(datac, conditioned, flag1, method1, dist1)
        # Both accepted and skipped MAT files must pass the same run identity
        # checks. Use the original calibration, targets and dates on a skip.
        datalatest = data[i - 1 :, 0:2]
        metadata = dict(
            run_id=os.path.basename(output_dir), cadfilename1=cadfilename1, caddisease=caddisease,
            datatype=datatype, method1=method1, dist1=dist1, numstartpoints=numstartpoints,
            numstartpoints_boot=numstartpoints_boot, M=M, flag1=flag1, model_name1=model_name1, fixI0=fixI0,
            getperformance=int(getperformance), forecastingperiod=forecastingperiod, windowsize1=windowsize1,
            tstart1=tstart1, tend1=tend1, i=i, DT=DT, data=data, datalatest=datalatest,
            data_all=_col(data_all), timevect1=_col(timevect1), timevect_all=_col(timevect_all),
            startDiagnosticNames=",".join(gpio.START_DIAGNOSTIC_COLUMNS),
        )

        def unavailable(info, fit=None, aicc=None, bootstrap=None):
            inference_rows.append((i, info))
            if bootstrap is None:
                status_rows.append([i, np.nan if fit is None else fit.flagg,
                                    int(info.conditionOnFirst), 0, 0, 0, 0])
            return _record_unavailable(names.window_mat(i, tend1), metadata, info, acc, baselineWindow,
                                       fit, aicc, bootstrap)

        if not info.fitEligible:
            fit_model1, forecast_model1 = unavailable(info)
            continue

        # first data point cannot be zero
        if use_default_initial and datac[0] == 0:
            warn(
                "GrowthPredict:FirstPointZero",
                "Window %d: the first data point is zero; it is replaced by 0.01 for the fit. "
                "Consider fixI0 = 0 or a later tstart1." % i,
            )
            datac[0] = 0.01

        data1 = np.column_stack([data[t_window, 0], datac])

        params0 = initialParams(datac, flag1)

        fit_d = fit_model(data1, params0, fixI0, numstartpoints, DT, flag1, 0, fitopts, method1=method1, rng=rng)

        P_model1d = fit_d.P
        fitcurve_model1d = fit_d.fitcurve
        fval = fit_d.fval
        exitflag_model1d = fit_d.flagg
        fitDiagnostics_model1d = fit_d.fitDiagnostics
        initialguess = fit_d.initialguess

        if not _accepted(fit_d):
            path = os.path.join(output_dir, f"failed-observed-{i}.mat")
            gpio.save_mat(path, dict(i=i, fval=fval, exitflag_model1d=exitflag_model1d,
                                     fitDiagnostics_model1d=fitDiagnostics_model1d))
            raise GrowthPredictError("GrowthPredict:ObservedFitFailed",
                                     f"Window {i}: observed fit did not converge. No inference issued. See {path}")
        conditioned = bool(fitDiagnostics_model1d.conditionOnFirst)
        info = growthInferenceValidity(data[t_window, 1], conditioned, flag1, method1, dist1, P_model1d, fval)
        if info.nearZeroShape:
            warn("GrowthPredict:NearZeroShape",
                 f"Window {i}: Richards shape is close to zero. Inspect parameter identifiability.")
        if not info.fitEligible:
            fit_model1, forecast_model1 = unavailable(info, fit_d)
            continue
        # getAICc raises GrowthPredict:getAICc:tooFewData when the window has fewer
        # than k + 2 informative observations. One rule for both runners (before
        # v1.2.0 they compared numparams with the window length, with > in one
        # runner and >= in the other, and a too-short window gave AICc = Inf).

        # Count likelihoods: complete fval to the full log-likelihood of the informative
        # observations on the specified observation scale (zero for least squares).
        fvalAdjustAICc, _ = growthAICcCountAdjustment(method1, data1[:, 1], conditioned)

        AICc, part1, part2, numparams, nEff = getAICc(
            method1, dist1, flag1, conditioned, fval, data1.shape[0], fvalAdjustAICc, fitDiagnostics_model1d.nFree
        )

        aicc_row = [i, AICc, part1, part2, numparams]
        if not info.bootstrapEligible:
            fit_model1, forecast_model1 = unavailable(info, fit_d, aicc_row)
            continue

        poissonFallback = False  # set when dist1=2 is requested but the data are not over-dispersed

        if method1 == 0 and dist1 == 1:

            factor1 = 1.0

        elif method1 == 0 and dist1 == 2:  # estimate <factor1>, the variance to mean ratio that scales the NB error structure

            # Pearson dispersion of the data around the FITTED curve (quasi-Poisson estimator),
            # so that the epidemic trend is not counted as noise.
            # numparams also counts the Gaussian variance of the least-squares fit, hence the -1.
            factor1, dispInfo = estimatePearsonDispersion(data1[:, 1], fitcurve_model1d, numparams - 1, 1, conditioned)

            if not np.isfinite(factor1):
                warn(
                    "GrowthPredict:Dispersion",
                    "Window %d: the dispersion cannot be estimated (%d usable points for %d curve parameters). "
                    "Using Poisson bootstrap noise for this window." % (i, dispInfo.nUsed, numparams - 1),
                )

            # VAR = factor1*mean needs factor1 > 1. Not over-dispersed -> Poisson noise for THIS
            # window's bootstrap only (dist1_boot); dist1 and the output file names are unchanged.
            if not np.isfinite(factor1) or factor1 <= 1:
                poissonFallback = True
                factor1 = 1.0

        elif method1 == 0 and dist1 == 0:  # normal distribution of the error structure

            # Only fitted curve parameters consume residual degrees of freedom.
            # The extra variance parameter belongs to the AICc penalty.
            residual_df = nEff - fitDiagnostics_model1d.nFree
            if residual_df <= 0:
                raise GrowthPredictError(
                    "GrowthPredict:GaussianDegreesOfFreedom",
                    "Gaussian bootstrap variance requires more informative observations "
                    "than free curve parameters. Increase the calibration period.",
                )
            var1 = np.sum((fitcurve_model1d - datac) ** 2) / residual_df
            if not np.isfinite(var1) or var1 <= 0:
                info.status = "INVALID_RESIDUAL_VARIANCE"
                info.bootstrapEligible = info.forecastEligible = False
                fit_model1, forecast_model1 = unavailable(info, fit_d, aicc_row)
                continue
            factor1 = float(np.sqrt(var1))

        elif method1 == 1:

            dist1 = 1
            factor1 = 1.0

        elif method1 == 3:

            dist1 = 3
            factor1 = P_model1d[5]  # alpha; VAR=mean+alpha*mean

        elif method1 == 4:

            dist1 = 4
            factor1 = P_model1d[5]  # alpha; VAR=mean+alpha*mean^2

        elif method1 == 5:

            dist1 = 5
            factor1 = P_model1d[5]  # alpha; VAR=mean+alpha*mean^d
            d = P_model1d[6]

        else:
            raise GrowthPredictError(
                "GrowthPredict:errorStructure",
                "dist1 = %g cannot be combined with method1 = %g. With least squares (method1 = 0) "
                "use dist1 = 0, 1 or 2." % (dist1, method1),
            )

        names.dist1 = dist1

        # <===========================================================================================>
        # <======= Derive parameter uncertainty of the best fitting models and save results ==========>
        # <===========================================================================================>

        ntot = windowsize1 + max(forecastingperiod, 0)

        fit_model1 = np.zeros((windowsize1, M))
        forecast_model1 = np.zeros((ntot, M))
        forecast_model12 = np.zeros((ntot, 20 * M))

        Phatss_model1 = np.zeros((M, 7))

        dist1_boot = dist1  # noise model of this window's bootstrap
        if poissonFallback:
            dist1_boot = 1

        # Every bootstrap refit uses the parameter bounds of the fit to the observed data and
        # starts from that fit (see fit_model, 'Bounds of bootstrap refits').
        fitopts_boot = dict(fitopts)
        fitopts_boot["LB"] = fitDiagnostics_model1d.LB
        fitopts_boot["UB"] = fitDiagnostics_model1d.UB

        bootLB = np.full((M, 7), np.nan)  # optimizer box of every bootstrap refit
        bootUB = np.full((M, 7), np.nan)

        f_model1_sims = np.zeros((windowsize1, M))

        cumfit = np.cumsum(fitcurve_model1d)

        timevect2 = timevect1

        # Keep both attempts for audit. Never replace a difficult dataset by a
        # different random draw, or include a fallback fit in a percentile.
        bootExitflag = np.full((M, 2), np.nan)
        bootFval = np.full((M, 2), np.nan)
        bootAttempts = np.zeros((M, 2))
        bootAccepted = np.zeros(M, dtype=bool)
        bootErrors = np.full((M, 2), "", dtype=object)
        for j in range(M):
            f_model1_sim = AddErrorStructure(cumfit, 1, dist1_boot, factor1, d, rng=rng, fixI0=conditioned)[:, 0]
            f_model1_sims[:, j] = f_model1_sim
            data1b = np.column_stack([data[t_window, 0], f_model1_sim])
            seed = P_model1d
            for retry, starts in enumerate((numstartpoints_boot, max(3, numstartpoints_boot))):
                refit_opts = fitopts_boot
                if retry:
                    # A smaller step can resolve a stalled search in scaled
                    # coordinates. Keep any explicit step and solver budgets.
                    optim = dict(fitopts_boot.get("optimOptions") or {})
                    optim.setdefault("FiniteDifferenceStepSize", 1e-8)
                    refit_opts = dict(fitopts_boot, optimOptions=optim)
                try:
                    fit_b = fit_model(data1b, seed, int(conditioned), starts, DT, flag1,
                                      forecastingperiod, refit_opts, method1=method1, rng=rng)
                except GrowthPredictError as exc:
                    if exc.identifier not in _RETRYABLE:
                        raise
                    bootExitflag[j, retry] = -np.inf
                    bootErrors[j, retry] = exc.identifier
                    continue
                bootExitflag[j, retry] = fit_b.flagg
                bootFval[j, retry] = fit_b.fval
                bootAttempts[j, retry] = fit_b.fitDiagnostics.attempts
                if _accepted(fit_b):
                    bootAccepted[j] = True
                    break
                if np.isfinite(fit_b.fval) and np.isfinite(fit_b.P).all():
                    seed = fit_b.P
            if not bootAccepted[j]:
                continue

            P_model1 = fit_b.P
            forecastcurve_model1 = fit_b.forecastcurve
            timevect2 = fit_b.timevect2

            # Diagnostics use the K floor at this refit's I0. Subsequent
            # refits still receive the unchanged physical parameter box.
            bootLB[j, :] = fit_b.fitDiagnostics.effectiveLB
            bootUB[j, :] = fit_b.fitDiagnostics.UB
            acceptedBootstrap += 1

            fit_model1[:, j] = fit_b.fitcurve

            forecast_model1[:, j] = forecastcurve_model1

            if method1 == 0:

                noisy = AddErrorStructure(
                    np.cumsum(forecastcurve_model1), 20, dist1_boot, factor1, 0, rng=rng, fixI0=conditioned
                )

            else:

                noisy = AddErrorStructure(
                    np.cumsum(forecastcurve_model1), 20, dist1_boot, P_model1[-2], P_model1[-1], rng=rng, fixI0=conditioned
                )

            forecast_model12[:, 20 * j : 20 * (j + 1)] = noisy

            Phatss_model1[j, :] = P_model1

        bootstrap_status = dict(bootExitflag=bootExitflag, bootFval=bootFval,
                                bootAttempts=bootAttempts, bootAccepted=bootAccepted[:, None],
                                bootErrors=bootErrors, effectiveConditionOnFirst=conditioned)
        accepted = int(bootAccepted.sum())
        retried = int(np.count_nonzero(~np.isnan(bootExitflag[:, 1])))
        if accepted != M:
            path = os.path.join(output_dir, f"failed-bootstrap-{i}.mat")
            gpio.save_mat(path, dict(i=i, M=M, f_model1_sims=f_model1_sims, **bootstrap_status))
            raise GrowthPredictError("GrowthPredict:BootstrapIncomplete",
                                     f"Window {i}: {M-accepted} of {M} refits unresolved after retry. "
                                     f"No intervals issued. See {path}")
        status_rows.append([i, exitflag_model1d, int(conditioned), M, accepted, retried, M-accepted])

        info = growthInferenceValidity(data[t_window, 1], conditioned, flag1, method1, dist1, P_model1d,
                                       fval, f_model1_sims)
        if not info.bootstrapEligible:
            fit_model1, forecast_model1 = unavailable(
                info, fit_d, aicc_row, dict(bootstrap_status, f_model1_sims=f_model1_sims))
            continue
        inference_rows.append((i, info))
        acc["AICcs"].append(aicc_row)

        # <==================================================================================================>
        # <========== Get forecast performance metrics for the model =======================================>
        # <==================================================================================================>

        # Point forecast scored by MAE, MSE and RMSE: the issued predictive median
        # (median of the trajectories with observation noise, zero where negative),
        # as in QuantDiffForecast. forecast_model1, the model trajectories without
        # observation noise, is kept for the model_median column of the trajectory file.
        point_model1 = pointForecast(forecast_model12)

        (RMSECS_model1, MSECS_model1, MAECS_model1, PICS_model1, MISCS_model1,
         RMSEFS_model1, MSEFS_model1, MAEFS_model1, PIFS_model1, MISFS_model1) = computeforecastperformance(
            data1, datalatest, point_model1, forecast_model12, forecastingperiod
        )  # fmt: skip

        WISC_model1, WISFS_model1, _, _ = computeWIS(data1, datalatest, forecast_model12, forecastingperiod)

        # store metrics for calibration
        acc["RMSECSS"].append(RMSECS_model1[-1, -1])
        acc["MSECSS"].append(MSECS_model1[-1, -1])
        acc["MAECSS"].append(MAECS_model1[-1, -1])
        acc["PICSS"].append(PICS_model1[-1, -1])
        acc["MISCSS"].append(MISCS_model1[-1, -1])
        acc["WISCSS"].append(WISC_model1)

        # store metrics for short-term forecasts
        if forecastingperiod > 0 and RMSEFS_model1.shape[0] > 0:

            acc["RMSEFSS"].append(RMSEFS_model1[-1, -1])
            acc["MSEFSS"].append(MSEFS_model1[-1, -1])
            acc["MAEFSS"].append(MAEFS_model1[-1, -1])
            acc["PIFSS"].append(PIFS_model1[-1, -1])
            acc["MISFSS"].append(MISFS_model1[-1, -1])
            acc["WISFSS"].append(WISFS_model1[-1, -1])

            # Scores of every horizon, next to those of the flat baseline (model 0), which
            # is built from the observations of this window and scored on the same targets.
            scoresByHorizon_model1, _ = forecastScoresByHorizon(
                data[t_window, :2], datalatest, point_model1, forecast_model12, forecastingperiod, baselineWindow
            )
            if scoresByHorizon_model1.shape[0] > 0:
                acc["scoresByHorizon"].append(
                    np.column_stack([np.full(scoresByHorizon_model1.shape[0], float(i)), scoresByHorizon_model1])
                )

        # <==================================================================================================>
        # <========== Compute quantiles of the calibration and forecasting periods and store ================>
        # <==================================================================================================>

        quantilesc, quantilesf, _ = computeQuantiles(data1, forecast_model12, forecastingperiod)

        acc["quantilescs"].append(quantilesc)
        acc["quantilesfs"].append(quantilesf)

        # <========================================================================================>
        # <================================ Parameter estimates ===================================>
        # <========================================================================================>

        # Point estimate = fit to the observed data (P_model1d); the 95% CI is the 2.5-97.5%
        # percentile range of the bootstrap refits. The bootstrap medians are kept in
        # param_bootmedians.
        param_r = _ci(P_model1d, Phatss_model1, 0)
        param_p = _ci(P_model1d, Phatss_model1, 1)
        param_a = _ci(P_model1d, Phatss_model1, 2)
        param_K = _ci(P_model1d, Phatss_model1, 3)
        param_I0 = _ci(P_model1d, Phatss_model1, 4)
        param_alpha = _ci(P_model1d, Phatss_model1, 5)
        param_d = _ci(P_model1d, Phatss_model1, 6)

        # <========================================================================================>
        # <=========================== Diagnostics of the estimates ===============================>
        # <========================================================================================>

        # A best fit on a bound means the bound, not the data, determined that estimate.
        bestFitOnBound = fitDiagnostics_model1d.atLB | fitDiagnostics_model1d.atUB

        if np.any(bestFitOnBound):
            warn(
                "GrowthPredict:BestFitOnBound",
                "Window %d: the fitted value of %s is on its parameter bound "
                "(bounds are set in fit_model from the data)." % (i, _join(bestFitOnBound)),
            )

        param_bootmedian = np.median(Phatss_model1, axis=0)

        # A fitted value outside its own bootstrap interval signals bootstrap bias (often an
        # estimate on a bound or along a ridge), not a coding error: inspect the fit.
        estimOutsideCI = (P_model1d < quantile(Phatss_model1, 0.025, axis=0)) | (
            P_model1d > quantile(Phatss_model1, 0.975, axis=0)
        )

        if np.any(estimOutsideCI):
            warn(
                "GrowthPredict:EstimateOutsideCI",
                "Window %d: the fitted value of %s lies outside its bootstrap 95%% interval. "
                "Inspect the fit before reporting." % (i, _join(estimOutsideCI)),
            )

        # Share of bootstrap estimates sitting on the optimizer bounds (NaN for fixed parameters).
        # A large share means the interval is set by the box rather than by the data.
        fracLB, fracUB, _, _ = boundHitFractions(Phatss_model1, bootLB, bootUB)

        with np.errstate(invalid="ignore"):
            boundLimited = (fracLB > 0.05) | (fracUB > 0.05)

        if np.any(boundLimited):
            warn(
                "GrowthPredict:BoundLimited",
                "Window %d: more than 5%% of the bootstrap estimates of %s are on a parameter bound; "
                "the confidence interval is limited by the bounds set in fit_model." % (i, _join(boundLimited)),
            )

        if fitDiagnostics_model1d.nConverged == 1 and fitDiagnostics_model1d.nAttempted > 1:
            warn(
                "GrowthPredict:SingleConvergedStart",
                "Window %d: just 1 of %d starts converged. Agreement is undefined."
                % (i, fitDiagnostics_model1d.nAttempted),
            )
        if fitDiagnostics_model1d.startAgreement < 0.5:
            warn(
                "GrowthPredict:StartAgreement",
                "Window %d: only %.0f%% of the converged optimizer starts reached the best objective value; "
                "the likelihood surface may be multimodal. Consider increasing numstartpoints."
                % (i, 100 * fitDiagnostics_model1d.startAgreement),
            )

        acc["param_bootmedians"].append(param_bootmedian)
        acc["estimOutsideCIs"].append(estimOutsideCI.astype(float))
        acc["fracLBs"].append(fracLB)
        acc["fracUBs"].append(fracUB)
        acc["startAgreements"].append(fitDiagnostics_model1d.startAgreement)
        acc["startDiagnostics"].append([fitDiagnostics_model1d[key] for key in gpio.START_DIAGNOSTIC_COLUMNS])
        acc["bestFitOnBounds"].append(bestFitOnBound.astype(float))

        # Standard error of the bootstrap MEAN (the only column before v1.2.0; kept
        # for reference). It is not the precision of the reported interval.
        MCSE = (np.std(Phatss_model1, axis=0, ddof=1) if M > 1 else np.zeros(7)) / np.sqrt(M)

        # Monte Carlo standard errors of the reported interval limits and of the log
        # width, by resampling the bootstrap estimates (as in QuantDiffForecast).
        MCSE_LB, MCSE_UB, MCSE_SCI = quantileMCSE(Phatss_model1, MCSE_RESAMPLES)

        params_ci = np.vstack([param_r, param_p, param_a, param_K, param_I0, param_alpha, param_d])
        SCI = intervalLogWidth(params_ci[:, 1], params_ci[:, 2])

        acc["param_rs"].append(param_r)
        acc["param_as"].append(param_a)
        acc["param_ps"].append(param_p)
        acc["param_Ks"].append(param_K)
        acc["param_I0s"].append(param_I0)
        acc["param_alphas"].append(param_alpha)
        acc["param_ds"].append(param_d)

        acc["MCSES"].append(MCSE)
        acc["MCSE_LBs"].append(MCSE_LB)
        acc["MCSE_UBs"].append(MCSE_UB)
        acc["MCSE_SCIs"].append(MCSE_SCI)
        acc["SCIs"].append(SCI)

        # <========================================================================================>
        # <======================= Plot parameter distributions and the fit / forecast ============>
        # <========================================================================================>

        if plot:
            draw_window_figure(
                100 + i,
                Phatss_model1=Phatss_model1,
                params=(param_r, param_p, param_a, param_K),
                timevect1=timevect1,
                timevect2=timevect2,
                forecast_model12=forecast_model12,
                fit_model1=fit_model1,
                timevect_all=timevect_all,
                data_all=data_all,
                forecastingperiod=forecastingperiod,
                ylabel="%s %s" % (caddisease, datatype),
                model_name1=model_name1,
                all_ylabels=True,
            )

        # <=========================================================================================>
        # <================================ Save the results of this window ========================>
        # <=========================================================================================>

        summary = {key: _stack(val) for key, val in acc.items()}

        window = dict(
            **metadata, **bootstrap_status, inferenceEligible=True, inferenceStatus=info.status,
            inferenceDiagnostics=info, dist1_boot=dist1_boot, poissonFallback=poissonFallback,
            d=d, factor1=factor1, datac=_col(datac), data1=data1, timevect2=_col(timevect2),
            # fit to the observed data
            params0=params0, P_model1d=P_model1d, fitcurve_model1d=_col(fitcurve_model1d), fval=fval,
            exitflag_model1d=exitflag_model1d, fitDiagnostics_model1d=fitDiagnostics_model1d,
            initialguess=initialguess, AICc=AICc, part1=part1, part2=part2, numparams=numparams, nEff=nEff,
            fvalAdjustAICc=fvalAdjustAICc,
            # bootstrap
            Phatss_model1=Phatss_model1, bootLB=bootLB, bootUB=bootUB, f_model1_sims=f_model1_sims,
            fit_model1=fit_model1, forecast_model1=forecast_model1, forecast_model12=forecast_model12,
            # estimates and diagnostics of this window
            param_r=param_r, param_p=param_p, param_a=param_a, param_K=param_K, param_I0=param_I0,
            param_alpha=param_alpha, param_d=param_d, param_bootmedian=param_bootmedian, MCSE=MCSE, SCI=SCI,
            MCSE_LB=MCSE_LB, MCSE_UB=MCSE_UB, MCSE_SCI=MCSE_SCI, point_model1=point_model1,
            B2_resamples=MCSE_RESAMPLES,
            estimOutsideCI=estimOutsideCI, fracLB=fracLB, fracUB=fracUB, bestFitOnBound=bestFitOnBound,
            # performance of this window
            RMSECS_model1=RMSECS_model1, MSECS_model1=MSECS_model1, MAECS_model1=MAECS_model1,
            PICS_model1=PICS_model1, MISCS_model1=MISCS_model1, WISC_model1=WISC_model1,
            RMSEFS_model1=RMSEFS_model1, MSEFS_model1=MSEFS_model1, MAEFS_model1=MAEFS_model1,
            PIFS_model1=PIFS_model1, MISFS_model1=MISFS_model1, WISFS_model1=WISFS_model1,
            quantilesc=quantilesc, quantilesf=quantilesf,
            # rolling summaries up to this window
            **summary,
        )  # fmt: skip

        gpio.save_mat(names.window_mat(i, tend1), window)

    # end rolling window analysis

    summary = {key: _stack(val) for key, val in acc.items()}

    summary["startDiagnosticNames"] = ",".join(gpio.START_DIAGNOSTIC_COLUMNS)
    AICcs = summary["AICcs"]

    scoresByHorizon = summary["scoresByHorizon"] if summary["scoresByHorizon"].size else np.zeros((0, 12))
    summaryByHorizon, _ = forecastSummaryByHorizon(scoresByHorizon, forecastingperiod)

    # save model parameters from tstart1 to tend1
    gpio.save_mat(
        names.summary_mat("parameters", tstart1, tend1),
        {
            key: summary[key]
            for key in (
                "startDiagnosticNames", "param_rs", "param_as", "param_ps", "param_Ks", "param_I0s", "param_alphas", "param_ds",
                "param_bootmedians", "estimOutsideCIs", "fracLBs", "fracUBs", "startAgreements", "startDiagnostics", "bestFitOnBounds",
            )
        },
    )  # fmt: skip

    # save calibration performance metrics from tstart1 to tend1 (AICc, MSE, MAE, coverage 95% PI, MIS, WIS)
    gpio.save_mat(
        names.summary_mat("performanceCalibration", tstart1, tend1),
        {key: summary[key] for key in ("AICcs", "RMSECSS", "MSECSS", "MAECSS", "PICSS", "MISCSS", "WISCSS")},
    )

    # save quantiles of the model fits from tstart1 to tend1
    gpio.save_mat(names.summary_mat("QuantilesCalibration", tstart1, tend1), {"quantilescs": summary["quantilescs"]})

    if forecastingperiod > 0:

        # save forecasting performance metrics from tstart1 to tend1
        gpio.save_mat(
            names.summary_mat("performanceForecasting", tstart1, tend1),
            {key: summary[key] for key in ("RMSEFSS", "MSEFSS", "MAEFSS", "PIFSS", "MISFSS", "WISFSS")},
        )

        # save quantiles of the model forecasts from tstart1 to tend1
        gpio.save_mat(
            names.summary_mat("QuantilesForecastingPerformance", tstart1, tend1),
            {"quantilesfs": summary["quantilesfs"]},
        )

    # <=====================================================================================================>
    # <============================== Save the CSV files of the rolling window analysis ====================>
    # <=====================================================================================================>

    # Actual draws and interval resamples per origin. A skipped fit uses neither.
    summary["M_bootstrap"] = np.asarray(status_rows)[:, 3:4]
    summary["B2_resamples"] = np.asarray([
        [MCSE_RESAMPLES if diag.bootstrapEligible else 0] for _, diag in inference_rows
    ])
    gpio.write_rolling_tables(names, tstart1, tend1, method1, summary)

    gpio.write_diagnostics_table(names, tstart1, tend1, summary)
    write_inference_status(os.path.join(output_dir, "inference-status.csv"), inference_rows)
    gpio.writetable(names.rolling_csv("bootstrap-status-rollingwindow", tstart1, tend1),
                    np.asarray(status_rows), ["time", "observed_exitflag", "condition_on_first",
                                              "requested", "accepted", "retried", "unresolved"])

    gpio.write_performance_calibration(names, tstart1, tend1, windowsize1, summary)

    if forecast_mode and getperformance and forecastingperiod > 0 and summary["MAEFSS"].size > 0:
        gpio.write_performance_forecasting(names, tstart1, tend1, forecastingperiod, summary)

    if forecast_mode and getperformance and forecastingperiod > 0 and scoresByHorizon.shape[0] > 0:
        gpio.write_performance_by_horizon(names, tstart1, tend1, scoresByHorizon, summaryByHorizon, min(baselineWindow, windowsize1))

    if verbose:
        print_options_summary(
            "options_forecast" if forecast_mode else "options_fit", cadfilename1, caddisease, datatype, method1,
            dist1, numstartpoints, M, flag1, model_name1, fixI0, windowsize1, tstart1, tend1,
            forecasting=(getperformance, forecastingperiod) if forecast_mode else None,
        )  # fmt: skip

        # Print counts only; they do not change fitting or retained results.
        print("\nRequested bootstrap datasets: %d" % requestedBootstrap)
        print("Accepted bootstrap datasets: %d" % acceptedBootstrap)
        attempted = sum(row[3] for row in status_rows)
        print("Bootstrap datasets not attempted: %d" % (requestedBootstrap - attempted))
        print("Unresolved bootstrap datasets: %d" % (attempted - acceptedBootstrap))
        omitted = sum(not diag.forecastEligible for _, diag in inference_rows)
        print("Windows without bootstrap inference: %d/%d (%.1f%%)\n"
              % (omitted, len(windows), 100 * omitted / len(windows)))

        if forecast_mode and getperformance and summaryByHorizon.shape[0] > 0:
            print_summary_by_horizon(summaryByHorizon, scoresByHorizon)

    gpio.finish_run(output_dir, verbose)
    return AICcs, (forecast_model1 if forecast_mode else fit_model1), scoresByHorizon, summaryByHorizon


# <============================================================================>
# <================================ Helpers ===================================>
# <============================================================================>


def _record_unavailable(path, metadata, info, acc, baseline_window, fit, aicc, bootstrap):
    """Reserve this origin in every output. Do not reuse the previous fit."""
    i = metadata["i"]
    w, h, M = metadata["windowsize1"], metadata["forecastingperiod"], metadata["M"]
    warn("GrowthPredict:InferenceUnavailable",
         f"Window {i}: {info.status}. No model intervals or forecast issued.")
    raw = metadata["datalatest"]
    cal = raw[:w, :2]
    times = np.r_[cal[:, 0], cal[-1, 0] + np.arange(1, h + 1)] * metadata["DT"]
    fit_curve = np.full((w, M), np.nan)
    forecast = np.full((w + h, M), np.nan)
    point = np.full((w + h, 1), np.nan)
    quantiles = np.full((w + h, len(ALPHAQUANTILES)), np.nan)
    if aicc is None:
        aicc = [i, np.nan, np.nan, np.nan, np.nan]
    acc["AICcs"].append(aicc)
    acc["quantilescs"].append(quantiles[:w])
    acc["quantilesfs"].append(quantiles[w:])
    for key in ("RMSECSS", "MSECSS", "MAECSS", "PICSS", "MISCSS", "WISCSS"):
        acc[key].append(np.nan)
    if h:
        for key in ("RMSEFSS", "MSEFSS", "MAEFSS", "PIFSS", "MISFSS", "WISFSS"):
            acc[key].append(np.nan)
        # Only the baseline is issued. Keep its scores and the model/lead
        # identifiers, explicitly masking even coverage on every model row.
        scores, _ = forecastScoresByHorizon(cal, raw, point, point, h, baseline_window)
        scores[scores[:, 0] == 1, 2:] = np.nan
        acc["scoresByHorizon"].append(np.column_stack([np.full(len(scores), i), scores]))

    if bootstrap is None:
        bootstrap = dict(bootExitflag=np.full((M, 2), np.nan), bootAccepted=np.zeros((M, 1), bool),
                         bootFval=np.full((M, 2), np.nan), bootAttempts=np.zeros((M, 2)),
                         f_model1_sims=np.empty((w, 0)), effectiveConditionOnFirst=info.conditionOnFirst)
    record = dict(
        **metadata, **bootstrap, inferenceEligible=False, inferenceStatus=info.status, inferenceDiagnostics=info,
        datac=_col(cal[:, 1]), data1=cal, timevect2=_col(times), nEff=info.nInformative,
        AICc=aicc[1], part1=aicc[2], part2=aicc[3], numparams=aicc[4],
        fit_model1=fit_curve, forecast_model1=forecast, forecast_model12=np.full((w + h, 20 * M), np.nan),
        point_model1=point, quantilesc=quantiles[:w], quantilesf=quantiles[w:],
        Phatss_model1=np.full((M, 7), np.nan), P_model1d=np.full(7, np.nan),
        exitflag_model1d=np.nan, fval=np.nan,
    )
    if fit is not None:
        record.update(exitflag_model1d=fit.flagg, fval=fit.fval, fitDiagnostics_model1d=fit.fitDiagnostics)
        if info.fitEligible:
            record.update(P_model1d=fit.P, fitcurve_model1d=_col(fit.fitcurve))
    for label, value in zip(_PARAMLABELS, record["P_model1d"]):
        key = "param_" + label
        record[key] = np.array([value, np.nan, np.nan])
        acc[key + "s"].append(record[key])
    for key in ("MCSES", "MCSE_LBs", "MCSE_UBs", "MCSE_SCIs", "SCIs",
                "param_bootmedians", "estimOutsideCIs", "fracLBs", "fracUBs", "bestFitOnBounds"):
        acc[key].append(np.full(7, np.nan))
    acc["startAgreements"].append(np.nan if fit is None else fit.fitDiagnostics.startAgreement)
    acc["startDiagnostics"].append([
        np.nan if fit is None else fit.fitDiagnostics[key] for key in gpio.START_DIAGNOSTIC_COLUMNS
    ])
    record.update({key: _stack(val) for key, val in acc.items()})
    gpio.save_mat(path, record)
    return fit_curve, forecast


def _index(value):
    if (not isinstance(value, (int, float, np.integer, np.floating)) or isinstance(value, bool)
            or not np.isfinite(value) or value != int(value)):
        raise GrowthPredictError("GrowthPredict:windows", "Window indices and horizons must be finite integers.")
    return int(value)


_RETRYABLE = {
    "GrowthPredict:fit_model:MaxAttemptsReached",
    "GrowthPredict:growthIncidenceCurve:InvalidTrajectory",
    "GrowthPredict:growthObjectiveValue:InvalidObjective",
    "GrowthPredict:growthObjectiveValue:ZeroCurve",
}


def _accepted(result):
    return (np.isfinite(result.flagg) and result.flagg > 0 and np.isfinite(result.fval)
            and np.isfinite(result.P).all() and np.isfinite(result.forecastcurve).all()
            and np.isfinite(result.fitcurve).all())


def _join(mask):
    return ", ".join(name for name, hit in zip(_PARAMLABELS, mask) if hit)


def _col(x):
    return np.asarray(x, dtype=float).reshape(-1, 1)


def _stack(rows):
    """Rows collected over the windows -> one array (windows down the rows)."""
    if len(rows) == 0:
        return np.zeros((0, 0))
    first = np.asarray(rows[0])
    if first.ndim == 0:
        return np.asarray(rows, dtype=float).reshape(-1, 1)
    if first.ndim == 1:
        return np.vstack([np.asarray(r, dtype=float) for r in rows])
    return np.vstack(rows)  # blocks of quantiles


def print_summary_by_horizon(summaryByHorizon, scoresByHorizon):
    """Match the step WIS ratio's windows without changing the individual summaries."""
    model = summaryByHorizon[summaryByHorizon[:, 0] == 1]
    if model.shape[0] == 0:
        return
    print("Forecast scores by horizon. Step WIS means use paired windows. Relative WIS below 1 favors the model.")
    print("  %7s %7s %12s %12s %14s %14s %16s" % (
        "horizon", "pairs", "WIS (model)", "WIS (base)", "relative WIS", "relative WIS", "coverage 95% PI"))
    print("  %7s %7s %12s %12s %14s %14s %16s" % (
        "", "step h", "at step h", "at step h", "at step h", "steps 1 to h", "model step h (%)"))
    counts = []
    for row in model:
        rows = (scoresByHorizon[:, 2] == row[1]) & np.isfinite(scoresByHorizon[:, 11])
        model_step = scoresByHorizon[rows & (scoresByHorizon[:, 1] == 1)]
        base_step = scoresByHorizon[rows & (scoresByHorizon[:, 1] == 0)]
        _, im, ib = np.intersect1d(model_step[:, 0], base_step[:, 0], return_indices=True)
        counts.append(im.size)
        model_mean = np.mean(model_step[im, 11]) if im.size else np.nan
        base_mean = np.mean(base_step[ib, 11]) if ib.size else np.nan
        print("  %7d %7d %12.6g %12.6g %14.2f %14.2f %16.1f" % (
            row[1], im.size, model_mean, base_mean, row[11], row[6], row[12]))
    if not any(counts):
        print("  No paired WIS scores. Individual scores remain in the summary when available.")
    elif min(counts) < 10:
        print("  Some steps have fewer than 10 paired windows. Overlapping windows provide limited evidence of a difference.")
    print("")


def print_options_summary(
    title, cadfilename1, caddisease, datatype, method1, dist1, numstartpoints, M, flag1, model_name1, fixI0,
    windowsize1, tstart1, tend1, forecasting=None,
):  # fmt: skip
    """Print the settings of a run, as the MATLAB runners and plotting functions do."""
    separator = "<=============================================================================>"

    print(separator)
    print("**************************** %s ***********************************" % title)
    print(separator)

    print("<================================ Datasets properties ========================>")
    print(separator)

    print("cadfilename1: %-30s\t(String) Name of the data file containing time-series data." % cadfilename1)
    print("caddisease:    %-30s\t(String) Name of the disease or subject related to the time-series data." % caddisease)
    print("datatype:      %-30s\t(String) Nature of the data (cases, deaths, hospitalizations, etc)." % datatype)

    print(separator)

    print("<=========================== Parameter estimation ============================>")
    print(separator)

    print("method1:        %-20s\t(Method for optimization)." % method1)
    print("dist1:          %-20s\t(Distribution used in the estimation)." % dist1)
    print("numstartpoints: %-20s\t(Number of initial guesses for optimization)." % numstartpoints)
    print("B:              %-20s\t(Number of bootstrap realizations for uncertainty)." % M)

    print(separator)

    print("<=========================== Growth model ====================================>")
    print(separator)

    print("flag1:       %-20s\t(Integer) Growth model to fit the time-series data." % flag1)
    print("model_name1: %-20s\t(String) Name of the model." % model_name1)
    print("fixI0:       %-20s\t(Boolean) Fix initial value in time-series (true/false)." % fixI0)

    print(separator)

    if forecasting is not None:
        getperformance, forecastingperiod = forecasting
        print("<============================================================================>")
        print("                          Forecasting Parameters                             ")
        print("<============================================================================>")
        print("  - Forecasting Performance Metrics: %s" % ("Enabled" if getperformance else "Disabled"))
        print("  - Forecast Horizon: %s time units ahead" % forecastingperiod)
        print("<============================================================================>")

    print("<======================= Sliding window parameters ===========================>")
    print(separator)

    print("windowsize1: %-20s\t(Integer) Moving window size." % windowsize1)
    print("tstart11:    %-20s\t(Integer) Start time point for rolling window analysis." % tstart1)
    print("tend1:       %-20s\t(Integer) End time point for rolling window analysis." % tend1)

    print(separator)
