# Changelog

Versions follow the tags of this repository. Entries list what changed for a user of the toolbox; "Rerun" says which earlier results are affected.

One version number covers the MATLAB toolbox and the Python package. It is recorded in [`CITATION.cff`](CITATION.cff), `python/pyproject.toml`, `growthpredict.__version__` and the MATLAB run archive written by `growthBeginRun.m`. Any change that can alter fitted numbers, intervals or scores gets a new version.

## v1.2.8 (2027-01-01)

The 20 MATLAB and Python examples cover all seven growth models. The default U.S. mpox forecast and its Poisson and negative binomial comparisons now use 20 weeks of observations. The rolling example evaluates four forecast leads across six overlapping windows. Other examples illustrate a seven-day baseline for NYC, an active cholera wave and annual HIV forecasts with pending outcomes.

In MATLAB, `run_growthpredict_examples` checks or runs the examples and records the locations of saved runs. The seven README figures include a comparison of the generalized logistic model and the last observed weekly count using weighted interval score and mean absolute error at each lead. See the [example guide](docs/examples.md) for the settings and instructions for regenerating the figures.

**Rerun** examples that use revised presets before comparing results. To reproduce the previous default forecast, pass `(1, 1, 10, 4)` to both the forecast runner and the plotter. The model equations, optimizer, bootstrap method and scoring rules are unchanged. The historical Malawi preset still uses simulated data.

## v1.2.7 (2027-01-01)

Both MATLAB and Python now check statistical eligibility separately from optimizer convergence. Each run writes `inference-status.csv` and keeps every original window index. If all observations used in the fit are zero, the runners skip that window before fitting. An exact zero shape in either Richards model also excludes the fit. Small nonzero shapes trigger a diagnostic warning.

Gaussian AICc is undefined at zero SSE. The runners withhold Gaussian intervals and skip the Gaussian bootstrap in that case. Least-squares fits with count noise may still generate predictions. If multiple bootstrap datasets are identical across all replicates, the output retains eligible observed estimates and withholds empirical intervals and forecasts. Skipped model scores are missing. The independent baseline remains available. Unresolved numerical failures still stop the run.

**Rerun** earlier analyses with flat tails, zero Gaussian variance, a Richards shape of zero or a single distinct dataset across multiple refits. Previous archives lack these flags. Use `validateGrowthPredict127()` for native MATLAB validation and `python -m pytest -q` in the Python directory.

## v1.2.6 (2026-12-31)

MATLAB and Python now reject a custom range for any parameter unused by the selected growth model or fitting method. Both fitters raise `GrowthPredict:fit_model:InactiveBounds` before optimization and list the parameters that require equal lower and upper bounds. Defaults, valid custom bounds and the option to estimate the initial state are unchanged.

**Rerun** any analysis that allowed an unused parameter to vary. Fix its bounds and regenerate the fit, bootstrap draws and forecasts. Earlier runs could overcount free parameters in AICc and inflate the residual scale used to generate Gaussian noise.

[Validation and example](docs/validation/v1.2.6.md)

## v1.2.5 (2026-12-29)

MATLAB and Python now check whether a successful optimizer run missed a better finite point. The growth equations, parameter bounds and default iteration budget are unchanged.

- Poisson and negative binomial fits use an absolute gap of 0.01 in the unscaled negative log-likelihood, plus a roundoff allowance. Least squares retains its existing tolerance.
- When a better point exceeds that tolerance, the solver retries from it. A failed start can supply a new seed. The runners withhold results if the fit remains unconfirmed after the allowed retries.
- MATLAB calls `fmincon` at each start and retains failed endpoints. Both implementations compute agreement against the final objective after refinement. MATLAB's earlier agreement over grouped solutions is not directly comparable.
- The rolling diagnostics CSV keeps its first 37 columns and adds eight fields. Read `convergenceRate` and `nearOptimalRate` alongside `startAgreement`. Agreement is undefined when only one start converges.

**Rerun** analyses that used a short solver budget, had failed starts or relied on agreement to assess fit reliability. Refit from the original observations to regenerate diagnostics. Updated fits and bootstrap retries can change forecasts, intervals and scores.

[Validation and NYC example](docs/validation/v1.2.5.md)

## v1.2.4 (2026-12-22)

Reliability update for both MATLAB and Python. The default local initial state, growth equations and latent saturation constraint are unchanged.

- Flat opening data no longer collapse the automatic growth-rate bounds. Solver diagnostics retain termination details. Python respects unsuccessful local solver exits.
- Runners use the effective first-observation conditioning in simulation and refits. They retry failed refits on the same data, record the outcomes and withhold inference if the observed fit or any refit remains unresolved.
- Each invocation has a separate output directory. Plotters check the saved run, calibration values and generation-interval settings. Rolling reproduction-number exports identify the median and preserve coverage.
- Input and scoring routines check unit spacing. Missing calibration outcomes and invalid count observations after differencing are rejected. Pending outcomes on an explicit grid remain unscored.
- Negative-binomial likelihoods use stable arithmetic near the Poisson limit. Exact zero means are handled explicitly in fitting and simulation.

**Rerun** analyses with flat starts, unsuccessful optimizations, conflicting initial-state settings, overlapping output files, changed generation intervals, invalid grids or counts, fitted zeros or large counts near the dispersion floor. Resolve reporting corrections before refitting.

## v1.2.3 (2026-12-17)

The GitHub v1.2.2 archive identifies itself as 1.2.2rc1 in the Python package, citation file and documentation. This release aligns those version labels with the new tag. The fitting, bootstrapping and forecasting code is unchanged.

**Rerun** No analyses need to be repeated when moving from v1.2.2 to v1.2.3. The advice below still applies to results obtained with v1.2.1 or earlier.

## v1.2.2 (2026-12-17)

The generalized logistic, generalized Richards, logistic and Richards models now allow the observed total to exceed the fitted mean saturation level. The new default enforces K > I0 during estimation and bootstrap refits. Fitted values, intervals and starting points stay in count units. Use kBoundMode = 'legacy' for the previous bound. Custom bounds must admit a feasible initial state and saturation level in the new mode.

**Rerun** fits and forecasts using model flags 1–4, especially through the plateau or when totals are below 20. Intervals, trajectories, downstream scores and doubling probabilities may change even when the best fit is unchanged. Keep separate output folders for comparisons.

## v1.2.1 (2026-12-14)

A clean-up release. No fitted number, interval or score changes, so nothing needs to be rerun.

### Fixed

- **Fit options that started beyond their series.** `options_fit_mpox.m` and `options_fit_mpoxCDC.m` start at row 13 and `options_fit_fluAlaska.m` at row 31, the last 20 observations of their series. They kept a start of row 37, so a call without window arguments returned with `incompatible tstart and tend values`. The Python options functions follow.
- **Coverage of `-0.0` at one step.** The summary over windows recovered the score at step `h` by differencing running means, which leaves rounding error of the order of 1e-14. Where the by-horizon table holds the same score computed directly, `forecastSummaryByHorizon` now uses that value. Affected entries of `performance-forecasting-summary-*.csv` change by that rounding error only.
- **Time column of the bootstrap data** in `Run_Forecasting_GrowthModels.m` and the Python runner. It was already multiplied by `DT`, and `fit_model` multiplies it again. `DT` is 1 in the runners, so no result changes; the fit runner already passed the raw index.
- **Console output.** Statements without a closing semicolon no longer display their values: `AICc`, `part1`, `part2`, `numparams`, `nEff`, `WISC_model1`, `WISFS_model1` and `P_model1d` in the runners, the line handles, `seq_doublingtimes` and `param_doubling` in the four plotting functions, `numparams` and `windowsize1` in `options_fit_GRM.m`, and the curve in `plot_growth_illustration.m`. Messages that were bare strings, shown as `ans = '...'`, are displayed with `disp` (`adjusting tend1`, `incompatible tstart and tend values`, and the 20 "value is required" messages of `plotGrowthModel.m`). The values remain in the returned outputs and the exported files.

### Changed

- **`options_fit_simulated.m`** (new) holds the settings that were in `options_fit_cholera_malawi.m`: rolling GLM fits of 7 observations to the bundled series `simulated`, with the output label `simulated`. `options_fit_cholera_malawi.m` remains and returns what it returned before, including the label `cholera-malawi`, so existing scripts and file names are unaffected. Its name described a series that is not distributed with the toolbox. Python has both functions.

### Documentation

- `options_forecast.m`, `options_forecast_nb.m` and `options_forecast_pois.m` described `dist1` under least squares "as weighting". The fit is unweighted for every `dist1`; `dist1` only selects the noise of the bootstrap and of the predictions.
- `README.md`: the three fit options files run without window arguments; nine plain-function checks.
- `python/LICENSE`: the licence text now ships with the Python package, as in QuantDiffForecast.

### Added

- **Checks:** `tests/testOptionsAndStepScores.m`, a plain function for MATLAB and GNU Octave, and `python/tests/test_options_and_step_scores.py` with the same numbers; two tests of the options functions in `test_utils_options.py`.

## v1.2.0 (2026-12-14)

This release aligns GrowthPredict with QuantDiffForecast in the six places where the two toolboxes gave different numbers or behaved differently for the same analysis. QuantDiffForecast is unchanged.

### Rerun

- **All MAE, MSE and RMSE**, for calibration and forecasts, including the by-horizon and summary files and the MAE ratios to the baseline. They now score the issued predictive median. WIS, coverage, parameter estimates, intervals and AICc are unchanged by this.
- **Negative-binomial fits** (`method1 = 3, 4, 5`). The search intervals of `alpha` and `d` changed, and with them the start points. Point estimates of a well-determined fit move only at the precision of the optimizer, and interval limits by their Monte Carlo error, because the refits start from other points. On the three-window mpox forecast with `options_forecast_nb` (B = 100) the estimates of `r`, `p`, `K` and `alpha` changed by at most 0.12%, AICc agreed to four decimals, and the lower limit of `alpha` in the first window moved from 5.33 to 6.26, against a Monte Carlo standard error of 0.97 for that limit. Check the `alpha` and `d` bound-hit columns of your existing `diagnostics-rollingwindow-*.csv`: a fit or a share of refits on the former upper bound will change.
- Nothing else needs refitting. To obtain the new `MCSES-rollingwindow-*.csv` columns for a saved run, rerun it; plotting a run saved before this version writes `NaN` in the resampled columns.

### Changed

- **Point forecast for MAE, MSE and RMSE.** The runners score the issued predictive median: the median across the trajectories with observation noise, set to zero where negative ([`growthPointForecast.m`](forecasting_growthmodels%20code/growthPointForecast.m), `pointForecast` in Python). They used the median of the model trajectories without observation noise, which stays in the `model_median` column. In the trajectory files `point_forecast` now equals `predictive_median` and `point_score_uses_model_median` is 0. With skewed count noise at low counts the two medians differ, so the scores of the two toolboxes were not comparable.
- **Bounds of the negative-binomial parameters** in `fit_model`: `alpha` in [1e-8, 1e4] for methods 3, 4 and 5 (was 1e3 for method 3 and 1e5 for methods 4 and 5), and `d` in [0.6, 5] for method 5 (was [0.6, 1e3]). `d` is searched on the linear scale, so with the former interval fewer than 1 in 200 box-wide start points had `d` below 5.
- **`MCSES-rollingwindow-*.csv`** reports the Monte Carlo standard errors of the reported interval: for each parameter `_MCSE_CI_LB`, `_MCSE_CI_UB` and `_MCSE_SCI`, from 500 resamples of the bootstrap estimates ([`quantileMCSE.m`](forecasting_growthmodels%20code/quantileMCSE.m)), then `M_bootstrap` and `B2_resamples`. The former single column, the standard error of the bootstrap mean, is kept as `_SE_bootmean`; the column names `r MCSE`, `p MCSE`, ... are gone. The resampling has its own random stream, so no other result of a seeded run changes. The file name is unchanged.
- **`SCIS-rollingwindow-*.csv`**: the log span is `NaN` unless both interval limits are positive ([`growthIntervalLogWidth.m`](forecasting_growthmodels%20code/growthIntervalLogWidth.m)). A zero lower limit gave `Inf`.
- **AICc with too few observations.** `getAICc` stops with the error `GrowthPredict:getAICc:tooFewData` when a window has fewer than k + 2 informative observations. It returned `Inf` with the warning `GrowthPredict:getAICc:InsufficientSample`, and the run continued. The two runners no longer make their own check of the parameter count against the window length, which used `>` in one runner and `>=` in the other.

### Added

- **Python:** `fitopts={'optimOptions': {'Algorithm': 'L-BFGS-B'}}` selects the local solver of the Python port of QuantDiffForecast. `SLSQP` remains the default because `L-BFGS-B` was not better on the fits compared: see "Differences from MATLAB" in `python/README.md` and [`compare_local_solvers.py`](docs/validation/python/compare_local_solvers.py).
- **Checks:** `tests/testPointForecastAndMCSE.m`, a plain function that needs no table and no optimizer and runs in MATLAB and in GNU Octave with the statistics package, and `python/tests/test_point_forecast_and_mcse.py` with the same numbers. `testPointForecastMedians.m` expects the new point forecast.

### Not changed

- **`logscale`.** GrowthPredict keeps the log search scale on by default for `r`, `K` and `alpha`. QuantDiffForecast leaves it off unless `params.logscale = true` and then applies it to every coordinate with a positive lower bound. Matching either rule would make the GrowthPredict search worse (`K` on the linear scale, or half of the start points of `p` below 0.1).

## v1.1.3 (2026-12-14)

### Rerun

Rerun fits and forecasts that used least squares with Gaussian bootstrap noise (`method1 = 0`, `dist1 = 0`) and estimated the initial condition (`fixI0 = 0`). Bootstrap intervals, predictive summaries and scores can change. The original fitted curve and AICc are unchanged. Analyses conditioned on the first observation and other noise models need no rerun for this fix.

### Fixed

- MATLAB and Python now divide the Gaussian residual sum of squares by `nEff - nFree`. The former denominator counted the variance as an extra fitted curve parameter when estimating the initial condition. Both runners now report an error if no residual degrees of freedom remain. See the [validation results](docs/validation/gaussian-bootstrap.md).
- **`testPointForecastMedians.m`** stopped with `Invalid syntax for calling function 'mae'` on installations with the Deep Learning Toolbox. Its `mse` and `mae` variables were created inside an `evalc` string, so MATLAB read `mae(:,2)` as a call to the toolbox function of that name. The test now calls the scoring function directly and uses distinct variable names. This also avoids the multi-output form of `evalc` that failed in Octave.

### Changed

- **Python test of the linear search scale** (`tests/test_fit_model_options.py`). With `fitopts={'logscale': False}` the Python optimizer stops short of the optimum (sum of squares 0.4% to 12% higher on the fit to rows 1–20, depending on the seed), so the test that asked for the optimum within 1% failed on a clean install. The test now checks that the setting is accepted and that the result is finite and not below the optimum. The default log scale is unaffected. `python/README.md` lists the limit under "Differences from MATLAB".

### Documentation

- `README.md`: the window start of `options_fit_mpox.m`, `options_fit_mpoxCDC.m` and `options_fit_fluAlaska.m`; the interval of `r` and `a` for the Gompertz model; the seven plain-function checks and how to run them; `quantile-flag1-*.csv`; the AICc notes moved next to the outputs.
- `python/README.md`: current test counts, the test files that were not listed, the nine columns of the forecast trajectory file, `baselineWindow` among the options, the MATLAB comparison of the six-window run.
- Comments in `options_forecast_pois.m`, `options_forecast_nb.m` and five options files that called GLM the logistic model; a stray `\n` in the help text of `getAICc.m`.

## v1.1.2 (2026-12-10)

- Fixed initial observations are conditioned out of the fitting and bootstrap objectives. Refit existing fixed-state negative-binomial analyses to update dispersion and intervals.
- Stabilized the power-variance negative-binomial likelihood at extreme shape values encountered during bootstrap refitting.
- AICc uses the actual number of free fitted coordinates plus the residual variance for least squares. Regenerate AICc for analyses with externally fixed parameters.
- Issued quantiles are available for every forecast lead. Model and baseline scores become available as each observed target arrives. Running scores and full-horizon summaries remain missing until their required targets are verified.
- Run the Python suite from the python directory with python -m pytest. In the MATLAB code directory, add the tests directory to the path and run testConditionalFitAndPartialScores. In Octave load the statistics package first.
- The Python package has had this version number since 2026-12-09; the MATLAB toolbox and `CITATION.cff` take it with this release.

Checked in Python. In MATLAB `runtests('tests')` passes 60 of 60, the three fit plotting functions were run with an adjusted last window start and `plotForecast_GrowthModels.m` with 16 windows (figure 400: 16 panels, 4-by-4). See `docs/validation/plot-windows.md`.

The forecast scores at each horizon and the flat baseline (under Added) were checked in Python: the unit tests, an end-to-end run of six windows whose files were recomputed step by step from the saved predictive draws, and the full test suite. In MATLAB `runtests('tests')` passes 73 of 73 with the two new test files, and `Run_Forecasting_GrowthModels(1, 6, 20, 4)` with `rng(1, 'twister')` runs to the end and writes both new files; its baseline scores equal those of Python (WIS at steps 1 to 4: 92.66, 180.02, 244.41, 294.80), and the WIS of the model relative to the baseline is 0.83, 0.41, 0.27 and 0.20 against 0.82, 0.41, 0.27 and 0.20 in Python, where the random numbers differ.

### Rerun

- Rerun fits and forecasts that estimate the initial state (`fixI0 = 0`) to regenerate their bootstrap intervals and predictive draws.
- For a previously saved fixed-initial-state forecast, rerun the matching plotting function on its MAT workspace to add missing target times and recompute doubling times. Fit-only doubling summaries can likewise be regenerated by rerunning the fit plotter.

### Fixed

- The MATLAB and Python bootstrap and predictive samplers draw the first observation when its initial mean is estimated. The default upper bound for that mean uses a saturation level only for models with a fitted carrying capacity.
- Forecast trajectory CSVs use the saved model grid for every target time, including projections beyond the observations.
- Successive doubling times use the first interpolated crossing of each cumulative threshold. They include exact endpoint crossings and use the first attainment on a plateau.

- **`Run_Forecasting_GrowthModels.m` called with outputs when no window fits** (`incompatible tstart and tend values`) stopped with an unassigned output. The outputs are now empty, as the changelog of the plotting functions already said.
- **`plotForecast_GrowthModels.m`: panel of forecasts (figure 400) with 16, 24, 32, 36, 40, 48, … windows.** The grid had fewer panels than windows whenever the number of windows has four or more prime factors, and the function stopped at the fifth window. The grid now comes from `forecastPanelGrid.m`. Layouts for other counts are unchanged (six windows: 2-by-3).
- **`plotForecast_GrowthModels.m`: figure 400 with more than 11 windows** kept the panel of the last window only, because `close all` at each window closed it too. The other figures are still closed at each window; figure 400 is kept.
- **Plotting functions after a run in which the runner moved the last window start back** (`plotFit_GrowthModels.m`, `plotForecast_GrowthModels.m`, `plotFit_ReproductionNumber.m`, `plotForecast_ReproductionNumber.m`, `plotRt.m`). When the series is too short for the requested `tend1`, the runners use the last window that fits and name their files with it; the plotting functions used the requested value and looked for files that had not been written. They now apply the same rule (`adjustLastWindowStart.m`). With no window left they print `incompatible tstart and tend values` and return empty outputs, like the runners.
- **`plotForecast_GrowthModels.m` and `plotForecast_ReproductionNumber.m`: rolling-parameter figure.** The upper limit of `a` was read from `param_as` instead of `param_as2`. The two arrays hold the same rows when the figure is drawn, so no figure changes.

### Added

- **Forecast scores at each horizon, and a baseline to compare them with** (`Run_Forecasting_GrowthModels.m`). Until now a score at horizon `h` was the average over forecast steps 1 to `h`, and there was no reference forecast. The runner now also writes `performance-forecasting-byHorizon-*.csv` (one row per window, model and horizon, with the scores over steps 1 to `h` and at step `h` alone, for the growth model and for a flat baseline) and `performance-forecasting-summary-*.csv` (the means over the windows and the scores relative to the baseline), returns both tables as its third and fourth outputs, and prints the summary. `performance-forecasting-*.csv` is unchanged. See "Scores at each horizon and the baseline" in `README.md`.
- **`baselineForecast.m`**: the flat baseline, the last observation (or the mean of the last `window` observations) with an interval from the past errors of the same rule. Ported from `subepidemicBaselineForecast.m` of the SubEpiPredict toolbox. `struct('baselineWindow',7)` as the last input of the runner sets the window.
- **`forecastScoresByHorizon.m`, `scoresAtStep.m`, `forecastSummaryByHorizon.m`**: the scores of one window at every horizon, the score of a single step recovered from the averages, and the summary over windows (ported from `subepidemicRollingSummary.m`, with the MAE at a single step added).
- **`tests/test_baselineForecast.m` and `tests/test_forecastScoresByHorizon.m`** (13 tests).
- **Python:** `baselineForecast`, `forecastScoresByHorizon`, `scoresAtStep` and `forecastSummaryByHorizon` in `growthpredict/metrics.py`, the same two files from `Run_Forecasting_GrowthModels`, `return_scores=True` for the two tables, and 22 tests.
- **`forecastPanelGrid.m`** gives the rows and columns of figure 400 for any number of windows.
- **`adjustLastWindowStart.m`** holds the rule of the runners for the last window start.
- **`tests/test_forecastPanelGrid.m` and `tests/test_adjustLastWindowStart.m`** (11 tests; no toolbox needed).
- **Python port** in the `python` folder: the package `growthpredict`, with the functions of the code folder under their MATLAB names, the same output file names, 220 tests and its own README. The MATLAB toolbox does not depend on it. `README.md` has a new section, "Python version".

## v1.1.1 (2026-11-26)

### Rerun

- **Nothing.** No fitting, forecasting or plotting function changed, so results are the same as with v1.1.0.

### Changed

- **Option files declare their own name.** The 17 bundled variants of `options_fit.m` and `options_forecast.m` (for example `options_fit_GLM.m` and `options_forecast_pois.m`) declared a function named `options_fit` or `options_forecast`. MATLAB goes by the filename, so a handle such as `@options_fit_GLM` returns the same values as before.
- **`options_fit_EXP_choleraSally.m` is now `options_fit_EXP_cholera.m`.** Pass `@options_fit_EXP_cholera`.
- **Twelve scripts from earlier analyses moved to `forecasting_growthmodels code/legacy`,** with a README describing each: the five `temp_Rt_slidingwindow*.m` scripts, `plotRt_cholera.m`, `Read_Rs_choleradistricts.m`, `estimateGrowthRatesCholera.m`, `plotParamsByErrorStructure_simulated1.m`, `timingStudy.m`, `get_Rt_old.m` and `options_Rt_xinyi.m`. No runner, plotting function or test calls them. To use one, call `addpath('legacy')` from the code folder.
- **`CITATION.cff`** names the tutorial paper (Chowell et al., *Scientific Reports*, 2024) as the preferred citation, so "Cite this repository" on GitHub gives the paper.

### Removed

- **The `output` folder** and its results from earlier versions. The runners and plotting functions create the folder on first use. `make_readme_figures(false)` needs a full run of `make_readme_figures` first.
- **`options_fit_EXP.m`.** For an exponential fit, see `options_fit_EXP_cholera.m`.

## v1.1.0 (2026-11-25)

### Rerun

- **Fits with GGM, GLM or GRM whose `r` ended on its upper bound.** The runners warned about these (`BestFitOnBound`), and `diagnostics-rollingwindow-*.csv` flags them. Typical cases are windows that start inside an epidemic and series with large counts and sub-exponential growth.
- **Reproduction numbers from any window whose first time label is not zero**, including every rolling window after the first and series whose time index starts at 1. These values were far too large.
- **Reproduction numbers computed with the default `options_Rt.m`,** whose generation interval changed.
- **Doubling times from any window that does not start at the first row of the series.**
- **Gompertz fits from any window whose first time label is not zero.** The fitted curve changes where `r` had reached its upper bound, and the reported `r` changes in every such window.

### Changed

- **Interval of `r` for GGM, GLM and GRM** (`fit_model.m`). `r` is searched in `[1e-4, 10*max(y)]/DT`. Before, the interval came from the early slope of log incidence, with `[1e-3, 10]` as fallback, which is only meaningful when `p = 1`. EXP, LM, RICH and GOM are unchanged.
- **Default generation interval** (`options_Rt.m`). Now the serial interval of mpox from U.S. case pairs by symptom onset, mean 8.5 days and SD 5.0 days (Madewell et al., 2023), to match the default data file. The former default, mean 5 days and SD 8 days, is the cholera serial interval and remains in `options_Rt_cholera.m`.
- **Reproduction-number plots and `Rt-*.csv`** (`plotFit_ReproductionNumber.m`, `plotForecast_ReproductionNumber.m`). Estimates are shown and exported only where the incidence history inside the window covers at least 95% of the generation-interval distribution. The CSV has one row per unit of time, labelled with the time each estimate refers to, and a new last column `GI coverage`. The y-axis of the plot follows the curve shown.
- **Doubling times** (`getDoublingTimeCurve.m` and the four plotting functions). The count that doubles is the cumulative count of the series: cases before the window are included. A window with falling incidence now reports few doublings or none.
- **Mean doubling time** in the plotting functions leaves out bootstrap trajectories without a doubling instead of returning `NaN`.
- **Time origin of the Gompertz model** (`growthIncidenceCurve.m`). In `dC/dt = r*C*exp(-a*t)`, `t` is now the time since the first observation of the window, so `r` is the growth rate at the start of the window. Before, the time labels were used as they are: the same observations with a later first label needed a larger `r`, which reached its upper bound for later windows. The Gompertz bounds are also divided by `DT`.
- **Titles of the parameter histograms** (`r`, `p`, `a`, `K`; both runners and the four plotting functions). The estimate and its 95% CI are written on two lines, in normal weight, at a font size that follows the width of the panel, for example `r = 1.73` over `95% CI (1.49, 2.08)`. Before, each title was one bold line at about 26 points, wider than its panel, and the four titles ran into each other. Numbers now have three significant digits instead of two, and no exponent below one million (`K = 28500`, before `K=2.9e+04`).

### Fixed

- **`get_Rt.m`: generation interval evaluated at the time labels.** The gamma and exponential distributions are now evaluated at elapsed time since the start of the curve.
- **`get_Rt.m`: fixed interval one grid step late.** The estimate is `I(t)/I(t-g)`; it was `I(t)/I(t-g-0.01)`.
- **`get_Rt.m`: indexing error for fixed intervals** such as 0.29 or 0.57, where `g/0.01` is not an integer in floating point. The interval is rounded to the nearest 0.01.
- **`Rt-*.csv` time labels** were 0.01 units earlier than the estimates.
- **`options_Rt_mpox.m`** contained a syntax error (`1//3.8`) and a mean and variance that did not describe one distribution. It now holds the values of `options_Rt.m`.
- **`options_Rt_cholera.m`** declared a function named `options_Rt`.
- **`getDoublingTimeCurve.m`** left its outputs unassigned for a curve of one point.
- **`plotFit_ReproductionNumber.m`** printed the axis limits to the console.
- **`Run_Fit_GrowthModels.m` and `Run_Forecasting_GrowthModels.m`** printed the title strings (`cad1` to `cad6`) and the handle of each plotted line to the console.

### Added

- **`fitopts.rBounds = [lower upper]`** in `fit_model.m` sets the interval of `r`. Both runners accept a struct of optimizer settings as an optional last argument, for example `Run_Fit_GrowthModels(1, 1, 20, [], struct('rBounds', [1e-3 50]))`.
- **Third output of `get_Rt.m`,** `giCoverage`: the fraction of the generation-interval distribution covered by the incidence history at each estimate.
- **`selectRtRows.m`** selects the estimates with enough history.
- **Fourth input of `getDoublingTimeCurve.m`,** `priorCumulative`: cases counted before the first point of the curve.
- **`setParameterTitle.m`, `parameterTitleText.m` and `fitParameterTitles.m`** write and size the titles of the parameter histograms. `fitParameterTitles(fig)` can be called after resizing a figure from a script; figures resized by hand follow on their own.
- **Regression tests** in `forecasting_growthmodels code/tests` (49 tests in seven files); run `runtests('tests')` from the code folder.
- **Validation notes** in `docs/validation`, with the Python re-implementations used to check each change.
- **This changelog.**

### Known limits

- With GRM, `r` can still reach its upper bound when `a` is close to zero, because the two trade off.
- With `r` free, `p` reaches its lower bound of 0.01 more often, mostly for GGM on windows that level off or decline, which that model cannot follow.
- Reproduction numbers just above the 95% coverage threshold can be 10% to 20% too high for heavy-tailed generation intervals when incidence is falling. The exported coverage allows a stricter cut.
- The first doublings of a series are short when the series begins after the outbreak did, because the earlier cases are not counted.
- With the Gompertz model, `a` stays on its lower bound for windows of early growth with no visible slowing. A wider interval was tested and not adopted, because it made short-term forecasts worse.

## v1.0.2 and earlier

See the commit history.
