# GrowthPredict

GrowthPredict is a MATLAB toolbox for fitting phenomenological growth models to incidence data and forecasting how many new events will occur in each of the next few observation intervals. Fit one of seven models to a single calibration window, or repeat the analysis across overlapping windows to evaluate forecasts against held-out observations. The toolbox uses a parametric bootstrap to quantify uncertainty in model parameters and predictions.

**Version 1.2.7 with unreleased example updates.** Changes by release are in the [changelog](CHANGELOG.md).

[Quick start](#quick-start) · [Example guide](docs/examples.md) · [Models](#growth-models) · [Fitting and uncertainty](#fitting-and-uncertainty) · [Outputs and diagnostics](#outputs-and-diagnostics) · [Python version](#python-version) · [Tutorial paper](https://doi.org/10.1038/s41598-024-51852-8) · [Video tutorials](https://www.youtube.com/watch?v=op93_wUeXXA&list=PLiMOXVNNZfvYLdwNKrIdBmH5NTvGk6IG2)

## Installation

Clone the repository or download and extract the ZIP from GitHub.

```bash
git clone https://github.com/gchowell/GrowthPredict-Toolbox.git
```

In MATLAB, set the **Current Folder** to the repository root, then enter the code folder. Its name contains a space. Run the examples from this folder so the functions can find `input/` and write to `output/`.

```matlab
cd(fullfile(pwd, 'forecasting_growthmodels code'))
```

| MATLAB product | Where it is used |
| --- | --- |
| Optimization Toolbox | Constrained parameter estimation with `fmincon`. |
| Statistics and Machine Learning Toolbox | Sampling from the observation distributions and evaluating generation-interval distributions. |
| Curve Fitting Toolbox | The multi-window forecast plotting functions call `smooth` for parameter trends. The single-window example below uses the first two products. |
| Parallel Computing Toolbox | Optional for parallel local solves in `fit_model`. The supplied runners use serial optimization. |

The multistart search calls `fmincon` once per starting point and no longer requires Global Optimization Toolbox. The solver uses `lhsdesign` for box-wide starts when available and uniform sampling otherwise.

## Quick start

Use the first 20 weeks of the bundled U.S. mpox case series to forecast weekly case counts for the next four weeks. The forecast runner fits the model itself. These arguments match the new defaults, so you can also call both functions without arguments.

```matlab
rng(1, 'twister');
Run_Forecasting_GrowthModels(1, 1, 20, 4);
plotForecast_GrowthModels(1, 1, 20, 4);
```

<p align="center">
  <img src="docs/images/forecast.png" alt="Quick-start output: bootstrap histograms of r, p, a and K above the fitted and forecast mpox incidence" width="100%">
</p>

*Quick-start output. **Top:** bootstrap distributions of $r$, $p$, $a$ and $K$. The red dashed vertical line marks the fit to the observed data and the red dashed horizontal segment its 95% interval; $a$ is fixed at 1 in the generalized logistic model. **Bottom:** observations (blue circles), bootstrap trajectories with observation noise (cyan), predictive median and 95% prediction limits (red), fitted calibration trajectories (grey) and the end of the calibration window (black dashed line).*

The first two arguments are the first and last **window-start rows**. Setting both to `1` selects one window. The third argument gives the calibration length and the fourth gives the forecast horizon. In this example, rows 1–20 are used for fitting and rows 21–24 are held out. The input time index starts at zero, so the four forecast targets have time labels 20–23. [Example data](forecasting_growthmodels%20code/input/Most_Recent_Timeseries_US-CDC.txt)

Open the trajectory file to see the forecasts beside the four held-out counts (669, 546, 404 and 329). The `median`, `LB` and `UB` columns give the predictive median and the 95% prediction limits.

```matlab
file = 'Forecast-flag1-1-fixI0-1-method-0-dist-0-tstart-1-calibrationperiod-20-horizon-4-Mpox-cases.csv';
trajectory = readtable(fullfile('output', file));
disp(trajectory(end-3:end, :))
```

For a **fit-only analysis** of the same 20 observations, run the following pair. Each plotting function reads the MAT file saved by its corresponding runner. Use matching options and window arguments when plotting.

```matlab
rng(1, 'twister');
Run_Fit_GrowthModels(1, 1, 20);
plotFit_GrowthModels(1, 1, 20);
```

<details>
<summary>Fit-only output</summary>
<br>
<p align="center">
  <img src="docs/images/fit.png" alt="Fit-only output: bootstrap histograms of r, p, a and K above the fitted mpox incidence" width="100%">
</p>

*Same layout as the forecast figure, without forecast rows: parameter distributions with the fitted estimate (red dashed vertical line) and 95% interval, and the fitted trajectories over the 20 calibration observations.*

</details>

### Defaults and custom options

The default fit and forecast options select the generalized logistic model (`flag1 = 1`), fix the initial state (`fixI0 = 1`), and use unweighted least squares with Gaussian noise (`method1 = 0`, `dist1 = 0`). Both set `numstartpoints = 10`. Both use rows 1–20. The fit uses 300 bootstrap datasets and the forecast uses 100 to keep the example short. Check the Monte Carlo error of the interval limits before deciding how many replicates to use for an analysis.

| Calling the runner without arguments | Window-start rows | Calibration length | Forecast horizon | Bootstrap datasets per window (`B`) |
| --- | --- | ---: | ---: | ---: |
| `Run_Fit_GrowthModels()` with [`options_fit.m`](forecasting_growthmodels%20code/options_fit.m) | 1 to 1 | 20 | 0 | 300 |
| `Run_Forecasting_GrowthModels()` with [`options_forecast.m`](forecasting_growthmodels%20code/options_forecast.m) | 1 to 1 | 20 | 4 | 100 |

To repeat the earlier 10-week forecast, pass `(1, 1, 10, 4)` to both functions. To keep a separate configuration for each analysis, copy the appropriate options function, give the file and its function the same new name, and retain its output order and its `global method1` assignment. Pass the options handle as argument 4 for a fit or 5 for a forecast. The next argument accepts optimizer settings in a runner or a saved directory in a plotter. An empty argument (`[]`) uses the corresponding value from the options function.

The following example repeats the four-step forecast using Poisson maximum likelihood. The bundled negative-binomial configuration uses `@options_forecast_nb` in the same position. [Poisson options](forecasting_growthmodels%20code/options_forecast_pois.m) · [Negative-binomial options](forecasting_growthmodels%20code/options_forecast_nb.m)

```matlab
opts = @options_forecast_pois;
rng(1, 'twister');
Run_Forecasting_GrowthModels(1, 1, 20, 4, opts);
plotForecast_GrowthModels(1, 1, 20, 4, opts);
```

For a fit-only analysis, the options handle is the fourth argument to both functions. A bundled GLM example fits a simulated series with known growth parameters. Other configurations cover cholera and country-specific mpox series. Check the input filename and window settings when adapting an example. [Simulated GLM fit options](forecasting_growthmodels%20code/options_fit_GLM.m) · [Example datasets](forecasting_growthmodels%20code/input)

### Choose an example

The [example guide](docs/examples.md) lists all 20 active presets, their datasets, windows, methods, and bootstrap counts. Both languages use the same settings. The 11 fits and 9 forecasts together exercise all seven growth models. The older Malawi name remains available for reproducing past analyses of the simulated series.

| What to explore | Options function | What to check |
| --- | --- | --- |
| GLM versus Richards | `options_fit`, `options_fit_mpox` | Both use the first 20 U.S. mpox observations. Inspect the Richards shape and its interval. |
| A later calibration window | `options_fit_mpoxCDC` | Fit rows 13–32 with the GLM. The last valid start for a width of `w` and `N` rows is `N - w + 1`. |
| Count uncertainty after least squares | `options_forecast_cholera` | The fit uses rows 51–62. Inspect `poissonFallback` in the window archive. |
| Forecast performance by lead | `options_forecast_mpoxCDC` | Compare six four-week forecasts with the last observed weekly count. |
| A seven-observation baseline | `options_forecast_NYC` | Compare a logistic model with quadratic negative binomial variance against a trailing mean. |
| Pending outcomes | `options_forecast_HIV` | The first four annual targets are observed. Seven more have predictions and target times but no scores. |

Run one named forecast using the full defaults in its options file.

```matlab
opts = @options_forecast_NYC;
rng(1, 'twister');
[~, ~, scores, summary] = Run_Forecasting_GrowthModels([], [], [], [], opts);
plotForecast_GrowthModels([], [], [], [], opts);
disp(summary(:, [1 2 3 11 14]))  % Model, lead, complete windows, WIS and MAE at that lead
```

To check all datasets and window ranges without fitting, run `plan = run_growthpredict_examples('check');`. See [reproducibility and support](#reproducibility-and-support) to run the full set and regenerate the figures.

## Input data

Place a numeric, headerless, two-column text file in `input/`. Set `cadfilename1` to its filename, with or without `.txt`. Set `caddisease` and `datatype` to the labels to use in plots and CSV filenames.

| Column | Contents |
| --- | --- |
| 1 | Ordered time index with unit spacing, such as `0, 1, 2, …`. One step represents one day for daily data or one week for weekly data. |
| 2 | Incidence during each interval. Use nonnegative integer observations for Poisson or negative-binomial likelihoods. Resolve missing intervals and reporting corrections before fitting. |

For **cumulative** observations, begin the filename with `cumulative` (case-insensitive). The loader keeps the first value and differences subsequent rows, giving `[C(1); diff(C)]`. If the first count includes events from before the first observation interval, prepare the incidence series explicitly. With the default fixed initial state, a zero in the first row of a calibration window triggers a warning and the runners use a starting value of `0.01`. When estimating the initial state, the fit retains an observed zero.

Every input time must be finite and advance by one. Use an explicit row with a `NaN` outcome for a pending target inside the forecast period. Trailing future rows may be absent. A pending row cannot be part of a calibration window. For cumulative data, differencing across a missing value also makes the following increment unavailable. Count methods 1, 3, 4 and 5 check the resulting incidence, including known targets. An initial state conditioned on by the fit is excluded from the count likelihood. Negative corrections and fractional counts in informative rows raise an error identifying the row. Least squares still supports continuous observations.

## Growth models

The model evolves a cumulative state $C(t)$. The solver returns interval incidence as `abs([C(1); diff(C)])`, using the initial state as the first fitted value. With `fixI0 = 1`, the first observation in each window determines that state, subject to the zero replacement above. With `fixI0 = 0`, the optimizer estimates it. Set `flag1` and `model_name1` together. [Model equations](forecasting_growthmodels%20code/modifiedLogisticGrowth.m) · [Incidence calculation](forecasting_growthmodels%20code/growthIncidenceCurve.m)

| `flag1` | `model_name1` | Model | $dC/dt$ |
| ---: | --- | --- | --- |
| −1 | `'EXP'` | Exponential | $rC$ |
| 0 | `'GGM'` | Generalized growth | $rC^p$ |
| 1 | `'GLM'` | Generalized logistic | $rC^p(1-C/K)$ |
| 2 | `'GRM'` | Generalized Richards | $rC^p[1-(C/K)^a]$ |
| 3 | `'LM'` | Logistic | $rC(1-C/K)$ |
| 4 | `'RICH'` | Richards | $rC[1-(C/K)^a]$ |
| 5 | `'GOM'` | Gompertz with time-dependent growth rate | $rC\exp(-at)$ |

Here $r$ sets the growth scale, $p$ is the growth exponent, $K$ is the saturation level in the logistic and Richards families, and $a$ controls shape or, for Gompertz, the decay of the growth rate. In the Gompertz model $t$ is the time since the first observation of the window, so $r$ is the growth rate at the start of the window; earlier versions used the time labels as they are, which made $r$ depend on where the window starts and limited the fit for later windows. Parameter exports use a common set of columns. Interpret only parameters estimated for the selected model and error distribution.

## Fitting and uncertainty

### Custom parameter bounds

Supply `LB` and `UB` in the order `[r p a K I0 alpha d]`. For any parameter that the model or likelihood does not use, set its lower and upper bounds equal. Starting with v1.2.6, a range on an unused parameter raises `GrowthPredict:fit_model:InactiveBounds` and identifies the affected entries.

| Parameter | When a range is allowed |
| --- | --- |
| `r`, `I0` | All growth models. A custom range on `I0` estimates it even with `fixI0 = 1`. |
| `p` | GGM, GLM, GRM |
| `a` | GRM, Richards, Gompertz |
| `K` | GLM, GRM, logistic, Richards |
| `alpha` | Negative binomial likelihoods, methods 3, 4 and 5 |
| `d` | Method 5 only |

For example, the exponential model with Gaussian errors and an initial count fixed at 4 can use `LB = [0.001 1 1 0 4 0 0]` and `UB = [2 1 1 0 4 0 0]`. Only the rate varies. The Gaussian residual variance contributes one additional parameter to AICc. See the [validation example](docs/validation/v1.2.6.md).

### How the saturation level is bounded

For the generalized logistic, generalized Richards, logistic and Richards models (flags 1–4), $K$ is the asymptote of the mean cumulative trajectory. With observation noise, the observed total can exceed $K$. The default `kBoundMode` is `'latent'`. Each fit enforces $K > I_0$ and allows $K$ below the observed total or below 20. This includes bootstrap refits. The other three models are unchanged.

The numerical gap is $10^{-6}$ times the larger of 1 and the lower bound on $I_0$. With a free initial state and overlapping ranges, the solver scales the gap $K-I_0$ within the feasible range at each candidate $I_0$. The default upper search limit on $K$ is 1,000 times the larger of 1 and the sum of absolute observations, capped at one billion. Inspect upper-bound hits, especially in early windows. A narrow interval at a search limit can be misleading.

Supplied `LB` and `UB` are in physical units and intersect the feasible domain. The original fit's box is reused in every refit. Diagnostics record `kBoundMode`, `kGap` and `effectiveLB`. The last field and the bootstrap `bootLB` rows report the effective lower limit at the returned initial state. Estimates and confidence limits remain in counts. A rolling window uses the model's own initial state and time origin.

To reproduce the v1.2.1 lower bound, pass `struct('kBoundMode','legacy')` as the last argument of either runner. For example, use `Run_Fit_GrowthModels(1,1,20,[],struct('kBoundMode','legacy'))`. The legacy floor is the larger of 20 and the sum of absolute observations. Keep the run directory for each mode because the flat filenames omit the mode. Numerical examples and figures from earlier releases use the legacy rule.

### Model fitting

The options function sets `method1` (the fitting criterion) and `dist1` (the observation noise used in simulations). Here $\mu$ is the fitted incidence, $\alpha$ is dispersion and $d$ is the variance exponent. [Fitting objective](forecasting_growthmodels%20code/growthObjectiveValue.m) · [Observation noise](forecasting_growthmodels%20code/AddErrorStructure.m)

| `method1` | Fit to observations | Bootstrap and predictive noise |
| ---: | --- | --- |
| 0 | Unweighted nonlinear least squares, minimizing $\sum_i (y_i-\mu_i)^2$ | `dist1` selects the noise for bootstrap datasets and predictive draws. Choose `0` for Gaussian, `1` for Poisson or `2` for negative binomial with variance $\phi\mu$. |
| 1 | Poisson maximum likelihood | `dist1 = 1`, variance $\mu$. |
| 3 | Negative-binomial maximum likelihood | `dist1 = 3`, variance $\mu + \alpha\mu$. |
| 4 | Negative-binomial maximum likelihood | `dist1 = 4`, variance $\mu + \alpha\mu^2$. |
| 5 | Negative-binomial maximum likelihood | `dist1 = 5`, variance $\mu + \alpha\mu^d$. |

For likelihood fits, the options functions set `dist1` automatically. For least squares with `dist1 = 2`, the runners estimate Pearson dispersion from residuals around the fitted curve. They exclude fitted means below 0.5 and the fixed first point, when applicable. If the estimate is unavailable or $\phi \leq 1$, the window uses Poisson draws. The filename retains `dist-2`. The window MAT file records `dist1_boot` and `poissonFallback`. Gaussian draws can be negative. [Dispersion estimator](forecasting_growthmodels%20code/estimatePearsonDispersion.m)

### Optimization and bootstrap

The optimizer searches the free parameters in scaled coordinates, using a log scale for positive free $r$, $K$ and $\alpha$ by default. For the observed data, `numstartpoints` sets the number of starts distributed across the parameter bounds. The solver adds the initial guess and up to three perturbations of it. The bounds of $r$ depend on the model. When $p$ is estimated (generalized growth, generalized logistic and generalized Richards), $r$ has units of cases$^{1-p}$ per unit time and is searched between $10^{-4}$ and 10 times the largest observation in the window. For the exponential, logistic and Richards models ($p$ fixed at 1), $r$ is searched within a factor of 20 of a positive early log-incidence slope. A flat or decreasing start uses the wider interval $[0.001,10]/\mathrm{DT}$. Elapsed time is used internally. If a rate bound limits the fit the solver retries with wider bounds and retains an improved fit. For the Gompertz model, $r$ and $a$ are searched within a factor of 10 of their initial guesses, without a retry. To set the interval yourself, pass a struct as the last argument of either runner, for example `Run_Fit_GrowthModels(1, 1, 20, [], struct('rBounds', [1e-3 50]))`. [Optimizer](forecasting_growthmodels%20code/fit_model.m)

For each window, the runner generates `B` simulated calibration datasets and refits each one using the observed-data estimate and its final bounds. Each refit starts from that estimate, a perturbed copy and one start distributed across the bounds. The 2.5th and 97.5th percentiles of the refitted parameters give the parameter intervals. For prediction, each refitted trajectory supplies 20 additional draws of observation noise. With the default bounds and `fixI0 = 1`, the first value stays fixed. With `fixI0 = 0`, each bootstrap dataset and each noisy trajectory draws its first observation from the fitted observation distribution. If custom bounds free the initial state despite `fixI0 = 1`, the fit, simulation, refits and AICc all use the unconditioned convention. Check `effectiveConditionOnFirst` in the window file. When estimating the initial state, only the logistic and Richards families cap its default upper bound at the lower bound for their fitted saturation level.

For least squares with Gaussian bootstrap noise (`method1 = 0`, `dist1 = 0`), the saved standard deviation `factor1` is the square root of `SSE / (nEff - nFree)`. Here `nEff` excludes the first observation when it fixes the initial condition, and `nFree` counts only fitted curve parameters. An estimated initial condition counts once. The residual variance counts separately in AICc. See the [Gaussian bootstrap validation](docs/validation/gaussian-bootstrap.md) for examples and instructions on which fits to rerun.

### Comparing fits with AICc

The small-sample corrected Akaike information criterion (AICc) uses the Gaussian likelihood with an estimated residual variance for least squares, and the full count likelihood for Poisson and negative-binomial fits. With default bounds and `fixI0 = 1`, the calculation conditions on the first observation, leaving $n_{\mathrm{eff}}=n-1$ for a window of length $n$. With `fixI0 = 0`, $n_{\mathrm{eff}}=n$ and the estimated initial state counts toward the parameter count $k$.

The fitting objective, including bootstrap refits, omits the first observation when it fixes the initial state. Estimated initial states use all observations. The runners count free coordinates in the fitted parameter bounds and add one residual variance for least squares. A value specified in advance with equal lower and upper bounds adds no parameter. A parameter chosen by fitting these same data still contributes to model complexity. Compare AICc on the same observations, initial-state treatment and likelihood measure. For Gaussian density versus count probability models, compare held-out forecast scores. Lower AICc indicates greater relative support under the chosen likelihood. The small-sample correction requires $n_{\mathrm{eff}}>k+1$. For example, the default GLM fit has $k=4$ (three growth parameters and one residual variance), so it needs at least seven observations with a fixed initial state. A shorter window stops the run with the error `GrowthPredict:getAICc:tooFewData`, as in QuantDiffForecast; before version 1.2.0 it was fitted and exported with an AICc of `Inf`. Historical AICc exports can use an earlier calculation. [AICc calculation](forecasting_growthmodels%20code/getAICc.m) · [Count-likelihood adjustment](forecasting_growthmodels%20code/growthAICcCountAdjustment.m)

## Rolling windows and forecast evaluation

This example evaluates four-step forecasts from six successive starting rows. The named preset selects the same windows as `Run_Forecasting_GrowthModels(1, 6, 20, 4)`.

```matlab
rng(1, 'twister');
opts = @options_forecast_mpoxCDC;
[~, ~, scoresByHorizon, summaryByHorizon] = Run_Forecasting_GrowthModels([], [], [], [], opts);
plotForecast_GrowthModels([], [], [], [], opts);
```

The first window fits rows 1–20 and forecasts rows 21–24. The last fits rows 6–25 and forecasts rows 26–29. For `N` observations and horizon `h`, a fully scored run requires `tend1 + windowsize1 - 1 + h <= N`. With the default performance exports enabled, the runner issues all forecast leads and scores each observed outcome. Pending targets have missing scores. A running score through lead h becomes available when every outcome through h is known. An observed later lead can have an individual score while an earlier outcome is pending. The rolling summary's windows column counts complete prefixes. Set getperformance to 0 to suppress the forecast performance CSVs.

<p align="center">
  <img src="docs/images/rollingForecasts.png" alt="One forecast panel per rolling window, showing data, prediction intervals and the end of each calibration window" width="100%">
</p>

*One panel per window, in window order: observations (blue circles), predictive median and 95% prediction limits (red), and the end of the calibration window (black dashed line). With six windows the panels form a 2-by-3 grid.*

<p align="center">
  <img src="docs/images/rollingParameters.png" alt="Observed series above the estimates of r, a, p and K for each window start" width="100%">
</p>

*Parameter estimates across windows. **Top:** the observed series. **Bottom:** for each window start, the estimate of $r$, $a$, $p$ and $K$ (red circles), its 95% bootstrap interval (blue dashed lines) and a smoothed trend (black dashed line).*

Forecast scores at horizon `h` summarize **all of the first `h` held-out observations**. For example, the four-step MAE averages four absolute errors. MAE and MSE use the issued predictive median: the median across the trajectories with observation noise, set to zero where negative. Coverage of the 95% prediction interval (reported as a percentage) and the weighted interval score (WIS) use the same trajectories. The rolling summary records the full requested horizon for each window. [Point errors and coverage](forecasting_growthmodels%20code/computeforecastperformance.m) · [WIS](forecasting_growthmodels%20code/computeWIS.m)

<p align="center">
  <img src="docs/images/forecastPerformance.png" alt="MAE, MSE, 95% prediction-interval coverage and WIS against forecast horizon for the quick-start forecast" width="65%">
</p>

*Forecast performance of the quick-start forecast against horizon: MAE, MSE, coverage of the 95% prediction interval and WIS. The value at horizon $h$ summarizes the first $h$ held-out observations.*

### Scores at each horizon and the baseline

![Weighted interval score and mean absolute error by forecast lead for the generalized logistic model and the last-count baseline](docs/images/leadScores.png)

*Each point shows the mean at one forecast lead across six overlapping 20-week windows in MATLAB. At one week, repeating the last count gave a lower mean absolute error than the GLM (95.3 vs. 140.4 cases), while the GLM gave a lower weighted interval score (77.3 vs. 92.7). At two, three and four weeks, the GLM had lower scores on both measures. These comparisons describe the six windows shown.*

A score over the first `h` steps averages an error one step ahead with an error `h` steps ahead, and a score by itself does not say whether the model is worth using. The forecast runner therefore also writes two files that separate the steps and compare the model with a forecast that needs no model.

The flat baseline repeats the last observation for weekly or annual targets, and the trailing seven-observation mean for daily counts. The bundled weekly mpox and cholera series use 1. Set `baselineWindow=7` in a copy of `options_forecast.m` for daily data. The by-horizon CSV records the effective `baseline_window`. Older unit-indexed options default to 1. Its interval at horizon `h` comes from the errors the same rule made `h` steps ahead earlier in the window, taken with both signs so that the median stays at the point forecast. It is scored with the same functions, on the same held-out observations. To override the options file for one run, pass `struct('baselineWindow', 7)` as the last argument of the runner. [Baseline](forecasting_growthmodels%20code/baselineForecast.m) · [Scores by horizon](forecasting_growthmodels%20code/forecastScoresByHorizon.m) · [Summary over windows](forecasting_growthmodels%20code/forecastSummaryByHorizon.m)

```matlab
% Reuse the summary returned by the six-window run above.
disp(array2table(summaryByHorizon(:, [1 2 3 11 14]), ...
    'VariableNames', {'model','lead','windows','WIS_at_lead','MAE_at_lead'}))
```

| File in `output/` | Rows | What to read |
| --- | --- | --- |
| `performance-forecasting-byHorizon-*.csv` | One per window, model and horizon. Model `0` is the baseline and `1` the growth model. | MAE, MSE, coverage and WIS over steps 1 to `h`, the WIS of the baseline over the same steps and their ratio, then the absolute error, coverage (0 or 100) and WIS **at step `h` alone**. |
| `performance-forecasting-summary-*.csv` | One per model and horizon. | The window count includes only forecasts with a finite MAE through lead `h`. The file reports mean MAE, mean WIS, coverage and ratios of mean MAE and WIS to the baseline, both through lead `h` and at lead `h` alone. For WIS through lead `h` it also reports the geometric mean of positive model-to-baseline ratios and the share of windows in which the model wins, counting each tie as half a win. |

A relative WIS below 1 means the model scored better than the baseline. The ratio of means weighs windows with large counts more, because the scores grow with the counts; the geometric mean and the share of windows weigh every window the same. Coverage at a single step is the share of windows whose interval held the observation, so it needs many windows to mean anything: with six windows it moves in steps of 17 points. Rolling windows overlap and their scores are not independent, so a difference seen on a handful of windows is weak evidence.

The baseline needs five historical errors to estimate an interval at a given lead. If fewer are available, it uses the errors from the longest shorter lead with at least five. If even lead one has fewer than five, the baseline still reports MAE and MSE for observed targets. WIS and interval coverage are then `NaN`.

## Outputs and diagnostics

Forecast trajectory CSVs include `predictive_median` (the issued 0.50 quantile after observation noise), `model_median` (before observation noise), and `point_forecast` (the value used for MAE, MSE and RMSE). The numeric flag `point_score_uses_model_median` is 1 for the model median and 0 for the predictive median. Since version 1.2.0 this toolbox uses the issued predictive median, as QuantDiffForecast does, so the flag is 0; earlier versions used the median of the noise-free trajectories, which remains in `model_median`. To reproduce MAE and MSE through lead *h*, take the mean absolute and mean squared differences between `data` and `point_forecast` over forecast rows 1 through *h* after calibration.

For cross-toolbox MAE and MSE, use the [issued-median benchmark](docs/point-benchmark/README.md). It scores all supplied forecast files on the same held-out observations and reports the number of shared targets.

In the single-origin score table, `WIS_at_lead` scores the target at lead *h*. `WIS_through_lead` averages target scores from lead 1 through *h* for the same model and origin. Both use the 23 issued quantiles, including the median, after negative quantiles are set to zero. The table also reports absolute and squared error and 95% interval coverage for each target alongside their running means. Coverage is expressed as a percentage in the explicitly labeled columns.

Run the median regression with `testPointForecastMedians` in the MATLAB code directory. Run the WIS regression with `testIssuedWIS` in the MATLAB code directory or `python -m pytest tests/test_issued_wis.py` in the Python directory.

Each invocation writes to its own `output/runs/<run_id>/` directory. Keep the directory together with its `run.mat` (MATLAB) or `run.json` (Python). Top-level files in `output/` remain available to older scripts and can be overwritten. For reproducible comparisons, read the saved run directory.

The plotters select the latest completed run matching the requested window range and plotting options, then check the calibration data and all window identities. To distinguish seeds or optimizer overrides, pass the saved directory explicitly. For example, supply the path as the last argument of `plotForecast_GrowthModels(1,1,20,4,@options_forecast,runDirectory)` in MATLAB or as `output_dir=run_directory` in Python. Archived results preserve the observations and scores available at forecast time. Regenerate older flat outputs to obtain verified run identities.

In rolling summaries, `time` is the one-based window-start row. In trajectory files it is the input time label. The second MATLAB output of either runner contains the bootstrap model trajectories for the **last** window processed. The per-window MAT files retain the other windows.

| Output in the saved run directory | What to read |
| --- | --- |
| `bootstrap-status-rollingwindow-*.csv` | Requested, accepted, retried and unresolved bootstrap fits by window. |
| `inference-status.csv` | One row per window, including any skipped fits. See [statistical eligibility](#statistical-eligibility). |
| `parameters-rollingwindow-*.csv` | The columns labeled `estimate` contain the **fit to the observed data**. `LB` and `UB` are bootstrap percentile limits. The exported label `K0` denotes $K$. |
| `diagnostics-rollingwindow-*.csv` | Each window's [optimizer diagnostics](#optimizer-diagnostics) and each parameter's bootstrap median, lower- and upper-bound hit fractions, flag for an estimate outside its interval, and flag for a best fit on a bound. |
| `AICcs-rollingwindow-*.csv` | AICc, its likelihood and penalty components, and the parameter count. See [Interpreting AICc exports](#interpreting-aicc-exports). |
| `MCSES-rollingwindow-*.csv` | Monte Carlo standard errors of the reported interval, from 500 resamples of the bootstrap estimates of each window. For each parameter: `_MCSE_CI_LB` and `_MCSE_CI_UB` (the 2.5% and 97.5% limits), `_MCSE_SCI` (the log span) and `_SE_bootmean` (the bootstrap standard deviation divided by $\sqrt{B}$, the only column before version 1.2.0). The last two columns give `B` and the number of resamples. Fixed parameters have `NaN`. Compare a limit's standard error with the width of the interval to judge whether `B` is large enough. |
| `SCIS-rollingwindow-*.csv` | The interval span $\log_{10}(\mathrm{UB}/\mathrm{LB})$. It is `NaN` unless both limits are positive. |
| `Fit-*.csv`, `Forecast-*.csv` | Observations, predictive median and 95% prediction limits from the plotting functions. A forecast file contains calibration rows followed by forecast rows. Every forecast row has its target time from the model grid. A future observation is missing until the corresponding count becomes available. |
| `quantile-fit-*.csv`, `quantile-forecast-*.csv` | 23 predictive quantiles from 0.010 to 0.990. Rows match the trajectory file in order. Use that file or `timevect2` for time labels. When forecast performance is enabled, `plotForecast_GrowthModels` also writes the forecast quantiles a second time as `quantile-flag1-*.csv`. |
| `performance-calibration-*.csv`, `performance-forecasting-*.csv` | Calibration length or forecast horizon, MAE, MSE, 95% prediction interval coverage and WIS. The performance MAT files also store RMSE and mean interval score. |
| `performance-forecasting-byHorizon-*.csv`, `performance-forecasting-summary-*.csv` | Forecast scores of the model and of the flat baseline at every horizon, per window and averaged over the windows. See [Scores at each horizon and the baseline](#scores-at-each-horizon-and-the-baseline). |
| `Forecast-growthModel-*.mat` | One workspace per window, including `P_model1d` (observed-data estimate), `Phatss_model1` (bootstrap parameter draws), `fitDiagnostics_model1d` (optimizer details) and `forecast_model12` (predictive draws). Fit-only filenames have `forecastingperiod-0`. |

When reading a parameter interval, first check whether the best fit reached a bound and how often refits reached that same bound. A displayed interval endpoint can reflect an optimizer limit. The runners warn when more than 5% of refits hit either individual bound, when the observed-data estimate lies outside its bootstrap interval, or when `startAgreement` is below 0.5. The runners also warn if only one of several starts converges. Fixed parameters have `NaN` bound-hit fractions. [Bound-hit calculation](forecasting_growthmodels%20code/boundHitFractions.m)

**A window needs a successful observed fit and all `B` successful refits.** The runner requires positive termination and finite results. It retries a failed bootstrap fit once on the identical simulated data, using additional starts and a smaller default finite-difference step. Explicit solver settings still apply. If any refit remains unresolved, the runner stops before issuing that window's intervals and scores. Incomplete runs are excluded from automatic plot selection. A finite solution returned for diagnostics with a nonpositive flag is ineligible for inference.

Inspect `bootExitflag`, `bootFval`, `bootAttempts`, `bootErrors` and `bootAccepted` in the window MAT file or `failed-bootstrap-*.mat`. The two attempt columns refer to the initial call and its retry. A missing second flag means no retry was needed. A caught numerical exception has flag `-Inf` and an error identifier. See `fitDiagnostics_model1d.solverTrace` and `solverTraceColumns` for observed-fit termination details.

### Optimizer diagnostics

Read the three rates together. For example, if 2 of 14 starts converge and only 1 reaches the final objective within tolerance, agreement is 50%, but only 7.1% of all starts reach that fit.

| Statistic | Calculation | What it measures |
| --- | --- | --- |
| `convergenceRate` | `nConverged / nAttempted` | Fraction of starts with a successful exit and a finite objective |
| `startAgreement` | `nNearOptimal / nConverged` | Fraction of converged starts within tolerance of the final fit |
| `nearOptimalRate` | `nNearOptimal / nAttempted` | Fraction of all starts that both converge and reach that tolerance |

Counts describe the last batch of the selected search. They exclude earlier batches and the separate refinement solve. A fit with fewer than two converged starts has undefined agreement (`NaN`). A fully fixed model has zero starts, undefined rates and agreement of 1 by convention. Earlier MATLAB versions grouped nearby solutions with `MultiStart`, so their agreement values are not directly comparable.

For Poisson and negative binomial fits, `agreementTolerance` is 0.01 in unscaled negative log-likelihood units plus `100 * eps(max(1, abs(reference)))` for roundoff. An omitted log-factorial constant cancels in the difference. Least squares uses `1e-4 * max(1, abs(reference))`. The final objective after any refinement is the reference for agreement.

If a better finite point beats the best successful fit by more than the tolerance, the solver retries with that point among the starts. Each search allows up to three batches. A failed solve can provide a seed, but only successful termination can confirm a fit. An unresolved improvement, including one from a wider search over `r`, prevents inference for that window.

The diagnostics CSV retains its first 37 columns and appends `nAttempted`, `nConverged`, `nNearOptimal`, `convergenceRate`, `nearOptimalRate`, `agreementTolerance`, `attempts` and `inferiorAttempts`. The last two count search batches and batches rejected for an inferior result. Bootstrap retries are tracked separately.

In each window MAT file, `fitDiagnostics_model1d.startTrace` records each start across batches of the selected search, including failures. Read the column names from `startTraceColumns`. The fields `startObjectives` and `startExitflags` describe the last batch, and `rescalePass` records any refinement.

### Statistical eligibility

Both languages check the original incidence before replacing a fixed initial zero with the integration seed. When the first observation fixes the initial condition it is excluded from this check. Full custom bounds that free the initial state can make the first observation informative. The status file uses the original one-based start row (`time`). Each window MAT file also includes `inferenceEligible`, `inferenceStatus` and `inferenceDiagnostics`.

| Status | Interpretation and action |
| --- | --- |
| `OK` | The checks allow inference. Review parameter bounds and optimizer diagnostics as usual. |
| `NO_POSITIVE_INCIDENCE` | Every informative observation equals zero. Skip fitting. Constant positive observations still qualify. |
| `DEGENERATE_SHAPE` | Either Richards model has fitted shape exactly zero. The growth equation vanishes. Withhold the fit, AICc and forecast. A nonzero shape of magnitude at most `sqrt(eps)` triggers `nearZeroShape` and a warning only. |
| `ZERO_RESIDUAL_VARIANCE` | An exact least-squares fit has undefined Gaussian AICc. Withhold Gaussian bootstrap inference. Count noise can still support a forecast. |
| `INVALID_RESIDUAL_VARIANCE` | The computed Gaussian bootstrap variance is nonpositive or nonfinite. Withhold bootstrap inference. |
| `IDENTICAL_BOOTSTRAP` | All simulated calibration datasets were identical across multiple replicates. Keep eligible observed estimates and AICc. Withhold the bootstrap intervals and forecast. |

Check the individual eligibility columns before using an estimate, AICc or forecast. `nUniqueBootstrap` counts distinct simulated datasets. One requested replicate is allowed for workflow checks and cannot establish uncertainty. The bootstrap status table records zero requests for a window skipped before simulation. A model's issued point forecast comes from the predictive draws, so the point, intervals, derived quantities and scores are missing when the ensemble is withheld. A skipped final window returns a correctly sized `NaN` matrix. Independent baseline scores remain available. Report the frequency of omissions and compare models on matched, scored origins. Filter AICc candidates to eligible finite values. If none remain, leave the selection empty.

For a direct regression check from the MATLAB code directory, run `addpath('tests')` and `testInferenceValidity127`. The test uses temporary files and includes Canadian mpox rows 35–46, followed by observations 18, 0, 2 and 0. No model forecast is issued for that window.

### Interpreting AICc exports

The rolling AICc table reports `neg2_log_likelihood` and `complexity_penalty`. Their sum is AICc. The penalty is 2k + 2k(k+1)/(n_eff−k−1), where k counts estimated quantities and n_eff counts informative observations. Compare fits on the same response, observation rows and initial-condition convention. The named columns equal the original first and second components, respectively.

## Reproduction numbers and doubling times

The growth-model plots also export `doublingtimes-*.csv` from the fitted calibration trajectories. Each row describes a successive doubling of cumulative incidence, with its mean elapsed time, percentile limits and the fraction of bootstrap trajectories reaching that doubling. Doubling times use the first crossing of each threshold, with linear interpolation between observations. A threshold reached at the final observation counts. The count that doubles is that of the series: the cases reported before the window are added to the fitted trajectory, so a window in which incidence is falling shows few doublings or none (a row of `NaN` with fraction 0). Earlier versions restarted the count at the first observation of each window, which gave short doubling times for any window not starting at the first row; rerun those. The first doublings of a series are short for the same reason when it begins after the outbreak did.

To estimate the effective reproduction number $R_t$, first run the matching fit or forecast. Pass a generation-interval options function, such as `@options_Rt`, before the optional run directory. It takes no inputs and returns `[type_GId1, mean_GI1, var_GI1]`. To use different settings, copy the options function and pass its handle. The default matches the default data file: the serial interval of mpox estimated from U.S. case pairs by symptom onset, a gamma distribution with mean 8.5 days and SD 5.0 days, written in weeks ([Madewell et al., 2023](https://doi.org/10.3201/eid2904.221622)). Earlier versions used mean 5 days and SD 8 days, the serial interval commonly assumed for cholera, which is now in `options_Rt_cholera.m`; with it the mpox estimates lie closer to 1. [Generation-interval options](forecasting_growthmodels%20code/options_Rt.m)

| `type_GId1` | Generation interval | Settings used |
| ---: | --- | --- |
| 1 | Gamma | Mean in observation-time units and variance in squared units |
| 2 | Exponential | Mean in observation-time units |
| 3 | Fixed | A lag of at least 0.01 observation-time units, rounded to the nearest 0.01 |

```matlab
plotFit_ReproductionNumber(1, 1, 20, @options_fit, @options_Rt);
plotForecast_ReproductionNumber(1, 1, 20, 4, @options_forecast, @options_Rt);
```

<p align="center">
  <img src="docs/images/Rt.png" alt="Fitted incidence above the effective reproduction number with its 95% interval" width="75%">
</p>

*Output of `plotFit_ReproductionNumber` for the fit-only example. **Top:** observations and fitted trajectories. **Bottom:** median $R_t$ (solid red) with its 95% interval (red dashed), the threshold $R_t = 1$ and the end of the calibration window (black dashed lines). The curve starts where the incidence history covers 95% of the generation-interval distribution.*

Each generation-interval specification has its own `generation_intervals/` subdirectory under the saved run. Call `plotFit_ReproductionNumber` for the desired settings before `plotRt`. A missing or mismatched specification raises an error. The rolling `Rts-*.csv` labels the median and adds a fifth column for coverage of the generation-interval distribution. The returned array still has four columns.

The renewal calculation interpolates incidence on a 0.01-unit grid and uses the incidence history within the window. The generation interval is measured as elapsed time from the start of the window, so the estimate does not depend on the time label of the first observation. For a fixed lag $g$, the estimate is $I(t)/I(t-g)$ wherever the lagged incidence is available and positive. Because incidence before the window is not used, estimates near the start of a window are too high. The third output of `get_Rt` gives the fraction of the generation-interval distribution that the available history covers, and the plots and the `Rt-*.csv` export leave out the estimates for which it is below 95% (the first two weeks of a window with the default settings). With a heavy-tailed generation interval and falling incidence, estimates just above that threshold can still be 10% to 20% too high; the coverage is exported so that a stricter cut can be applied. [Renewal calculation](forecasting_growthmodels%20code/get_Rt.m) · [Row selection](forecasting_growthmodels%20code/selectRtRows.m)

Earlier versions of `get_Rt.m` evaluated the gamma and exponential distributions at the time labels themselves, which gave values far too large for any window not starting at time zero, and placed the fixed lag one grid step late. Rerun $R_t$ results from rolling windows, or from series whose time index does not start at zero, that were produced with those versions.

Pair the values returned by `get_Rt` with `ts(2:end)`. The `Rt-*.csv` export has one row per unit of time after the start of the window, labelled with the time each estimate refers to, and ends with the last time of the window. Rows below the 95% coverage threshold are omitted, and the last column gives the coverage of each remaining row. If no time in the window reaches the threshold, the file holds the last time alone and a warning is issued.

## Python version

The `python` folder holds a Python port of the toolbox. Functions keep their MATLAB names and argument order, and results are archived under `output/runs/` with the same file names, so the sections above describe it as well. It needs Python with NumPy, SciPy and Matplotlib (tested with Python 3.12 and 3.13); MATLAB is not required. Install it from the repository root, then run the quick start:

```bash
pip install -e python
```

```python
import growthpredict as gp

gp.rng(1)
gp.Run_Forecasting_GrowthModels(1, 1, 20, 4)
gp.plotForecast_GrowthModels(1, 1, 20, 4)
```

Historical comparisons in this paragraph use the legacy saturation bound. The port uses SciPy's optimizer and ODE solver in place of `fmincon` and `ode15s`, and NumPy's random-number generators. On the bundled mpox series its fitted parameters meet the reference values of the MATLAB regression tests within the same tolerances. Bootstrap limits agree within Monte Carlo error; a seeded Python run repeats itself, but does not reproduce the MATLAB run with the same seed. The Python README gives the MATLAB-to-Python equivalents, the differences and the comparison with MATLAB. The scripts in the `legacy` folder are not ported. [Python README](python/README.md) · [Python tests](python/tests)

## Reproducibility and support

From the MATLAB code folder, choose one of these workflows. Save open figures first because the public runners close them. Use a single MATLAB session per output folder.

**Run all 20 examples and export the seven README figures without refitting.**

```matlab
plan = run_growthpredict_examples('check');
results = run_growthpredict_examples('all');
make_readme_figures(false);
```

**Regenerate only the README figures.** This runs three U.S. mpox examples with 1,000 total bootstrap refits.

```matlab
make_readme_figures
```

The [batch runner](forecasting_growthmodels%20code/run_growthpredict_examples.m) resets the seed to 1 before each analysis. The [exporter](forecasting_growthmodels%20code/make_readme_figures.m) uses the exact three directories recorded in `output/readme_runs.mat` and checks the data and settings. It stages all seven PNGs before updating `docs/images/`. Keep the archive directories for future redraws. A quick workflow test with `run_growthpredict_examples('smoke')` uses four refits per window and leaves the figure index unchanged. Its intervals are unsuitable for inference.

Record the repository revision (`git rev-parse HEAD`), MATLAB and toolbox versions (`ver`), input data, options functions, window arguments and random seed. Save the run directory and its settings alongside the exact input series. The runners create `output/` on first use. Results bundled with earlier versions were removed and remain in the Git history.

If plotting cannot find a MAT file, check that the runner and plotter use the same working folder, options, window range and horizon. To report an issue, include the commands, relevant options, error or warning text and a small shareable example. For a code contribution, describe the expected behavior and include a regression test. [GitHub Issues](https://github.com/gchowell/GrowthPredict-Toolbox/issues)

Scripts from earlier analyses that the runners and tests do not use are in the code folder's `legacy` folder. [Legacy scripts](forecasting_growthmodels%20code/legacy/README.md)

Run the full native validation in a fresh MATLAB session from the code folder. The public runners close figures. The integration check uses a temporary copy of the example data.

```matlab
report = validateGrowthPredict127();
```

The command runs eleven function-based suites (73 tests), sixteen standalone checks and a public workflow covering fitting, forecasting, overlapping runs, plotting and generation-interval selection. It raises an error on failure. The previous commands `validateGrowthPredict124()`, `validateGrowthPredict125()` and `validateGrowthPredict126()` forward to the current validator. See the [statistical eligibility checks](#statistical-eligibility), [historical comparisons](docs/validation/README.md) and [changelog](CHANGELOG.md).

## Citation and license

Chowell, G., Bleichrodt, A., Dahal, S., et al. (2024). GrowthPredict: A toolbox and tutorial-based primer for fitting and forecasting growth trajectories using phenomenological growth models. *Scientific Reports*, **14**, 1630. [Tutorial paper](https://doi.org/10.1038/s41598-024-51852-8) · [Software citation](CITATION.cff)

Related methods include Chowell (2017) on fitting dynamic models with quantified uncertainty and Bürger, Chowell and Lara-Díaz (2019) on comparing phenomenological growth models. [Uncertainty primer](https://doi.org/10.1016/j.idm.2017.08.001) · [Growth-model comparison](https://doi.org/10.3934/mbe.2019212)

GrowthPredict is distributed under the GNU General Public License v3.0 only. [License](LICENSE)
