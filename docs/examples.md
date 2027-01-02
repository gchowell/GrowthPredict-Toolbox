# GrowthPredict example guide

The examples cover seven growth models in 11 fits and 9 forecasts. For a first run, use the U.S. mpox forecast. To compare estimators, change the options handle and keep the calibration and target rows fixed.

## Run the examples in MATLAB

Start in the repository root. Save any open figures before running the toolbox. Use one MATLAB session per output folder. The complete batch requires Optimization Toolbox, Statistics and Machine Learning Toolbox, and Curve Fitting Toolbox.

```matlab
cd(fullfile(pwd, 'forecasting_growthmodels code'))
plan = run_growthpredict_examples('check');
disp(struct2table(plan(:)))
```

The check reads the files and validates the methods, model names, observation grids, calibration rows, minimum sample sizes for AICc and availability of positive incidence. It counts pending targets. It does not call the optimizer.

Choose one workflow from the code folder.

| Goal | MATLAB commands | Bootstrap refits |
| --- | --- | ---: |
| Test the entire workflow with small samples | `trial = run_growthpredict_examples('smoke');` | 120 |
| Rebuild just the seven README images | `make_readme_figures` | 1,000 |
| Run all 20 examples | `results = run_growthpredict_examples('all');` | 4,400 |
| Export after the full batch, or redraw the last figure batch | `make_readme_figures(false);` | 0 |

The batch resets the seed to 1 before each example. It writes an index under `output/examples-*.csv` after each run and reports failures together at the end. Look in the directory in the **folder** column for the original files. Flat files in `output/` can be replaced by a later example. A successful full batch records the first three archives in `output/readme_runs.mat`. The small workflow test leaves that index alone. Four replicates test the code path only. Use the Monte Carlo errors in `MCSES-rollingwindow-*.csv` to assess interval precision even at the example defaults.

The seven figures in the main README come from three MATLAB examples. The exporter uses `options_forecast` for the single forecast and its cumulative scores, `options_fit` for the fit and reproduction number, and `options_forecast_mpoxCDC` for the rolling forecasts, parameter estimates and scores by lead. It generates all seven PNGs before replacing the files in `docs/images/`. The Python figures are in `python/docs/images/`. The reproduction number uses the weekly mpox generation interval in `options_Rt`. For other series, choose a generation interval appropriate to the disease and express it in the same time units as the observations.

## Forecast settings

Each start is a **one-based input row**. A width of 20 and a start of 4 use rows 4–23. Lead one is row 24. A range of starts includes both endpoints. All nine presets export performance, have 100 refits per window and use the last observation as baseline except NYC, where the baseline averages seven observations. The number of box-wide starts is 10 except for HIV, which uses 20.

| Options function | Data and model | Starts | Width | Leads | Initial state | Estimation and noise |
| --- | --- | ---: | ---: | ---: | --- | --- |
| `options_forecast` | U.S. mpox, GLM | 1 | 20 | 4 | Fixed | Least squares, Gaussian |
| `options_forecast_pois` | U.S. mpox, GLM | 1 | 20 | 4 | Fixed | Poisson likelihood |
| `options_forecast_nb` | U.S. mpox, GLM | 1 | 20 | 4 | Fixed | Negative binomial, linear variance |
| `options_forecast_mpoxCDC` | U.S. mpox, GLM | 1–6 | 20 | 4 | Fixed | Least squares, Gaussian |
| `options_forecast_mpox` | U.S. mpox, GLM | 4–5 | 20 | 7 | Estimated | Poisson likelihood |
| `options_forecast_mpoxChile` | Chile mpox, GLM | 1 | 20 | 10 | Estimated | Negative binomial, linear variance |
| `options_forecast_cholera` | Cholera, GLM | 51 | 12 | 4 | Fixed | Least squares, dispersed count draws |
| `options_forecast_HIV` | Annual HIV counts, GOM | 1 | 12 | 11 | Estimated | Least squares, Gaussian |
| `options_forecast_NYC` | NYC COVID-19, LM | 22 | 20 | 4 | Fixed | Negative binomial, quadratic variance |

The NYC example uses the [validation window](validation/v1.2.5.md#nyc-example) and assumes daily observations for its trailing seven-observation baseline. In the HIV file, rows 13–16 are present and seven targets lie beyond the series. The example treats the final reported count as supplied. Its sharp decline warrants checking reporting completeness before drawing a substantive conclusion.

## Fit settings

All fits condition on the first observation. The two rolling fits use 20 box-wide starts. The others use 10.

| Options function | Data and model | Starts | Width | B | Estimation and noise |
| --- | --- | ---: | ---: | ---: | --- |
| `options_fit` | U.S. mpox, GLM | 1 | 20 | 300 | Least squares, Gaussian |
| `options_fit_mpox` | U.S. mpox, RICH | 1 | 20 | 300 | Least squares, Gaussian |
| `options_fit_mpoxCDC` | U.S. mpox, GLM | 13 | 20 | 300 | Least squares, Gaussian |
| `options_fit_mpoxChile` | Early Chile mpox, GGM | 1 | 10 | 300 | Poisson likelihood |
| `options_fit_EXP_cholera` | Rising cholera wave, EXP | 51 | 8 | 300 | Poisson likelihood |
| `options_fit_cholera` | Cholera, GLM | 51–53 | 12 | 100 | Least squares, dispersed count draws |
| `options_fit_fluAlaska` | Influenza deaths, LM | 31 | 20 | 300 | Poisson likelihood |
| `options_fit_GRM` | NYC COVID-19, GRM | 10 | 50 | 100 | Least squares, Gaussian |
| `options_fit_GLM` | Simulated GLM with known parameters | 1 | 120 | 300 | Poisson likelihood |
| `options_fit_simulated` | Simulated incidence, LM | 42–44 | 20 | 100 | Least squares, Gaussian |
| `options_fit_stochasticSIR` | Stochastic SIR simulation, LM | 1 | 30 | 100 | Poisson likelihood |

The [model table](../README.md#growth-models) gives the equations. For the simulated GLM, compare the estimated parameters with the generating values of 0.18 for r, 0.94 for p and 10,000 for K. The logistic model is a phenomenological fit to the stochastic SIR series. It does not estimate SIR transition rates.

## Inspect the output

After a full batch, use the returned paths to inspect the same six origins used for the figure.

```matlab
folder = results(strcmp({results.name}, 'options_forecast_mpoxCDC')).folder;
disp(readtable(fullfile(folder, 'inference-status.csv')))
files = dir(fullfile(folder, 'performance-forecasting-summary-*.csv'));
S = readmatrix(fullfile(folder, files(1).name), 'NumHeaderLines', 1);
disp(array2table(S(:, [1 2 3 11 14]), 'VariableNames', ...
    {'model','lead','windows','WIS_at_lead','MAE_at_lead'}))
```

Model 0 repeats the last weekly count and model 1 is the GLM. Columns 11 and 14 summarize each lead separately. Columns 6 and 4 average WIS and MAE through that lead. For a comparison across estimators, use the same origins and observed outcomes. The six windows overlap, so the comparison illustrates the metrics and gives limited evidence about performance elsewhere.

1. Check `inference-status.csv` for whether each estimate, AICc and forecast is eligible. In the bootstrap status table check requested, accepted, retried and unresolved refits.
2. Inspect agreement, convergence, near-optimal starts and bound hits in `diagnostics-rollingwindow-*.csv`. A successful optimizer result can still have a bound-limited interval.
3. Check `point_forecast` and `predictive_median` in a forecast CSV. The model median excludes observation noise. Compare the issued forecasts to the baseline at each lead using the by-horizon file.
4. For the cholera presets, `dist1 = 2` changes the simulated counts. Least squares stays unweighted. Inspect `dist1_boot` and `poissonFallback` in the per-window MAT file.

### Optional eligibility demonstration

The first ten cholera counts are zero. To demonstrate how GrowthPredict retains the baseline and withholds an unsupported model forecast, override the active window for one run.

```matlab
[~, paths, scores] = Run_Forecasting_GrowthModels(1, 1, 10, 4, @options_forecast_cholera);
assert(all(isnan(paths(:))))
assert(all(isnan(scores(scores(:,2)==1, 10))))
disp(readtable(fullfile('output', 'inference-status.csv')))
```

### Python reference check

The [per-example results](example-checks-python.csv) record a seed-1 run with the bundled input files, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. All 30 windows were eligible. All 4,400 requested refits were accepted. Of 79 forecast targets counted across examples and origins, 72 were observed and seven were pending. The paired MATLAB options were evaluated in GNU Octave and matched the Python settings. MATLAB uses a different optimizer and random stream, so its results can differ.

Two warnings illustrate why the bound columns matter. In the cholera fit starting at row 53, 28% of refits reached the upper bound of p. In the Chile forecast, 21% reached the lower dispersion bound. Interpret those interval endpoints cautiously. A comparison with the Poisson model is useful for the Chile example.

## Reproducing older examples

The update targets the [v1.2.7 source snapshot](https://github.com/gchowell/GrowthPredict-Toolbox/tree/842057c8358d748e90ee8040382ebd3adfd2fca4). Existing saved runs retain their original settings. Use that snapshot to reproduce earlier named presets exactly.

- Pass `(1,1,10,4)` to restore the original default forecast window. The quick-start commands with explicit window arguments are unchanged.
- For the former final-20 U.S. GLM fit use `@options_fit_mpoxCDC`. The shorter name `@options_fit_mpox` now selects a Richards fit on the first 20 rows.
- The historical `@options_fit_cholera_malawi` still selects 80 seven-row GLM windows on the simulated input. The package contains no Malawi observations. It is excluded from the active batch.
- The U.S. estimated-state forecast, the Chile examples and the SIR example use clearer output labels. Use the batch index to locate their CSVs.
- The estimator, noise, initial state and window are scientific assumptions. Select them for the particular series before using an example for research. Method 5, custom bounds, the legacy saturation rule and parallel optimization remain optional. The current likelihood, retry and inference checks operate automatically.
