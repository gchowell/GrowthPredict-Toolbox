# Gaussian bootstrap variance in GrowthPredict v1.1.3

Rerun both the fit and the forecast if you used least squares with Gaussian noise and estimated the initial condition (`method1 = 0`, `dist1 = 0`, `fixI0 = 0`). The fitted curve and AICc for the observed data stay the same. Bootstrap samples, interval limits, predictive medians and scores can change. Earlier analysis files retain their original values until you rerun the relevant window.

## Why the denominator changes

The variance used to simulate observations is `SSE / (nEff - nFree)`. The numerator is the sum of squared residuals. A first observation that sets the initial condition has zero residual and is excluded from `nEff`. An estimated initial condition contributes one free curve parameter. A parameter fixed by equal bounds contributes none. AICc counts the variance as one additional likelihood parameter, so the AICc count is still `nFree + 1` for least squares.

The previous calculation used the full window length minus the AICc parameter count. With a fixed first observation the two denominators coincide. With an estimated initial condition the old denominator was one too small. A window with no residual degrees of freedom now raises a calibration error before simulation.

## Numerical check

The tests use an exponential growth model and the first 17 observations of the [San Francisco influenza series](https://github.com/gchowell/QuantDiffForecast-Toolbox/blob/73be1ef2bae85442153ac99069c1650b47373e58/forecasting_odemodels%20code/input/curve-flu1918SF.txt). The counts are embedded in the two regression tests. The comparison uses [GrowthPredict commit 649fa8f](https://github.com/gchowell/GrowthPredict-Toolbox/commit/649fa8f62308f097bdcc213625bf75fffee37f06) as the baseline.

| Initial condition | Growth rate | nEff | nFree | Old df | New df | Old Python SD | New Python SD | New Octave SD | New MATLAB SD |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Estimated | Estimated | 17 | 2 | 14 | 15 | 5.919511 | 5.718791 | 5.718772 | 5.718777 |
| Fixed at 4 | Estimated | 16 | 1 | 15 | 15 | 7.759044 | 7.759044 | 7.759028 | 7.759028 |
| Estimated | Fixed at 0.2 | 17 | 1 | 15 | 16 | 5.743937 | 5.561543 | 5.561547 | 5.561522 |

The first row has Python SSE 490.568517. Dividing by 15 gives a variance of 32.704568. Its square root is the saved bootstrap standard deviation `factor1`. The test compares each estimate with the residuals from its own fit because the numerical solvers differ slightly.

## Verification on 2026-12-14

- **Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0.** All 227 tests passed. The three warnings also occurred on the baseline. Two concern parameter bounds in the existing zero-initial-state test and one concerns a pytest plugin. Five of the seven new tests failed on the baseline, including four estimated-state checks and the zero-degrees-of-freedom diagnostic. Both fixed-state checks already passed.
- **Before and after comparison.** Nine seeded Python forecast runs used the same data, horizon of two and seed of 1. The original fit, objective and AICc were identical in all nine comparisons. The checked bootstrap parameters, simulated data and forecast arrays were identical for the fixed-state Gaussian model, least squares with Poisson or Pearson-scaled noise and each of the four count likelihoods. Only the two estimated-state Gaussian cases changed. These short runs check calculations, not empirical coverage.
- **GNU Octave 7.3.0, Statistics 1.5.3.** All seven standalone checks in the main README passed. Checks using tables also used Tablicious revision `979a496`. A separate comparison executed the variance and AICc sections extracted from both MATLAB runners before and after the change. All three scenarios gave the expected degrees of freedom. Each scenario also completed eight bootstrap refits with 20 predictive draws per refit and finite scores.
- **MATLAB.** The native MATLAB run reported 73 unit tests passed, 0 failed and 0 incomplete. The standalone checks reached the final success message. The Gaussian test reported residual degrees of freedom of 15, 15 and 16 for the three cases in the table. When both the rate and the initial condition were estimated, the standard deviation was 5.71877666 and AICc was 113.24995756.
- **Scope.** The standalone MATLAB and Octave Gaussian checks used the toolbox ODE, objective, AICc, noise and variance functions with `fminsearch`. The Python tests exercised the fitting and forecasting runners end to end. The MATLAB log does not establish an end-to-end run of both graphical runners with Gaussian noise.

## Reproduce the regression tests

From the `python` directory, run the focused tests or the full suite.

```bash
python -m pytest -q tests/test_gaussian_bootstrap.py
python -m pytest -q
```

From the `forecasting_growthmodels code` directory in Octave with the Statistics package installed, run the following commands. In MATLAB omit the first line.

```matlab
pkg load statistics
addpath('tests')
testGaussianBootstrapVariance
```
