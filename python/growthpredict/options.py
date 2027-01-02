"""Options of the fit and forecast runners.

Python port of ``options_fit.m``, ``options_forecast.m`` and their bundled
variants.

In MATLAB an options file is a function that returns twelve (fit) or fourteen
(forecast) values and sets the global ``method1``. A forecast options file may
return a fifteenth value for the baseline window. Here an options function
takes no input and returns an :class:`Options` object that holds the same
settings, ``method1`` included. Pass the function (or an ``Options`` object)
as the options argument of a runner or plotting function::

    Run_Forecasting_GrowthModels(1, 1, 20, 4, options_forecast_pois)

To keep a configuration of your own, write a function that returns a modified
copy::

    def options_fit_mydata():
        return options_fit().replace(cadfilename1='mydata', caddisease='Flu',
                                     flag1=GRM, model_name1='GRM', B=500)

or build one directly with ``Options(cadfilename1='mydata', ...)``.

Estimation and error models
    ``method1`` selects the estimator, ``dist1`` the observation noise used for
    the bootstrap and the predictive draws.

    method1 = 0  nonlinear least squares; choose dist1 in {0, 1, 2}:
                   0 = normal, 1 = Poisson, 2 = negative binomial with
                   VAR = factor1*mean (factor1 estimated from the residuals)
    method1 = 1  Poisson MLE                            -> dist1 = 1 (automatic)
    method1 = 3  negative binomial MLE, VAR = mean + alpha*mean     -> dist1 = 3
    method1 = 4  negative binomial MLE, VAR = mean + alpha*mean^2   -> dist1 = 4
    method1 = 5  negative binomial MLE, VAR = mean + alpha*mean^d   -> dist1 = 5

Growth models (``flag1``)
    EXP = -1, GGM = 0, GLM = 1, GRM = 2, LM = 3, RICH = 4, GOM = 5. Set
    ``flag1`` and ``model_name1`` together.

Input data (``./input``)
    Text file ``<cadfilename1>.txt`` with two columns and no header: the time
    index (0, 1, 2, ...) and the observed incidence. A file whose name begins
    with ``cumulative`` (case-insensitive) is converted to incidence on load.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

from .errors import GrowthPredictError
from .models import EXP, GGM, GLM, GOM, GRM, LM, RICH, MODEL_NAMES

__all__ = [
    "Options",
    "resolve_options",
    "options_fit",
    "options_fit_EXP_cholera",
    "options_fit_GLM",
    "options_fit_GRM",
    "options_fit_cholera",
    "options_fit_cholera_malawi",
    "options_fit_fluAlaska",
    "options_fit_mpox",
    "options_fit_mpoxCDC",
    "options_fit_mpoxChile",
    "options_fit_simulated",
    "options_fit_stochasticSIR",
    "options_forecast",
    "options_forecast_HIV",
    "options_forecast_NYC",
    "options_forecast_cholera",
    "options_forecast_mpox",
    "options_forecast_mpoxCDC",
    "options_forecast_mpoxChile",
    "options_forecast_nb",
    "options_forecast_pois",
]


@dataclass
class Options:
    """Settings of a fit or forecast analysis.

    Attributes
    ----------
    cadfilename1 : str
        Base name of the input file in ``./input`` (with or without ``.txt``).
    caddisease : str
        Disease/subject label for plots and CSV file names.
    datatype : str
        Data tag (e.g. 'cases', 'deaths', 'hospitalizations').
    method1 : int
        Estimation method (0 LSQ, 1 Poisson MLE, 3/4/5 negative binomial MLE).
    dist1 : int
        Error structure. Set automatically to ``method1`` for the likelihood
        methods (1, 3, 4, 5).
    numstartpoints : int
        Number of start points of the multi-start optimization.
    B : int
        Number of bootstrap realizations.
    flag1 : int
        Growth-model code.
    model_name1 : str
        Name of the model shown in plots (default: the abbreviation of ``flag1``).
    fixI0 : int
        1 = fix the initial value to the first data point, 0 = estimate it.
    getperformance : int
        1 = compute forecast performance metrics (forecast runner only).
    forecastingperiod : int
        Forecast horizon in time steps (forecast runner only).
    windowsize1 : int
        Length of the calibration window.
    tstart1, tend1 : int
        One-based row where the first and the last rolling window start.
    """

    cadfilename1: str = "Most_Recent_Timeseries_US-CDC"
    caddisease: str = "Mpox"
    datatype: str = "cases"
    method1: int = 0
    dist1: int = 0
    numstartpoints: int = 10
    B: int = 300
    flag1: int = GLM
    model_name1: str = None
    fixI0: int = 1
    getperformance: int = 1
    forecastingperiod: int = 0
    windowsize1: int = 20
    tstart1: int = 1
    tend1: int = 1
    baselineWindow: int = 1

    def __post_init__(self):
        if self.method1 in (1, 3, 4, 5):
            self.dist1 = self.method1  # the error structure follows the likelihood
        if self.model_name1 is None:
            self.model_name1 = MODEL_NAMES.get(self.flag1, str(self.flag1))
        self.fixI0 = int(self.fixI0)

    def replace(self, **changes):
        """A copy with some settings changed (``dist1`` follows ``method1`` again)."""
        if "flag1" in changes and "model_name1" not in changes:
            changes["model_name1"] = None
        return dataclasses.replace(self, **changes)


def resolve_options(options_pass, default):
    """Turn the options argument of a runner into an :class:`Options` object.

    ``None`` -> ``default()``; a function -> its return value; an ``Options``
    object -> itself.
    """
    if options_pass is None:
        options_pass = default
    if isinstance(options_pass, Options):
        return options_pass
    if callable(options_pass):
        opts = options_pass()
        if not isinstance(opts, Options):
            raise GrowthPredictError(
                "GrowthPredict:options", "The options function must return a growthpredict.Options object."
            )
        return opts
    raise GrowthPredictError(
        "GrowthPredict:options",
        "options_pass must be an options function (e.g. options_fit) or an Options object.",
    )


# <============================================================================>
# <============================== Fit options =================================>
# <============================================================================>


def options_fit():
    """Default fit options (``options_fit.m``): U.S. mpox cases, GLM, least squares
    with normal noise, 10 start points, 300 bootstrap realizations, one window
    of 20 observations starting at row 1."""
    return Options(
        cadfilename1="Most_Recent_Timeseries_US-CDC",
        caddisease="Mpox",
        datatype="cases",
        method1=0,
        dist1=0,
        numstartpoints=10,
        B=300,
        flag1=GLM,
        model_name1="GLM",
        fixI0=1,
        windowsize1=20,
        tstart1=1,
        tend1=1,
    )


def options_fit_EXP_cholera():
    """Fit the rising part of the main cholera wave before the decline.
    Use a Poisson likelihood on rows 51 to 58."""
    return Options(
        cadfilename1='cholera-epidemic.txt',
        caddisease='Cholera', datatype='cases', method1=1, dist1=1,
        numstartpoints=10, B=300, flag1=EXP, fixI0=1,
        windowsize1=8, tstart1=51, tend1=51,
    )


def options_fit_GLM():
    """Poisson MLE of the GLM on a simulated series with known parameters
    (r = 0.18, p = 0.94, K = 10000) (``options_fit_GLM.m``)."""
    return Options(
        cadfilename1="curve-GLM model-r-0.18-p-0.94-K-10000-M-1-dist1-1-factor1-1", caddisease="GLM",
        datatype="cases", method1=1, dist1=1, numstartpoints=10, B=300, flag1=GLM, model_name1="GLM",
        fixI0=1, windowsize1=120, tstart1=1, tend1=1,
    )  # fmt: skip


def options_fit_GRM():
    """Fit a generalized Richards curve to NYC rows 10 to 59.
    Check the shape estimate and its bound hits before interpreting the interval."""
    return Options(
        cadfilename1='curve-covid-nyc-cases',
        caddisease='Covid', datatype='cases', method1=0, dist1=0,
        numstartpoints=10, B=100, flag1=GRM, fixI0=1,
        windowsize1=50, tstart1=10, tend1=10,
    )


def options_fit_cholera():
    """Fit three overlapping windows around the main cholera wave.
    Use unweighted least squares and Pearson dispersion for count draws.
    Check poissonFallback in the window file."""
    return Options(
        cadfilename1='cholera-epidemic',
        caddisease='Cholera', datatype='cases', method1=0, dist1=2,
        numstartpoints=20, B=100, flag1=GLM, fixI0=1,
        windowsize1=12, tstart1=51, tend1=53,
    )


def options_fit_simulated():
    """Fit the main simulated wave after the long stretch of zeros.
    The legacy Malawi function retains its separate historical settings."""
    return Options(
        cadfilename1='simulated',
        caddisease='simulated', datatype='cases', method1=0, dist1=0,
        numstartpoints=20, B=100, flag1=LM, fixI0=1,
        windowsize1=20, tstart1=42, tend1=44,
    )


def options_fit_cholera_malawi():
    """Preserve the historical simulated example and output label.
    This file contains no observations from Malawi. Use options_fit_simulated
    for a shorter example. The MATLAB function ignores its two legacy inputs."""
    return Options(
        cadfilename1='simulated',
        caddisease='cholera-malawi', datatype='cases', method1=0, dist1=0,
        numstartpoints=20, B=200, flag1=GLM, fixI0=1,
        windowsize1=7, tstart1=1, tend1=80,
    )


def options_fit_fluAlaska():
    """Fit a logistic curve to the final 20 influenza death counts.
    The logistic model can represent declining incidence after the peak."""
    return Options(
        cadfilename1='curve1',
        caddisease='flu-1918', datatype='deaths', method1=1, dist1=1,
        numstartpoints=10, B=300, flag1=LM, fixI0=1,
        windowsize1=20, tstart1=31, tend1=31,
    )


def options_fit_mpox():
    """Fit a Richards curve to the first 20 weekly US observations.
    Compare with the GLM in options_fit on the same rows."""
    return Options(
        cadfilename1='Most_Recent_Timeseries_US-CDC',
        caddisease='Mpox', datatype='cases', method1=0, dist1=0,
        numstartpoints=10, B=300, flag1=RICH, fixI0=1,
        windowsize1=20, tstart1=1, tend1=1,
    )


def options_fit_mpoxCDC():
    """Fit the GLM by least squares to U.S. mpox rows 13 to 32."""
    return Options(
        cadfilename1="Most_Recent_Timeseries_US-CDC", caddisease="Mpox", datatype="cases", method1=0, dist1=0,
        numstartpoints=10, B=300, flag1=GLM, model_name1="GLM", fixI0=1, windowsize1=20, tstart1=13, tend1=13,
    )  # fmt: skip


def options_fit_mpoxChile():
    """Fit generalized growth to the first ten weeks in Chile.
    The rising phase precedes the peak in row 13."""
    return Options(
        cadfilename1='cases-weekly-mpox-Chile',
        caddisease='MpoxChile', datatype='cases', method1=1, dist1=1,
        numstartpoints=10, B=300, flag1=GGM, fixI0=1,
        windowsize1=10, tstart1=1, tend1=1,
    )


def options_fit_stochasticSIR():
    """Fit the full simulated SIR wave, including the decline, with a logistic curve.
    The simulation supplies observations, and the fit is phenomenological."""
    return Options(
        cadfilename1='Stochastic SIR simulation results (n=2) Poisson R=10 TimeStep=0.1 Aggregated',
        caddisease='SIRsim', datatype='cases', method1=1, dist1=1,
        numstartpoints=10, B=100, flag1=LM, fixI0=1,
        windowsize1=30, tstart1=1, tend1=1,
    )


# <============================================================================>
# <============================ Forecast options ==============================>
# <============================================================================>


def options_forecast():
    """Default forecast options (``options_forecast.m``): U.S. mpox cases, GLM,
    least squares with normal noise, 10 start points, 100 bootstrap
    realizations, one window of 20 observations and a 4-step forecast with
    performance metrics."""
    return Options(
        cadfilename1="Most_Recent_Timeseries_US-CDC",
        caddisease="Mpox",
        datatype="cases",
        method1=0,
        dist1=0,
        numstartpoints=10,
        B=100,
        flag1=GLM,
        model_name1="GLM",
        fixI0=1,
        getperformance=1,
        forecastingperiod=4,
        windowsize1=20,
        tstart1=1,
        tend1=1,
    )


def options_forecast_HIV():
    """Estimate the initial state for a Gompertz forecast.
    Four of eleven annual targets are present. The remaining seven retain
    their times and predictions with missing observations and scores."""
    return Options(
        cadfilename1='yearly-HIV-cases-national-National',
        caddisease='HIV', datatype='cases', method1=0, dist1=0,
        numstartpoints=20, B=100, flag1=GOM, fixI0=0,
        windowsize1=12, tstart1=1, tend1=1,
        getperformance=1, forecastingperiod=11, baselineWindow=1,
    )


def options_forecast_NYC():
    """Use the NYC validation window with logistic growth and a negative
    binomial variance of mean + alpha * mean^2. Compare against the trailing
    seven observations. A baseline window of seven assumes daily counts."""
    return Options(
        cadfilename1='curve-covid-nyc-cases',
        caddisease='CovidNYC', datatype='cases', method1=4, dist1=4,
        numstartpoints=10, B=100, flag1=LM, fixI0=1,
        windowsize1=20, tstart1=22, tend1=22,
        getperformance=1, forecastingperiod=4, baselineWindow=7,
    )


def options_forecast_cholera():
    """Forecast from rows 51 to 62 of the main weekly cholera wave.
    The original first ten observations are all zero. Use the same count
    noise as options_fit_cholera. The objective remains unweighted."""
    return Options(
        cadfilename1='cholera-epidemic',
        caddisease='Cholera', datatype='cases', method1=0, dist1=2,
        numstartpoints=10, B=100, flag1=GLM, fixI0=1,
        windowsize1=12, tstart1=51, tend1=51,
        getperformance=1, forecastingperiod=4, baselineWindow=1,
    )


def options_forecast_mpox():
    """Estimate the initial state by Poisson likelihood in two US windows.
    All seven weekly targets are available at both origins."""
    return Options(
        cadfilename1='Most_Recent_Timeseries_US-CDC',
        caddisease='MpoxUS', datatype='cases', method1=1, dist1=1,
        numstartpoints=10, B=100, flag1=GLM, fixI0=0,
        windowsize1=20, tstart1=4, tend1=5,
        getperformance=1, forecastingperiod=7, baselineWindow=1,
    )


def options_forecast_mpoxCDC():
    """Evaluate the quick-start GLM at six weekly forecast origins.
    The first origin matches options_forecast. Use this preset for the README panels."""
    return Options(
        cadfilename1='Most_Recent_Timeseries_US-CDC',
        caddisease='Mpox', datatype='cases', method1=0, dist1=0,
        numstartpoints=10, B=100, flag1=GLM, fixI0=1,
        windowsize1=20, tstart1=1, tend1=6,
        getperformance=1, forecastingperiod=4, baselineWindow=1,
    )


def options_forecast_mpoxChile():
    """Forecast ten weeks after observing twenty weeks in Chile.
    Estimate the initial state and use a negative binomial likelihood
    with variance equal to the mean plus alpha times the mean."""
    return Options(
        cadfilename1='cases-weekly-mpox-Chile',
        caddisease='MpoxChile', datatype='cases', method1=3, dist1=3,
        numstartpoints=10, B=100, flag1=GLM, fixI0=0,
        windowsize1=20, tstart1=1, tend1=1,
        getperformance=1, forecastingperiod=10, baselineWindow=1,
    )


def options_forecast_nb():
    """The default forecast with negative binomial MLE, VAR = mean + alpha*mean (``options_forecast_nb.m``)."""
    return options_forecast().replace(method1=3)


def options_forecast_pois():
    """The default forecast with Poisson MLE (``options_forecast_pois.m``)."""
    return options_forecast().replace(method1=1)


FIT_OPTIONS = {
    f.__name__: f
    for f in (
        options_fit, options_fit_EXP_cholera, options_fit_GLM, options_fit_GRM, options_fit_cholera,
        options_fit_cholera_malawi, options_fit_fluAlaska, options_fit_mpox, options_fit_mpoxCDC,
        options_fit_mpoxChile, options_fit_simulated, options_fit_stochasticSIR,
    )
}  # fmt: skip

FORECAST_OPTIONS = {
    f.__name__: f
    for f in (
        options_forecast, options_forecast_HIV, options_forecast_NYC, options_forecast_cholera, options_forecast_mpox,
        options_forecast_mpoxCDC, options_forecast_mpoxChile, options_forecast_nb, options_forecast_pois,
    )
}  # fmt: skip
