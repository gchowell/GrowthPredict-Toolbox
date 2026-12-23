"""Objective of the growth-model fit.

Python port of ``growthObjectiveValue.m``, ``growthObjective.m`` and the legacy
wrapper ``plotModifiedLogisticGrowthMethods1.m``.
"""

from __future__ import annotations

import math

import numpy as np

from .counts import negbin_nll, validate_count_observations
from .errors import GrowthPredictError
from .models import growthIncidenceCurve


def growthObjectiveValue(fitcurve, observations, method1, alpha=1.0, d=1.0, *, condition_on_first=False):
    """Score a fitted incidence curve against the data.

    Port of ``growthObjectiveValue.m``.

    ``method1``
        0  sum of squared residuals
        1  Poisson negative log-likelihood
        3  negative binomial NLL, VAR = mean + alpha*mean
        4  negative binomial NLL, VAR = mean + alpha*mean^2
        5  negative binomial NLL, VAR = mean + alpha*mean^d

    The likelihoods leave out the term that depends only on the data,
    ``sum(log(y!))``; :func:`growthpredict.aicc.growthAICcCountAdjustment` adds
    it back for AICc. Zero means are exact. A positive count at zero
    mean has infinite negative log-likelihood. Invalid observations
    raise :class:`GrowthPredictError`.
    """
    yfit = np.asarray(fitcurve)
    ydata = np.asarray(observations)

    invalid = (
        yfit.size == 0
        or yfit.size != ydata.size
        or max(yfit.ndim, 1) > 2
        or max(ydata.ndim, 1) > 2
        or (yfit.ndim == 2 and min(yfit.shape) != 1)
        or (ydata.ndim == 2 and min(ydata.shape) != 1)
        or np.iscomplexobj(yfit)
        or np.iscomplexobj(ydata)
    )
    if not invalid:
        yfit = yfit.astype(float).ravel()
        ydata = ydata.astype(float).ravel()
        validate_count_observations(ydata, method1, condition_on_first)
        invalid = not (np.all(np.isfinite(yfit)) and np.all(np.isfinite(ydata)))
    if invalid:
        raise GrowthPredictError(
            "GrowthPredict:growthObjectiveValue:InvalidInput",
            "A score requires matching finite real observation and curve vectors.",
        )

    if np.any(yfit < 0):
        raise GrowthPredictError(
            "GrowthPredict:growthObjectiveValue:NegativeCurve",
            "The fitted incidence curve must be nonnegative.",
        )

    if condition_on_first:
        yfit, ydata = yfit[1:], ydata[1:]

    with np.errstate(all="ignore"):
        if method1 == 0:
            objfunction = np.sum((ydata - yfit) ** 2)
        elif method1 in (1, 3, 4, 5):
            if method1 != 1:
                power = 1 if method1 == 3 else (2 if method1 == 4 else d)
                if not (np.isfinite(alpha) and alpha > 0 and np.isfinite(power) and power > 0):
                    raise GrowthPredictError(
                        "GrowthPredict:growthObjectiveValue:InvalidObjective",
                        "Negative-binomial dispersion and power must be finite and positive.",
                    )
            # Degenerate count law at mean zero. A zero observation
            # contributes zero, a positive observation is impossible.
            zero = yfit == 0
            if np.any(zero):
                if np.any(ydata[zero] > 0):
                    return math.inf
                yfit, ydata = yfit[~zero], ydata[~zero]
            if method1 == 1:
                objfunction = np.sum(yfit - ydata * np.log(yfit))
            else:
                objfunction = negbin_nll(yfit, ydata, alpha, power)
        else:
            raise GrowthPredictError(
                "GrowthPredict:growthObjectiveValue:UnsupportedMethod",
                "method1 = %g is not supported; use 0, 1, 3, 4 or 5." % method1,
            )

    objfunction = float(objfunction)
    if not math.isfinite(objfunction):
        raise GrowthPredictError(
            "GrowthPredict:growthObjectiveValue:InvalidObjective",
            "The parameters do not give a finite real objective.",
        )

    return objfunction


def growthObjective(z, tvec, ydata, flag1, method1, full_output=False, *, condition_on_first=False):
    """Objective of the growth-model fit, without global variables.

    Port of ``growthObjective.m``; ``z = [r, p, a, K, I0, alpha, d]``.

    With ``full_output=False`` (the optimizer interface, MATLAB's one-output
    call) a trial whose ODE solve fails or whose score is not finite returns
    ``inf``. With ``full_output=True`` (MATLAB's multi-output call, used for
    the final evaluation in ``fit_model``) the same failures raise, so a
    penalty value can never be saved as an accepted fit, and the function
    returns ``(objfunction, fitcurve, C)`` where ``fitcurve`` is exactly the
    curve that was scored.
    """
    try:
        fitcurve, C = growthIncidenceCurve(z, tvec, flag1, return_cumulative=True)
        objfunction = growthObjectiveValue(fitcurve, ydata, method1, z[5], z[6],
                                           condition_on_first=condition_on_first)
    except GrowthPredictError:
        if full_output:
            raise
        return math.inf
    except (FloatingPointError, OverflowError, ZeroDivisionError, ValueError):
        if full_output:
            raise
        return math.inf

    if full_output:
        if not math.isfinite(objfunction):
            raise GrowthPredictError(
                "GrowthPredict:growthObjectiveValue:InvalidObjective",
                "A positive observation has zero fitted mean.",
            )
        return objfunction, fitcurve, C
    return objfunction


def plotModifiedLogisticGrowthMethods1(z, tvec, ydata, flag1, method1):
    """Legacy interface to the fitting objective (``plotModifiedLogisticGrowthMethods1.m``).

    The MATLAB function read ``flag1``, ``method1``, ``timevect`` and ``ydata``
    from global variables; the Python port takes them as arguments and forwards
    to :func:`growthObjective`. A trial that cannot be evaluated returns ``inf``.
    """
    return growthObjective(z, tvec, ydata, flag1, method1)
