"""Model comparison: parameter counts and the corrected Akaike information criterion.

Python port of ``get_nparams.m``, ``getAICc.m`` and ``growthAICcCountAdjustment.m``.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.special import gammaln

from .counts import validate_count_observations
from .errors import GrowthPredictError, warn
from .objective import growthObjectiveValue
from .utils import Struct


def get_nparams(method1, dist1, flag1, fixI0):
    """Number of estimated quantities of a growth-model fit (``get_nparams.m``).

    Model parameters (by ``flag1``) + the initial value when ``fixI0 = 0`` +
    the parameters of the error model. Least squares counts one parameter for
    the residual variance whatever ``dist1`` is. ``dist1`` is kept in the
    argument list for compatibility; it is not used.
    """
    # flag -1=EXP 0=GGM 1=GLM 2=GRM 3=Logistic 4=RIC 5=Gompertz
    counts = {-1: 1, 0: 2, 1: 3, 2: 4, 3: 2, 4: 3, 5: 2}
    if flag1 not in counts:
        raise GrowthPredictError(
            "GrowthPredict:get_nparams:UnknownModel",
            "flag1 = %g is not a supported growth model (-1 to 5)." % flag1,
        )
    numparams = counts[flag1]

    if fixI0 == 0:  # initial value is estimated
        numparams += 1

    if method1 == 0:  # least squares: residual variance
        numparams += 1
    elif method1 == 1:  # Poisson: no extra parameter
        pass
    elif method1 in (3, 4):  # negative binomial: alpha
        numparams += 1
    elif method1 == 5:  # negative binomial: alpha and d
        numparams += 2
    else:
        raise GrowthPredictError(
            "GrowthPredict:get_nparams:UnsupportedMethod",
            "method1 = %g is not supported; use 0, 1, 3, 4 or 5." % method1,
        )

    return numparams


def getAICc(method1, dist1, flag1, fixI0, fval, n, fvalAdjust=None, nFree=None):
    """Corrected Akaike information criterion of a growth-model fit (``getAICc.m``).

    Parameters
    ----------
    fval : float
        Objective value at the fit (sum of squares for ``method1 = 0``,
        negative log-likelihood without the ``sum(log(y!))`` term otherwise).
    n : int
        Number of observations in the calibration window.
    fvalAdjust : float, optional
        (Count likelihoods) amount that completes ``fval`` to the full negative
        log-likelihood, from :func:`growthAICcCountAdjustment`. Omitted -> 0.

    nFree : int, optional
        Number of free optimizer coordinates, including fitted count dispersion
        parameters. Least squares adds a separately estimated residual variance.

    Returns
    -------
    AICc, part1, part2, numparams, nEff
        ``AICc = part1 + part2``, ``part1 = -2 log L``,
        ``part2 = 2k + 2k(k+1)/(nEff-k-1)``. Least squares uses the complete
        Gaussian log-likelihood,
        ``-2 log L = nEff*log(SSE/nEff) + nEff*log(2*pi) + nEff``.
        ``nEff = n - 1`` when ``fixI0 = 1``: the first fitted value equals the
        first observation by construction. With too few informative data
        points (``nEff <= k + 1``) the small-sample term is not defined and a
        ``GrowthPredictError`` (``GrowthPredict:getAICc:tooFewData``) is
        raised, as in ``getAICc`` of QuantDiffForecast. Before v1.2.0 the
        function returned ``inf`` with a warning. With zero Gaussian SSE
        the variance estimate collapses: AICc and part1 are NaN. Rank only
        finite scores and report no selection if all candidates are invalid.
    """
    if fvalAdjust is None or np.size(fvalAdjust) == 0:
        fvalAdjust = 0

    numparams = (get_nparams(method1, dist1, flag1, fixI0) if nFree is None
                 else int(nFree) + int(method1 == 0))

    nEff = n
    if fixI0 is not None and fixI0 == 1:
        nEff = n - 1

    if nEff <= numparams + 1:

        raise GrowthPredictError(
            "GrowthPredict:getAICc:tooFewData",
            "AICc needs at least k + 2 informative data points: n = %g, k = %g estimated quantities "
            "(k must be at most n - 2). Increase the calibration period." % (nEff, numparams),
        )

    part2 = 2 * numparams + (2 * numparams * (numparams + 1)) / (nEff - numparams - 1)

    if method1 == 0:
        if fval == 0:
            warn("GrowthPredict:DegenerateAICc", "Zero residual variance. Gaussian AICc is undefined.")
            return np.nan, np.nan, part2, numparams, nEff
        if not np.isfinite(fval) or fval < 0:
            raise GrowthPredictError("GrowthPredict:InvalidSSE", "SSE must be finite and nonnegative.")
        # Keep the ordinary calculation and avoid underflow at very small scales.
        mean_sse = float(fval) / nEff
        log_mse = np.log(mean_sse) if mean_sse > 0 else np.log(fval) - np.log(nEff)
        part1 = float(nEff * log_mse + nEff * np.log(2 * np.pi) + nEff)
    else:
        part1 = 2 * (fval + fvalAdjust)

    AICc = part1 + part2

    return AICc, part1, part2, numparams, nEff


def growthAICcCountAdjustment(method1, ydata, fixI0=None, alpha=None, d=None, *, conditioned=True):
    """Complete the count objective to a full log-likelihood for AICc.

    Current fits exclude the first observation if it supplies the initial
    state. Restore the log-factorials of the informative observations.
    For an older or explicitly all-row objective pass conditioned=False,
    together with the fitted dispersion and variance exponent.
    """
    ydata = np.asarray(ydata, dtype=float).ravel()
    adj = 0.0
    info = Struct(logFactorialTerm=0.0, firstPointTerm=0.0, nInformative=int(ydata.size))

    if method1 not in (1, 3, 4, 5):
        return adj, info
    if alpha is None or np.size(alpha) == 0:
        alpha = 1
    if d is None or np.size(d) == 0:
        d = 1

    y = ydata

    pinned = np.zeros(y.size, dtype=bool)
    if fixI0 is not None and fixI0 == 1 and y.size > 0:
        pinned[0] = True

    validate_count_observations(y, method1, np.any(pinned))
    logFact = float(np.sum(gammaln(y[~pinned] + 1)))

    firstTerm = 0.0
    if np.any(pinned) and not conditioned:
        y1 = y[pinned]
        firstTerm = growthObjectiveValue(y1, y1, method1, alpha, d)

    adj = logFact - firstTerm
    info = Struct(
        logFactorialTerm=logFact, firstPointTerm=firstTerm, nInformative=int(np.count_nonzero(~pinned))
    )
    return adj, info
