"""Statistical eligibility of one window, separate from solver convergence."""

from __future__ import annotations

import csv

import numpy as np

from .models import GRM, RICH
from .utils import Struct


def growthInferenceValidity(y, conditioned, flag1, method1, dist1, P=None, fval=None, simulations=None):
    """Evaluate the checks available at the data, fit or simulation stage.

    Use original observations, before substituting a nonzero starting state.
    Each column of simulations is one synthetic calibration dataset.  Exact
    equality is intentional: small rates and low residuals are valid inputs.
    Eligibility means no check so far has ruled out a calculation.
    """
    informative = np.asarray(y).ravel()[int(bool(conditioned)):]
    empty = bool(np.all(informative == 0))
    shape = np.nan
    if P is not None and np.size(P) and flag1 in (GRM, RICH):
        shape = np.asarray(P).ravel()[2]
    degenerate = bool(shape == 0)
    near = bool(0 < abs(shape) <= np.sqrt(np.finfo(float).eps))
    # Least squares always reports a Gaussian AICc. Its bootstrap need not
    # be Gaussian, so the two eligibility decisions can differ.
    zero = bool(method1 == 0 and fval is not None and np.size(fval) and fval == 0)
    distinct = np.nan
    identical = False
    if simulations is not None and np.size(simulations):
        samples = np.asarray(simulations)
        distinct = int(np.unique(samples, axis=1).shape[1])
        identical = samples.shape[1] > 1 and distinct == 1

    if empty:
        status = "NO_POSITIVE_INCIDENCE"
    elif degenerate:
        status = "DEGENERATE_SHAPE"
    elif identical:
        status = "IDENTICAL_BOOTSTRAP"
    elif zero:
        status = "ZERO_RESIDUAL_VARIANCE"
    else:
        status = "OK"

    fit = not (empty or degenerate)
    bootstrap = fit and not identical and not (zero and dist1 == 0)
    return Struct(status=status, allZeroWindow=empty, nInformative=int(informative.size),
                  nPositive=int(np.count_nonzero(informative > 0)), conditionOnFirst=bool(conditioned),
                  fitEligible=fit, aiccEligible=fit and not zero, bootstrapEligible=bootstrap,
                  forecastEligible=bootstrap, degenerateShape=degenerate, nearZeroShape=near,
                  zeroResidualVariance=zero, nUniqueBootstrap=distinct, identicalBootstrap=identical)


def write_inference_status(path, rows):
    """Write one decision per original window, including every omission."""
    with open(path, 'w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(['time', *rows[0][1]])
        for i, diag in rows:
            writer.writerow([i, *(int(v) if isinstance(v, bool) else v for v in diag.values())])
