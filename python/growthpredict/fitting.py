"""Parameter estimation: initial guesses and the multi-start fit of one window.

Python port of ``initialParams.m`` and ``fit_model.m``.

MATLAB calls ``fmincon`` (algorithm ``sqp``) for each start. Python uses
SciPy's ``SLSQP`` by default. Both implementations use the same parameter
bounds, objective scaling and acceptance rules. A failed Python solve may
supply its best finite evaluation as a retry seed. MATLAB evaluates the
last point returned by ``fmincon``. Only a successful solve can confirm a fit.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np
from scipy.optimize import Bounds, minimize

from .errors import GrowthPredictError, warn
from .models import growthIncidenceCurve
from .objective import growthObjective
from .utils import Struct, get_rng, validate_time_grid
from .counts import validate_count_observations

__all__ = ["initialParams", "fit_model", "FitResult"]

_REALMIN = np.finfo(float).tiny


def initialParams(data1, flag1):
    """Initial guess ``[r, p, a, K, I0, alpha, d]`` for the model ``flag1`` (``initialParams.m``)."""
    data1 = np.asarray(data1, dtype=float).ravel()
    s = float(np.sum(data1))
    y1 = float(data1[0])

    if flag1 == -1:
        params0 = [1, 1, 1, s, y1, 1, 1]
    elif flag1 == 0:
        params0 = [1, 0.9, 1, s, y1, 1, 1]
    elif flag1 == 1:
        params0 = [0.1, 0.9, 1, s, y1, 1, 1]
    elif flag1 == 2:
        params0 = [0.1, 0.9, 1, s, y1, 1, 1]
    elif flag1 == 3:
        params0 = [0.1, 1, 1, s, y1, 1, 1]
    elif flag1 == 4:
        params0 = [0.1, 1, 0.9, s, y1, 1, 1]
    elif flag1 == 5:
        # A positive seed is needed for the logarithm even when the first
        # observation is zero and the initial state will be estimated.
        c_seed = .01 if y1 == 0 else y1
        k_seed = s - y1 + c_seed
        r_guess = 1 - c_seed / k_seed
        a_guess = r_guess / np.log(k_seed / c_seed) if k_seed != c_seed else 1.
        params0 = [r_guess + 0.001, 1, a_guess, s, y1, 1, 1]
    else:
        params0 = [0.1, 0.9, 1, s, y1, 1, 1]

    return np.array(params0, dtype=float)


class FitResult(NamedTuple):
    """The nine outputs of ``fit_model.m``, in the same order.

    Unpack it like the MATLAB call,
    ``P, residual, fitcurve, forecastcurve, timevect2, initialguess, fval, flagg, fitDiagnostics = fit_model(...)``,
    or use the names (``result.P``, ``result.fval`` ...).
    """

    P: np.ndarray
    residual: np.ndarray
    fitcurve: np.ndarray
    forecastcurve: np.ndarray
    timevect2: np.ndarray
    initialguess: np.ndarray
    fval: float
    flagg: float
    fitDiagnostics: Struct


# <============================================================================>
# <============================ Local functions ===============================>
# <============================================================================>

_T_BOUND = 1e6
_FAILGAP = 1e3


def _localBound(v):
    """Monotone, bounded transform of the scaled objective handed to the optimizer.

    v <= T       : g = v
    v >  T       : g = T + log1p(v - T)   (continuous, <= T + 710)
    v not finite : g = T + FAILGAP        (a failed solve)

    A failed trial is therefore worse than every finite objective value.
    """
    if not math.isfinite(v):
        return _T_BOUND + _FAILGAP
    if v > _T_BOUND:
        return _T_BOUND + math.log1p(v - _T_BOUND)
    return v


def _localUnbound(g):
    """Inverse of :func:`_localBound`; the failure value maps back to ``inf``."""
    if not math.isfinite(g) or g >= _T_BOUND + _FAILGAP:
        return math.inf
    if g > _T_BOUND:
        try:
            return _T_BOUND + math.expm1(g - _T_BOUND)
        except OverflowError:
            return math.inf
    return g


def _localToT(Z, tf):
    T = np.array(Z, dtype=float, copy=True)
    if np.any(tf):
        T[..., tf] = np.log10(np.maximum(T[..., tf], _REALMIN))
    return T


def _localFromT(T, tf):
    Z = np.array(T, dtype=float, copy=True)
    if np.any(tf):
        with np.errstate(over="ignore"):
            Z[..., tf] = 10.0 ** Z[..., tf]
    return Z


def _lhsdesign(n, p, rng, iterations=50):
    """Latin hypercube sample, best of ``iterations`` by the maximin criterion.

    Stands in for ``lhsdesign(n,p,'criterion','maximin','iterations',50)``:
    each column is a random permutation of the n strata with a uniform draw
    inside each stratum; among the candidate designs the one with the largest
    minimum distance between points is kept.
    """
    best = None
    best_score = -math.inf
    for _ in range(max(1, int(iterations))):
        X = np.empty((n, p))
        for j in range(p):
            X[:, j] = (rng.permutation(n) + rng.random(n)) / n
        if n < 2:
            return X
        diff = X[:, None, :] - X[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", diff, diff)
        score = d2[np.triu_indices(n, 1)].min()
        if score > best_score:
            best_score = score
            best = X
    return best


def _localMakeStarts(nBox, nJit, LBt, UBt, t0, free, rng):
    """Start points in the optimizer's (possibly log10) coordinates, one per row.

    nBox points cover the box of the free coordinates (Latin hypercube),
    nJit points are jittered copies of the seed (sd = 5% of each range),
    the seed itself is always the last row.
    """
    nz = t0.size
    nF = free.size
    span = UBt - LBt

    S1 = np.tile(t0, (nBox, 1))
    if nBox > 0 and nF > 0:
        X = _lhsdesign(nBox, nF, rng)
        S1[:, free] = LBt[free] + X * span[free]

    S2 = np.tile(t0, (nJit, 1))
    if nJit > 0 and nF > 0:
        S2[:, free] = S2[:, free] + 0.05 * rng.standard_normal((nJit, nF)) * span[free]
        S2 = np.minimum(np.maximum(S2, LBt), UBt)

    starts = np.vstack([S1, S2, t0.reshape(1, nz)])

    # unique(starts,'rows','stable')
    keep = []
    seen = set()
    for i in range(starts.shape[0]):
        key = starts[i].tobytes()
        if key not in seen:
            seen.add(key)
            keep.append(i)
    return starts[keep].reshape(-1, nz)


class _EvaluationLimit(Exception):
    pass


# fmincon option names accepted in fitopts['optimOptions'] and what they set here.
_DEFAULT_OPTIM = {
    "StepTolerance": 1e-10,
    "FunctionTolerance": 1e-10,
    "OptimalityTolerance": 1e-8,
    "FiniteDifferenceStepSize": 1e-6,
    "MaxFunctionEvaluations": 20000,
    "MaxIterations": 20000,
    # Local solver: "SLSQP" or "L-BFGS-B" (the default of the Python port of
    # QuantDiffForecast). Not an fmincon option; Python only.
    "Algorithm": "SLSQP",
}

_ALGORITHMS = ("SLSQP", "L-BFGS-B")


def _local_solve(fun, u0, nFree, optim, trace, attempt, start):
    """One bounded local minimization in the unit box (stand-in for ``fmincon``/sqp).

    Returns ``(u, g, exitflag)`` with MATLAB-like exit flags: 1 converged,
    0 ran out of iterations or evaluations, -2 failed or no usable point.
    Store native solver statuses alongside the mapped flags. A NaN status
    means that the solver never returned, for example at our evaluation cap.

    SLSQP is run in rounds. Each round minimizes the objective divided by its
    value at the start of the round, because SLSQP, unlike fmincon, is not
    invariant to the scale of the objective: from a start point where the
    objective is 1e5 times its value at the seed it stops at once. A round
    starts from the end point of the previous one and the rounds stop when the
    objective no longer decreases, which is what the step-size test of fmincon
    achieves.
    """
    algorithm = str(optim.get("Algorithm", "SLSQP")).upper()  # checked in fit_model
    counter = {"n": 0, "best_g": math.inf, "best_u": None}
    maxfev = int(optim["MaxFunctionEvaluations"])
    scale = [1.0]

    def counted(u):
        if counter["n"] >= maxfev:
            raise _EvaluationLimit()
        counter["n"] += 1
        g = fun(u)
        if g < counter["best_g"]:
            counter["best_g"] = g
            counter["best_u"] = np.array(u, dtype=float, copy=True)
        return g / scale[0]

    bounds = Bounds(np.zeros(nFree), np.ones(nFree), keep_feasible=True)
    max_rounds = 5
    iters_left = int(optim["MaxIterations"])
    options = {
        "ftol": float(optim["FunctionTolerance"]),
        "eps": float(optim["FiniteDifferenceStepSize"]),
    }
    if algorithm == "SLSQP":
        options["disp"] = False
    else:
        # Same mapping of the fmincon names as optimizer.py of QuantDiffForecast.
        options["gtol"] = float(optim["OptimalityTolerance"])
        options["maxls"] = 30

    u = np.minimum(np.maximum(np.asarray(u0, dtype=float).ravel(), 0.0), 1.0)
    round_id = 0
    exitflag = 0
    try:
        g_prev = counted(u) * scale[0]
        for round_id in range(1, max_rounds + 1):
            if not math.isfinite(g_prev) or iters_left <= 0:
                break
            scale[0] = max(1.0, abs(g_prev))
            options["maxiter"] = int(min(iters_left, 200))
            if algorithm == "SLSQP":
                res = minimize(counted, u, method="SLSQP", bounds=bounds, options=options)
            else:
                options["maxfun"] = max(1, maxfev - counter["n"])
                res = minimize(counted, u, method="L-BFGS-B", bounds=[(0.0, 1.0)] * nFree, options=options)
            iters_left -= int(getattr(res, "nit", 0))
            u_new = np.minimum(np.maximum(np.asarray(res.x, dtype=float), 0.0), 1.0)
            g_new = float(res.fun) * scale[0]
            # SLSQP 8 and L-BFGS-B 2 are failed line searches. A stalled
            # iteration limit is still a limit, even at a finite point.
            limit_status = 9 if algorithm == "SLSQP" else 1
            if not math.isfinite(_localUnbound(g_new)) or not np.isfinite(u_new).all():
                exitflag = -2
            elif res.success and res.status == 0:
                exitflag = 1
            else:
                exitflag = 0 if res.status == limit_status else -2
            trace.append((attempt, start, round_id, res.status, int(res.success), exitflag))
            improved = g_prev - g_new > 1e-8 * max(1.0, abs(g_new))
            if g_new <= g_prev:
                u = u_new
                g_prev = g_new
            if exitflag < 0 or not improved or iters_left <= 0 or round_id == max_rounds:
                if exitflag > 0:
                    # Only the endpoint has a convergence certificate. A
                    # finite-difference probe is never a converged solution.
                    return u_new, g_new, exitflag
                break
    except _EvaluationLimit:
        exitflag = 0
        trace.append((attempt, start, round_id, np.nan, 0, exitflag))

    # Preserve a finite nonconverged point solely as a diagnostic fallback.
    if counter["best_u"] is None or not math.isfinite(counter["best_g"]):
        return u, math.inf, -2
    u_best = np.minimum(np.maximum(counter["best_u"], 0.0), 1.0)
    return u_best, float(counter["best_g"]), exitflag


def _objective_tolerance(method1, reference):
    """Compare unscaled objectives. Count NLLs can omit a large additive constant."""
    if not math.isfinite(reference):
        return math.nan
    if method1 == 0:
        return 1e-4 * max(1.0, abs(reference))
    # Absolute NLL units plus a floating-point allowance for subtraction.
    return 0.01 + 100.0 * math.ulp(max(1.0, abs(reference)))


def _multistart(fqs, starts_q, nFree, optim, trace, attempt):
    """Run the local solver once per start and retain every outcome.

    Returns ``(x, fval, exitflag, runs)``. ``runs`` holds one record per start;
    the overall exit flag follows MultiStart: 1 all runs converged, 2 some
    did, 0 none converged but a run stopped at its iteration limit, -8 no
    solution.
    """
    runs = []
    for k in range(starts_q.shape[0]):
        try:
            u, g, flag = _local_solve(fqs, starts_q[k], nFree, optim, trace, attempt, k + 1)
        except (FloatingPointError, OverflowError, np.linalg.LinAlgError):
            trace.append((attempt, k + 1, 0, np.nan, 0, -2))
            u, g, flag = starts_q[k], math.inf, -2
        runs.append(Struct(X=u, Fval=g, Exitflag=flag, X0=starts_q[k]))

    if not runs:
        return None, math.inf, -10, runs

    converged = [r for r in runs if r.Exitflag > 0 and math.isfinite(_localUnbound(r.Fval))]
    if converged:
        best = min(converged, key=lambda r: r.Fval)
        flag = 1 if len(converged) == len(runs) else 2
        return best.X, best.Fval, flag, runs

    stalled = [r for r in runs if r.Exitflag == 0]
    if stalled:
        best = min(stalled, key=lambda r: r.Fval)
        return best.X, best.Fval, 0, runs

    return None, math.inf, -8, runs


_parallel_warned = False


# <============================================================================>
# <================================ fit_model =================================>
# <============================================================================>


def fit_model(data1, params0, fixI0, numstartpoints, DT, flagX, forecastingperiod, fitopts=None, method1=0, rng=None):
    """Fit one growth model to one calibration window.

    Port of ``fit_model.m``.

    Parameters
    ----------
    data1 : array, n-by-2
        Time index and incidence of the calibration window.
    params0 : sequence of 7
        Initial guess ``[r, p, a, K, I0, alpha, d]`` (see :func:`initialParams`).
    fixI0 : 0 or 1
        1 fixes the initial state to the first observation, 0 estimates it.
    numstartpoints : int
        Number of start points that cover the parameter box; the seed and up to
        three jittered copies of it are added.
    DT : float
        Time step.
    flagX : int
        Growth model (-1 EXP, 0 GGM, 1 GLM, 2 GRM, 3 LM, 4 RICH, 5 GOM).
    forecastingperiod : int
        Number of steps to forecast beyond the window (0 for a fit only).
    fitopts : dict, optional
        Every key may be omitted:

        ``logscale``      True (default): the optimizer and the random start
                          points work in log10 of r, K and alpha.
        ``useParallel``   accepted for compatibility; the local solves run
                          serially (one warning).
        ``optimOptions``  dict of optimizer overrides using the fmincon names
                          ``FunctionTolerance``, ``FiniteDifferenceStepSize``,
                          ``MaxIterations``, ``MaxFunctionEvaluations``.
        ``LB``, ``UB``    7-vectors that replace the bounds derived from
                          ``data1`` and make ``params0`` the seed as given. The
                          runners pass the bounds of the fit to the observed
                          data to every bootstrap refit. Unused coordinates
                          require equal bounds for the selected model and
                          likelihood. Custom bounds may still free I0.
        ``kBoundMode``    "latent" (default) enforces K > I0 for the logistic
                          and Richards families. "legacy" restores the 1.2.1
                          observed-total floor for reproducibility.
        ``rBounds``       ``[lower, upper]`` with 0 < lower <= upper: replaces
                          the interval of r derived from ``data1`` (any model)
                          and switches off the retry with a wider interval.
    method1 : int
        Estimation method: 0 least squares, 1 Poisson MLE, 3/4/5 negative
        binomial MLE. (MATLAB reads it from the global ``method1`` that the
        options file sets; here it is an argument.)
    rng : numpy.random.Generator, optional
        Random stream for the start points; default is the toolbox stream
        (see :func:`growthpredict.rng`).

    Returns
    -------
    FitResult
        ``(P, residual, fitcurve, forecastcurve, timevect2, initialguess, fval,
        flagg, fitDiagnostics)``, as in MATLAB. ``P = [r, p, a, K, I0, alpha, d]``.
        ``fitDiagnostics`` holds the bounds, convergence flags, the share of
        converged starts that agree with the final fit (``startAgreement``) and
        which estimated coordinates ended on a bound (``atLB``, ``atUB``).
        ``freeIndex`` is zero-based. ``solverTrace`` rows include SciPy status,
        success and the mapped flag, with one-based starts (0 for the
        rescale pass). A missing status records an interrupted local call.
        For the selected search's last attempt, convergenceRate and
        nearOptimalRate divide nConverged and nNearOptimal by nAttempted.
        startAgreement divides nNearOptimal by nConverged (NaN below two
        converged starts, 1 by convention for a fully fixed model).
        Agreement is recomputed against the final fit using absolute NLL
        differences (0.01 plus roundoff) or the existing relative SSE rule.
        startTrace records individual starts across attempts, including failed
        candidates. A confirmation solve is not another independent start.

    Notes
    -----
    Interval of r. For the models with a free exponent p (GGM, GLM, GRM) r has
    units of cases^(1-p)/time and is searched in ``[1e-4, 10*max(y)]/DT``. For
    EXP, LM and RICH (p fixed at 1) it is within a factor 20 of the slope of
    log incidence over the first 7 points. Flat or declining starts use
    ``[1e-3, 10]/DT``. An active rate bound triggers one wider search
    (``fitDiagnostics.rBoundsWidened``). A materially better unconfirmed
    point in this search invalidates the boundary fit. Gompertz: a factor 10 either side of
    the guesses of :func:`initialParams`, per unit of time.
    """
    global _parallel_warned

    rng = get_rng(rng)
    flag1 = flagX

    if method1 is None:
        raise GrowthPredictError(
            "GrowthPredict:fit_model:NoMethod",
            "method1 is empty. It is set inside the options (options_fit / options_forecast).",
        )

    if np.iscomplexobj(data1):
        raise GrowthPredictError("GrowthPredict:fit_model:InvalidData", "Time and incidence must be real.")
    data1 = np.asarray(data1, dtype=float)
    if data1.ndim != 2 or data1.shape[1] < 2:
        raise GrowthPredictError(
            "GrowthPredict:fit_model:InvalidData", "data1 must have two columns: time index and incidence."
        )
    if np.any(~np.isfinite(data1)):
        raise GrowthPredictError(
            "GrowthPredict:fit_model:InvalidData", "fit_model received non-finite data (NaN/Inf)."
        )

    params0 = np.asarray(params0, dtype=float).ravel()
    fitopts = dict(fitopts) if isinstance(fitopts, dict) else None

    validate_time_grid(data1)
    if not isinstance(DT, (int, float, np.integer, np.floating)) or not np.isfinite(DT) or DT <= 0:
        raise GrowthPredictError("GrowthPredict:fit_model:DT", "DT must be finite and positive.")
    timevect = data1[:, 0] * DT
    # Use elapsed time even in autonomous models. Integrator step selection
    # and estimation of the starting slope must not depend on calendar labels.
    elapsed = (data1[:, 0] - data1[0, 0]) * DT

    I0 = data1[0, 1]  # initial condition

    z = np.array(params0[:7], dtype=float, copy=True)
    z[4] = I0

    if method1 == 0 or method1 == 1:
        LBe = [0, 0]
        UBe = [0, 0]
    elif method1 == 3 or method1 == 4:
        # Same interval of alpha as fit_model of QuantDiffForecast (v1.2.0; was
        # [1e-8, 1e3] for method 3 and [1e-8, 1e5] for method 4).
        LBe = [1e-8, 1]
        UBe = [1e4, 1]
    elif method1 == 5:
        # alpha as above; d in [0.6, 5] as in QuantDiffForecast (was [0.6, 1e3],
        # searched on the linear scale, so almost every box-wide start had d in
        # the hundreds).
        LBe = [1e-8, 0.6]
        UBe = [1e4, 5]
    else:
        raise GrowthPredictError(
            "GrowthPredict:fit_model:UnsupportedMethod",
            "method1 = %g is not supported; use 0, 1, 3, 4 or 5." % method1,
        )

    w = min(7, data1.shape[0])  # early window

    r0 = params0[0]
    rlb, rub = 1e-3 / DT, 10.0 / DT
    if w >= 2:
        log_y = np.log(np.maximum(data1[:w, 1], 0.5))
        t = elapsed[:w] - np.mean(elapsed[:w])
        slope = np.dot(t, log_y - np.mean(log_y)) / np.dot(t, t)
        # Test the dimensionless change across the early window. A tiny
        # positive slope on an effectively flat start cannot set rate bounds.
        tol = np.sqrt(np.finfo(float).eps) * max(1., np.max(np.abs(log_y)))
        if slope * elapsed[w - 1] > tol:
            r0 = slope
            rlb, rub = r0 / 20, r0 * 20

    # Models with a free growth exponent p (GGM, GLM, GRM): r has units of
    # cases^(1-p)/time, so an interval taken from the slope of log incidence
    # (units 1/time) is only meaningful for p = 1. The interval is taken from the
    # scale of the data instead; r0 above is kept as the seed.
    if flag1 in (0, 1, 2):
        ymax = max(np.max(data1[:, 1]), 1)
        rlb = 1e-4 / DT
        rub = 10 * ymax / DT

    k_mode = (fitopts or {}).get("kBoundMode", "latent")
    if not isinstance(k_mode, str) or k_mode not in ("latent", "legacy"):
        raise GrowthPredictError("GrowthPredict:fit_model:KMode",
                                 "kBoundMode must be 'latent' or 'legacy'.")
    saturated = flag1 in (1, 2, 3, 4)
    latent = saturated and k_mode == "latent"
    Cobs = np.sum(np.abs(data1[:, 1]))
    # Noisy cumulative observations can exceed the asymptotic mean. Apply
    # the structural constraint after resolving any caller-supplied box.
    Klb = 0.0 if latent else max(20, Cobs)
    Kub = min(1e3 * max(1, Cobs), 1e9) if latent else max(Klb, min(1e3 * Cobs, 1e9))

    if fixI0 == 1:
        I0lb = I0ub = I0
    else:
        y1 = data1[0, 1]
        I0lb = max(1, 0.2 * y1)
        I0ub = 5 * max(1, y1)
        if saturated and not latent:
            I0ub = min(I0ub, Klb)
        I0lb = min(I0lb, I0ub)  # preserve I0lb <= I0ub

    if flag1 == -1:  # EXP
        LB = [rlb, 1, 1, 0, I0lb] + LBe
        UB = [rub, 1, 1, 0, I0ub] + UBe
    elif flag1 == 0:  # GGM
        LB = [rlb, 0.01, 1, 0, I0lb] + LBe
        UB = [rub, 1, 1, 0, I0ub] + UBe
    elif flag1 == 1:  # GLM
        LB = [rlb, 0.01, 1, Klb, I0lb] + LBe
        UB = [rub, 1, 1, Kub, I0ub] + UBe
    elif flag1 == 2:  # GRM
        LB = [rlb, 0.01, 0, Klb, I0lb] + LBe
        UB = [rub, 1, 10, Kub, I0ub] + UBe
    elif flag1 == 3:  # Logistic: the exponent a is not part of the model, keep it fixed at 1
        LB = [rlb, 1, 1, Klb, I0lb] + LBe
        UB = [rub, 1, 1, Kub, I0ub] + UBe
    elif flag1 == 4:  # Richards
        LB = [rlb, 1, 0, Klb, I0lb] + LBe
        UB = [rub, 1, 10, Kub, I0ub] + UBe
    elif flag1 == 5:  # Gompertz: r and a are rates, so the bounds are per unit of time
        LB = [max(1e-4, params0[0] / 10) / DT, 1, max(1e-6, params0[2] / 10) / DT, 1, I0lb] + LBe
        UB = [params0[0] * 10 / DT, 1, params0[2] * 10 / DT, 1, I0ub] + UBe
    else:
        raise GrowthPredictError(
            "GrowthPredict:fit_model:UnknownModel",
            "flag1 = %g is not a supported growth model (-1 to 5)." % flag1,
        )

    LB = np.array(LB, dtype=float)
    UB = np.array(UB, dtype=float)

    # Caller-supplied interval for r (fitopts['rBounds']): replaces the interval derived
    # above, for every model, and switches off the retry with a wider interval.
    rBoundsUser = fitopts is not None and fitopts.get("rBounds") is not None and np.size(fitopts["rBounds"]) > 0
    if rBoundsUser:
        try:
            rb = np.asarray(fitopts["rBounds"], dtype=float).ravel()
        except (TypeError, ValueError):
            rb = np.array([])
        if rb.size != 2 or not np.all(np.isfinite(rb)) or rb[0] <= 0 or rb[0] > rb[1]:
            raise GrowthPredictError(
                "GrowthPredict:fit_model:rBounds",
                "fitopts.rBounds must be [lower upper] with 0 < lower <= upper.",
            )
        LB[0] = rb[0]
        UB[0] = rb[1]

    if flag1 != 5:
        z[0] = min(max(r0, LB[0]), UB[0])  # informed r guess
    else:
        z[[0, 2]] = params0[[0, 2]] / DT  # Gompertz guesses of initialParams are per observation step

    # Caller-supplied box (bootstrap refits): use it as is and keep params0 as the seed.
    boundsSupplied = (
        fitopts is not None
        and fitopts.get("LB") is not None
        and fitopts.get("UB") is not None
        and np.size(fitopts["LB"]) > 0
        and np.size(fitopts["UB"]) > 0
    )
    if boundsSupplied:
        if np.size(fitopts["LB"]) != z.size or np.size(fitopts["UB"]) != z.size:
            raise GrowthPredictError(
                "GrowthPredict:fit_model:SuppliedBounds",
                "fitopts.LB and fitopts.UB must have %d entries [r p a K I0 alpha d]." % z.size,
            )
        LB = np.asarray(fitopts["LB"], dtype=float).ravel().copy()
        UB = np.asarray(fitopts["UB"], dtype=float).ravel().copy()
        z = np.array(params0[:7], dtype=float, copy=True)

    nz = z.size

    if LB.size != nz or UB.size != nz:
        raise GrowthPredictError(
            "GrowthPredict:fit_model:Length",
            "Length mismatch: numel(z)=%d, numel(LB)=%d, numel(UB)=%d." % (nz, LB.size, UB.size),
        )
    if np.any(LB > UB) or not np.all(np.isfinite(LB)) or not np.all(np.isfinite(UB)):
        raise GrowthPredictError(
            "GrowthPredict:fit_model:Bounds",
            "The parameter bounds must be finite with LB <= UB (check the data and the initial guesses).",
        )

    if boundsSupplied:
        # Only parameters in the equation or likelihood may be optimized.
        # I0 may be freed by custom bounds even when fixI0 is set.
        active = {
            "r": True,
            "p": flag1 in (0, 1, 2),
            "a": flag1 in (2, 4, 5),
            "K": saturated,
            "I0": True,
            "alpha": method1 in (3, 4, 5),
            "d": method1 == 5,
        }
        unused = [name for i, (name, used) in enumerate(active.items()) if not used and UB[i] > LB[i]]
        if unused:
            raise GrowthPredictError(
                "GrowthPredict:fit_model:InactiveBounds",
                f"Set LB = UB for unused parameters {', '.join(unused)} "
                f"(flag1 = {flag1}, method1 = {method1}).",
            )

    # LB/UB and exported estimates remain in physical units. The numerical
    # gap depends on the common I0 box, never on a bootstrap sample's total.
    gap = 0.0
    joint = False
    if latent:
        gap = 1e-6 * max(1., LB[4])
        LB[3] = max(LB[3], LB[4] + gap)
        UB[4] = min(UB[4], UB[3] - gap)
        if (LB[4] < 0 or LB[3] > UB[3] or UB[4] < LB[4]
                or (not boundsSupplied and LB[3] >= UB[3])):
            raise GrowthPredictError("GrowthPredict:fit_model:KBounds",
                                     "Infeasible bounds: require 0 <= I0 < K. Check the upper limit on K.")
        joint = UB[3] > LB[3] and UB[4] > LB[4] and UB[4] + gap > LB[3]

    z0 = np.minimum(np.maximum(z, LB), UB)  # clamp everything into bounds
    mid = (LB + UB) / 2
    nanmask = np.isnan(z0)
    z0[nanmask] = mid[nanmask]
    if joint:
        z0[3] = min(UB[3], max(z0[3], z0[4] + gap))

    ydata = data1[:, 1].copy()

    # <============================================================================>
    # <================= Optimizer coordinates: free parameters, unit box =========>
    # <============================================================================>

    def _flag(name, default):
        if fitopts is not None and fitopts.get(name) is not None:
            return bool(fitopts[name])
        return default

    useLog = _flag("logscale", True)
    useParallel = _flag("useParallel", False)

    if useParallel and not _parallel_warned:
        _parallel_warned = True
        warn(
            "GrowthPredict:fit_model:Parallel",
            "Parallel local solves are not available in the Python port; running the multi-start serially.",
        )

    free = np.flatnonzero(UB > LB)
    nFree = free.size

    tf = np.zeros(nz, dtype=bool)  # coordinates searched in log10
    if useLog:
        logCandidates = np.array([0, 3, 5])  # r, K, alpha
        tf[logCandidates] = (UB[logCandidates] > LB[logCandidates]) & (LB[logCandidates] > 0)

    LBt = _localToT(LB, tf)
    UBt = _localToT(UB, tf)
    # For overlapping K and I0 ranges, use a unit coordinate spanning
    # the feasible gap K-I0 at this particular I0. Apply log scaling once.
    if joint:
        LBt[3], UBt[3] = 0., 1.

    def gap_limits(initial):
        low = np.maximum(gap, LB[3] - initial)
        high = np.maximum(low, UB[3] - initial)
        if tf[3]:
            return np.log10(low), np.log10(high)
        return low, high

    def encode(Z):
        T = _localToT(Z, tf)
        if joint:
            initial = Z[..., 4]
            low, high = gap_limits(initial)
            value = np.maximum(gap, Z[..., 3] - initial)
            if tf[3]:
                value = np.log10(value)
            T[..., 3] = np.clip((value - low) / np.where(high > low, high - low, 1.), 0., 1.)
        return T

    def decode(T):
        if not joint:
            return _localFromT(T, tf)
        # K is the sole coupled coordinate. Restore it before evaluating
        # the model or returning starts and estimates to the caller.
        initial = T[..., 4]
        low, high = gap_limits(initial)
        value = low + T[..., 3] * (high - low)
        Z = _localFromT(T, tf)
        width = 10.**value if tf[3] else value
        Z[..., 3] = np.clip(initial + width, LB[3], UB[3])
        return Z

    spanT = UBt - LBt
    z0T = encode(z0)

    def toQ(Z):
        """Rows of Z (original units) -> rows of u (unit box, free coordinates only)."""
        T = encode(np.atleast_2d(Z))
        U = (T[:, free] - LBt[free]) / spanT[free]
        return np.minimum(np.maximum(U, 0.0), 1.0)

    def fromQ(U):
        """A point u (unit box, free coordinates) -> z (original units, full vector).

        Fixed coordinates are taken from the seed z0.
        """
        U = np.minimum(np.maximum(np.asarray(U, dtype=float).ravel(), 0.0), 1.0)
        T = z0T.copy()
        T[free] = LBt[free] + U * spanT[free]
        return decode(T)

    # Objective in original units.
    condition_on_first = bool(fixI0 == 1 and LB[4] == UB[4] == I0)

    validate_count_observations(ydata, method1, condition_on_first)

    def f(Z):
        return growthObjective(Z, elapsed, ydata, flag1, method1, condition_on_first=condition_on_first)

    def fq(U):
        return f(fromQ(U))

    f0 = f(z0)
    if math.isfinite(f0) and abs(f0) >= 1:
        fscale = abs(f0)
    else:
        fscale = 1.0

    def fqs(U, _scale=None):
        return _localBound(fq(U) / (fscale if _scale is None else _scale))  # what the optimizer minimizes

    optim = dict(_DEFAULT_OPTIM)
    if fitopts is not None and isinstance(fitopts.get("optimOptions"), dict):
        optim.update(fitopts["optimOptions"])
    if str(optim.get("Algorithm", "SLSQP")).upper() not in _ALGORITHMS:
        raise GrowthPredictError(
            "GrowthPredict:fit_model:Algorithm",
            "optimOptions['Algorithm'] must be 'SLSQP' or 'L-BFGS-B' (got %r)." % (optim.get("Algorithm"),),
        )

    # <============================================================================>
    # <============================ Start points ==================================>
    # <============================================================================>

    nStarts = max(0, int(math.floor(numstartpoints)))
    nJit = min(3, nStarts)

    def makeStarts():
        return decode(_localMakeStarts(nStarts, nJit, LBt, UBt, z0T, free, rng))

    starts = makeStarts()
    initialguess = starts

    maxAttempts = 3  # Initial attempt plus at most two retries.
    attempt = 0
    flagg = -math.inf
    fval = math.inf
    P = z0.copy()
    bestP = z0.copy() if math.isfinite(f0) else None
    bestFval = f0 if bestP is not None else math.inf
    inferior_attempts = 0
    solver_trace = []
    start_trace = []
    final_eval = None
    fvs = np.empty(0)
    exitflags = np.empty(0, dtype=int)
    rescale = Struct(run=False, scaleBefore=fscale, scaleAfter=fscale, exitflag=math.nan, improved=False,
                     objective=math.nan, endpoint=np.full(7, np.nan))

    if nFree == 0:
        # No optimization or independent starts for an entirely fixed curve.
        fval, flagg = f0, 1
    elif int(optim["MaxIterations"]) <= 0 or int(optim["MaxFunctionEvaluations"]) <= 0:
        flagg = 0
    else:
        while attempt < maxAttempts:
            attempt += 1
            if attempt > 1:
                starts = makeStarts()
                if bestP is not None:
                    starts[-1] = bestP
                initialguess = np.vstack([initialguess, starts])

            rescale = Struct(run=False, scaleBefore=fscale, scaleAfter=fscale, exitflag=math.nan,
                             improved=False, objective=math.nan, endpoint=np.full(7, np.nan))
            Pq, fvalq, flagg, allmins = _multistart(fqs, toQ(starts), nFree, optim, solver_trace, attempt)
            fvs = np.array([_localUnbound(r.Fval) for r in allmins]) * fscale
            exitflags = np.array([r.Exitflag for r in allmins], dtype=int)
            # A failed solve can identify the next starting point. Its exit
            # flag is kept intact, and it can never certify a fit.
            for k, (r, value) in enumerate(zip(allmins, fvs), 1):
                candidate = fromQ(r.X)
                start_trace.append((attempt, k, r.Exitflag, value, *candidate))
                if math.isfinite(value) and value < bestFval:
                    bestP, bestFval = candidate, float(value)

            fval = _localUnbound(fvalq) * fscale if Pq is not None else math.inf
            if flagg <= 0 or not math.isfinite(fval):
                flagg = min(flagg, 0)
                continue
            P = fromQ(Pq)
            if fval - bestFval > _objective_tolerance(method1, bestFval):
                inferior_attempts += 1
                flagg = 0
                continue

            # Confirm the solution if the objective scale has changed by
            # more than a factor of 100. Do not change the next retry's scale.
            scale_new = max(abs(fval), 1.0)
            if scale_new < 1e-2 * fscale or scale_new > 1e2 * fscale:
                rescale.run = True
                rescale.scaleAfter = scale_new
                try:
                    qc, fc2, flc = _local_solve(
                        lambda U: fqs(U, scale_new), toQ(P)[0], nFree, optim, solver_trace, attempt, 0
                    )
                    fc2 = _localUnbound(fc2) * scale_new
                    rescale.exitflag = flc
                    rescale.objective = fc2
                    if math.isfinite(fc2):
                        rescale.endpoint = fromQ(qc)
                    if math.isfinite(fc2) and fc2 < bestFval:
                        bestP, bestFval = rescale.endpoint, fc2
                    if flc > 0 and math.isfinite(fc2) and fc2 < fval:
                        P, fval = rescale.endpoint, fc2
                        rescale.improved = True
                except (FloatingPointError, OverflowError, np.linalg.LinAlgError):
                    solver_trace.append((attempt, 0, 0, np.nan, 0, -2))

            # Recheck in original units, including a potentially better
            # unsuccessful confirmation. Never accept an unconfirmed improvement.
            evaluation = growthObjective(P, elapsed, ydata, flag1, method1, full_output=True,
                                         condition_on_first=condition_on_first)
            checked = evaluation[0]
            if not math.isfinite(checked) or checked - bestFval > _objective_tolerance(method1, bestFval):
                inferior_attempts += 1
                flagg = 0
                continue
            final_eval = evaluation
            break

    if flagg > 0 and not math.isfinite(fval):
        flagg = 0

    if flagg <= 0:
        if bestP is not None:
            warn(
                "GrowthPredict:fit_model:MultiStart",
                "The multi-start did not converge cleanly after %d attempts; returning the best finite point for diagnostics (fval = %g)."
                % (attempt, bestFval),
            )
            P, fval = bestP, bestFval
        else:
            raise GrowthPredictError(
                "GrowthPredict:fit_model:MaxAttemptsReached",
                "Fit failed after %d attempts (last exit flag: %g): no start point gave a valid objective value. "
                "Common causes: a first data point equal to zero with fixI0 = 1, or data the model cannot follow."
                % (attempt, flagg),
            )

    optimizerFval = fval
    if final_eval is None:
        final_eval = growthObjective(P, elapsed, ydata, flag1, method1, full_output=True,
                                     condition_on_first=condition_on_first)
    fval, fitcurve, _ = final_eval
    # Only the final batch contributes to the rates. Previous batches are
    # kept in startTrace. A polish may move the optimum away from every start.
    ok = (exitflags > 0) & np.isfinite(fvs)
    n_attempted = int(fvs.size)
    n_converged = int(ok.sum())
    tol = _objective_tolerance(method1, fval)
    n_near = int(np.count_nonzero(np.abs(fvs[ok] - fval) <= tol)) if flagg > 0 else 0
    startAgreement = math.nan
    if flagg > 0 and nFree == 0:
        startAgreement = 1.0
    elif flagg > 0 and n_converged >= 2:
        startAgreement = n_near / n_converged

    residual = fitcurve - ydata

    tolB = 1e-3
    atLB = np.zeros(nz, dtype=bool)
    atUB = np.zeros(nz, dtype=bool)
    atLB[free] = P[free] <= LB[free] + tolB * np.abs(LB[free])
    atUB[free] = P[free] >= UB[free] - tolB * np.abs(UB[free])

    effectiveLB = LB.copy()
    if latent:
        effectiveLB[3] = max(LB[3], P[4] + gap)
        if UB[3] > LB[3]:
            atLB[3] = P[3] <= effectiveLB[3] * (1. + tolB)

    # Escape from a binding data-derived interval for r. The interval [r0/20, 20*r0]
    # comes from the slope of log incidence over the first 7 points; with small early
    # counts that slope can be far too small and the interval then excludes the
    # growth rate the rest of the window supports. When the fit lands on that bound,
    # refit once from the current solution with r allowed in [1e-3, 10]/DT and keep the
    # result if it is better. The widened bounds are returned in fitDiagnostics, so
    # bootstrap refits use them too.
    if (
        not boundsSupplied
        and not rBoundsUser
        and flag1 != 5
        and (atLB[0] or atUB[0])
        and (LB[0] > 1e-3 / DT or UB[0] < 10 / DT)
    ):

        wideopts = dict(fitopts) if fitopts is not None else {}
        wLB = LB.copy()
        wUB = UB.copy()
        wLB[0] = min(LB[0], 1e-3 / DT)
        wUB[0] = max(UB[0], 10 / DT)
        wideopts["LB"] = wLB
        wideopts["UB"] = wUB

        res2 = fit_model(
            data1, P, fixI0, numstartpoints, DT, flagX, forecastingperiod, wideopts, method1=method1, rng=rng
        )

        # A materially better but unconfirmed endpoint in the expanded
        # box also invalidates the original boundary fit.
        unconfirmed = (res2.flagg <= 0 and math.isfinite(res2.fval)
                       and fval - res2.fval > _objective_tolerance(method1, res2.fval))
        if (res2.flagg > 0 and (flagg <= 0 or res2.fval < fval)) or unconfirmed:
            warn(
                "GrowthPredict:fit_model:RBoundsWidened",
                "The fit ended on the data-derived bound of r (%g in [%g, %g]); refitted with r in [%g, %g]: "
                "r = %g, objective %g -> %g, exit flag %g."
                % (P[0], LB[0], UB[0], wLB[0], wUB[0], res2.P[0], fval, res2.fval, res2.flagg),
            )
            diag2 = res2.fitDiagnostics
            diag2.rBoundsWidened = True
            return FitResult(
                res2.P,
                res2.residual,
                res2.fitcurve,
                res2.forecastcurve,
                res2.timevect2,
                np.vstack([initialguess, res2.initialguess]),
                res2.fval,
                res2.flagg,
                diag2,
            )

    fitDiagnostics = Struct(
        LB=LB,
        UB=UB,
        kBoundMode=k_mode,
        effectiveLB=effectiveLB,
        kGap=gap,
        freeIndex=free,
        nFree=int(nFree),
        conditionOnFirst=condition_on_first,
        logscaleMask=tf,
        seed=z0,
        objectiveAtSeed=f0,
        objectiveScale=rescale.scaleAfter,
        optimizerObjective=optimizerFval,
        finalObjective=fval,
        exitflag=flagg,
        attempts=attempt,
        inferiorAttempts=inferior_attempts,
        solverAlgorithm=str(optim["Algorithm"]).upper() if nFree else "fixed",
        solverTraceColumns="attempt,start,round,status,success,exitflag",
        solverTrace=np.asarray(solver_trace, dtype=float).reshape(-1, 6),
        startAgreement=startAgreement,
        convergenceRate=n_converged / n_attempted if n_attempted else math.nan,
        nearOptimalRate=n_near / n_attempted if n_attempted and flagg > 0 else math.nan,
        nAttempted=n_attempted,
        nConverged=n_converged,
        nNearOptimal=n_near,
        agreementTolerance=tol,
        startObjectives=fvs,
        startExitflags=exitflags,
        startTraceColumns="attempt,start,exitflag,objective,r,p,a,K,I0,alpha,d",
        startTrace=np.asarray(start_trace, dtype=float).reshape(-1, 11),
        numberOfStarts=int(starts.shape[0]),
        rescalePass=rescale,
        atLB=atLB,
        atUB=atUB,
        boundTolerance=tolB,
        boundsSupplied=bool(boundsSupplied),
        rBoundsWidened=False,
    )

    if forecastingperiod < 1:

        forecastcurve = fitcurve.copy()
        timevect2 = timevect.copy()

    else:

        steps = np.arange(1, forecastingperiod + 1)
        timevect2 = np.r_[timevect, (data1[-1, 0] + steps) * DT]
        forecastcurve = growthIncidenceCurve(P, np.r_[elapsed, elapsed[-1] + steps * DT], flag1)

    return FitResult(P, residual, fitcurve, forecastcurve, timevect2, initialguess, fval, flagg, fitDiagnostics)
