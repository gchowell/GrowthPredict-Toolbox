"""Regression checks for the reliability of automatic rate bounds and solver flags."""
import numpy as np
import pytest
from scipy.optimize import OptimizeResult

import growthpredict as gp
from growthpredict import fitting

FLAT = np.array([10.] * 7 + [12, 17, 21, 26, 31, 40, 47, 59])


def fit(y=FLAT, flag=gp.LM, offset=0, method=0, opts=None, starts=3):
    data = np.column_stack((offset + np.arange(y.size), y))
    return gp.fit_model(data, gp.initialParams(y, flag), 1, starts, 1, flag, 3, opts,
                        method1=method, rng=1)


@pytest.mark.parametrize("flag", [gp.EXP, gp.LM, gp.RICH])
def test_flat_opening_is_translation_invariant(flag):
    a = fit(flag=flag)
    b = fit(flag=flag, offset=3)
    assert a.flagg > 0 and b.flagg > 0
    np.testing.assert_allclose([a.fitDiagnostics.LB[0], a.fitDiagnostics.UB[0]], [.001, 10])
    np.testing.assert_array_equal(b.timevect2, a.timevect2 + 3)
    np.testing.assert_allclose(a.P, b.P, rtol=1e-10)
    np.testing.assert_allclose(a.forecastcurve, b.forecastcurve, rtol=1e-10)
    if flag == gp.LM:
        # Independent logistic solution and least-squares minimum.
        assert a.fval == pytest.approx(140.867524, abs=.02)
        np.testing.assert_allclose(a.forecastcurve[-3:], [67.35142, 76.87454, 85.47674], atol=.05)


def test_roundoff_growth_at_large_calendar_offset():
    y = FLAT.copy()
    y[6] += 1e-12
    d = fit(y, offset=1_000_000).fitDiagnostics
    np.testing.assert_allclose([d.LB[0], d.UB[0]], [.001, 10])


@pytest.mark.parametrize("algo,status", [("SLSQP", 8), ("SLSQP", 9),
                                         ("L-BFGS-B", 1), ("L-BFGS-B", 2)])
def test_stalled_solver_never_promoted(monkeypatch, algo, status):
    def failed(fun, x, **kwargs):
        return OptimizeResult(x=x, fun=fun(x), nit=1, status=status, success=False)

    monkeypatch.setattr(fitting, "minimize", failed)
    with pytest.warns(gp.GrowthPredictWarning, match="MultiStart"):
        f = fit(opts={"optimOptions": {"Algorithm": algo}}, starts=1)
    assert f.flagg <= 0 and np.isfinite(f.fval)
    d = f.fitDiagnostics
    assert d.attempts == 3 and np.isnan(d.startAgreement)
    assert d.solverAlgorithm == algo
    assert np.all(d.solverTrace[:, 3] == status)
    assert not d.solverTrace[:, 4].any()
    assert np.all(d.solverTrace[:, 5] <= 0)


def test_inferior_converged_plateau_is_rejected(monkeypatch, mpox):
    def plateau(fun, x, **kwargs):
        point = np.zeros_like(x)
        return OptimizeResult(x=point, fun=fun(point), nit=1, status=0, success=True)

    monkeypatch.setattr(fitting, "minimize", plateau)
    with pytest.warns(gp.GrowthPredictWarning, match="MultiStart"):
        f = fit(mpox[:20, 1], gp.GLM, starts=1)
    assert f.flagg <= 0
    assert f.fitDiagnostics.inferiorAttempts == 3
    assert np.all(f.fitDiagnostics.solverTrace[:, 4] == 1)  # native status retained
    assert f.fval <= f.fitDiagnostics.objectiveAtSeed + 1e-6


@pytest.mark.parametrize("budget", [{"MaxIterations": 0}, {"MaxFunctionEvaluations": 2}])
def test_low_budget_returns_only_diagnostic_point(budget):
    with pytest.warns(gp.GrowthPredictWarning, match="MultiStart"):
        f = fit(opts={"optimOptions": budget}, starts=1)
    assert f.flagg <= 0 and np.isfinite(f.fval)
    assert not f.fitDiagnostics.rescalePass.run
    assert np.all(f.fitDiagnostics.solverTrace[:, 5] <= 0)


def test_count_support_respects_effective_conditioning():
    y = FLAT.copy()
    y[0] = .01
    box = dict(LB=[.1, 1, 1, 1000, .01, 0, 0], UB=[.1, 1, 1, 1000, .01, 0, 0])
    assert fit(y, method=1, opts=box).fitDiagnostics.conditionOnFirst
    box["UB"][4] = 2
    with pytest.raises(gp.GrowthPredictError, match="row 1"):
        fit(y, method=1, opts=box)


def test_direct_fit_validates_time_before_optimization():
    t = np.arange(FLAT.size)
    t[5:] += 1
    with pytest.raises(gp.GrowthPredictError, match="TimeGrid"):
        gp.fit_model(np.c_[t, FLAT], gp.initialParams(FLAT, gp.LM), 1, 1, 1, gp.LM, 3)


@pytest.mark.parametrize("method", [0, 1, 3, 4, 5])
def test_objective_tolerance_units(method):
    for reference in (0., 0.24, 172., -689669.894, 2.**43):
        scale = max(1., abs(reference))
        expected = 1e-4 * scale if method == 0 else .01 + 100 * abs(np.spacing(scale))
        assert fitting._objective_tolerance(method, reference) == pytest.approx(expected, rel=1e-14)


def _scripted_fit(monkeypatch, method, offset, attempts, *, polish=None):
    """Script local endpoints, retaining the real scaling, selection, retries and final evaluation."""
    # A single free rate in [.5, 1.5] gives u = r - .5. The seed is at u=.5.
    # A steep slope makes the initial objective large enough to trigger polishing.
    slope = 10000. if polish is not None else 1.
    lower = [.5, 1, 1, 0, FLAT[0], 1, 1]
    upper = [1.5, *lower[1:]]
    calls = []

    def objective(z, t, y, flag, method1, full_output=False, **kwargs):
        value = offset + slope * (z[0] - .5)
        return (value, y.copy(), np.cumsum(y)) if full_output else value

    def solve(fun, u0, nFree, optim, trace, attempt, start):
        assert nFree == 1
        delta, flag = polish if start == 0 else attempts[attempt-1][start-1]
        u = np.array([delta / slope])
        calls.append((attempt, start, float(u0[0])))
        trace.append((attempt, start, 1, {1: 0, 0: 9, -2: 8}[flag], int(flag > 0), flag))
        return u, fun(u), flag

    monkeypatch.setattr(fitting, "growthObjective", objective)
    monkeypatch.setattr(fitting, "_local_solve", solve)
    f = fit(flag=gp.EXP, method=method, starts=1, opts=dict(LB=lower, UB=upper, logscale=False))
    return f, calls


@pytest.mark.parametrize("method", [1, 3, 4, 5])
@pytest.mark.parametrize("offset", [20., -689670.])
def test_count_endpoint_agreement_survives_likelihood_offset(monkeypatch, method, offset):
    f, _ = _scripted_fit(monkeypatch, method, offset, [[(.1, 1), (.105, 1), (.13, 1)]])
    d = f.fitDiagnostics
    assert f.flagg > 0 and d.attempts == 1
    assert (d.nAttempted, d.nConverged, d.nNearOptimal) == (3, 3, 2)
    np.testing.assert_allclose(d.startObjectives, offset + np.array([.1, .105, .13]), rtol=0, atol=1e-8)
    np.testing.assert_array_equal(d.startExitflags, [1, 1, 1])
    assert d.agreementTolerance == pytest.approx(.01 + 100 * np.spacing(abs(f.fval)), rel=1e-13)
    assert d.convergenceRate == 1
    assert d.nearOptimalRate == d.startAgreement == pytest.approx(2/3)


@pytest.mark.parametrize("method", [1, 3, 4, 5])
@pytest.mark.parametrize("offset", [20., -689670.])
def test_inferior_count_solution_retries_best_failed_endpoint(monkeypatch, method, offset):
    # A failed point is promising enough to seek confirmation but cannot win by itself.
    first = [(.10, 0), (.13, 1), (.14, 1)]
    second = [(.13, 1), (.101, -2), (.10, 1)]
    f, calls = _scripted_fit(monkeypatch, method, offset, [first, second])
    d = f.fitDiagnostics
    assert f.flagg > 0 and d.inferiorAttempts == 1 and d.attempts == 2
    assert calls[-1] == pytest.approx((2, 3, .10))  # Last retry seed is the earlier best point.
    assert f.P[0] == pytest.approx(.60)
    np.testing.assert_array_equal(d.solverTrace[:, 0], [1, 1, 1, 2, 2, 2])
    np.testing.assert_array_equal(d.solverTrace[:, -1], [0, 1, 1, 1, -2, 1])
    assert d.startTraceColumns.split(",")[:5] == ["attempt", "start", "exitflag", "objective", "r"]
    deltas = np.array([.10, .13, .14, .13, .101, .10])
    np.testing.assert_array_equal(d.startTrace[:, :3], d.solverTrace[:, [0, 1, 5]])
    np.testing.assert_allclose(d.startTrace[:, 3], offset + deltas, rtol=0, atol=1e-8)
    np.testing.assert_allclose(d.startTrace[:, 4], .5 + deltas, rtol=0, atol=1e-12)
    # Counts and endpoint vectors describe only the last attempt. The failed
    # endpoint at +.001 does not count as a near-optimal converged solution.
    np.testing.assert_array_equal(d.startExitflags, [1, -2, 1])
    np.testing.assert_allclose(d.startObjectives, offset + np.array([.13, .101, .10]), rtol=0, atol=1e-8)
    assert (d.nAttempted, d.nConverged, d.nNearOptimal) == (3, 2, 1)
    assert d.convergenceRate == pytest.approx(2/3)
    assert d.nearOptimalRate == pytest.approx(1/3)
    assert d.startAgreement == pytest.approx(.5)


def test_repeated_inferior_solutions_do_not_imply_agreement(monkeypatch):
    with pytest.warns(gp.GrowthPredictWarning, match="MultiStart"):
        f, _ = _scripted_fit(monkeypatch, 4, -689670., [[(.10, 0), (.13, 1), (.13, 1)]] * 3)
    d = f.fitDiagnostics
    assert f.flagg <= 0 and d.inferiorAttempts == d.attempts == 3
    assert (d.nAttempted, d.nConverged, d.nNearOptimal) == (3, 2, 0)
    assert d.convergenceRate == pytest.approx(2/3)
    assert np.isnan(d.startAgreement) and np.isnan(d.nearOptimalRate)
    np.testing.assert_array_equal(d.startExitflags, [0, 1, 1])


def test_one_converged_start_does_not_establish_agreement(monkeypatch):
    f, _ = _scripted_fit(monkeypatch, 4, -689670., [[(.10, 1), (.11, 0), (.12, -2)]])
    d = f.fitDiagnostics
    assert f.flagg > 0 and np.isnan(d.startAgreement)
    assert (d.nAttempted, d.nConverged, d.nNearOptimal) == (3, 1, 1)
    assert d.nearOptimalRate == d.convergenceRate == pytest.approx(1/3)


def test_agreement_is_recomputed_against_polished_objective(monkeypatch):
    # All three agree with the original endpoint, only one agrees after polishing.
    f, _ = _scripted_fit(monkeypatch, 1, 1., [[(.027, 1), (.033, 1), (.034, 1)]], polish=(.020, 1))
    d = f.fitDiagnostics
    assert d.rescalePass.improved and f.fval == pytest.approx(1.020)
    np.testing.assert_allclose(d.startObjectives, [1.027, 1.033, 1.034], rtol=0, atol=1e-9)
    assert (d.nAttempted, d.nConverged, d.nNearOptimal) == (3, 3, 1)
    assert d.startAgreement == d.nearOptimalRate == pytest.approx(1/3)


def test_failed_polish_requires_confirmation_on_retry(monkeypatch):
    first = [(.05, 1), (.055, 1), (.052, 1)]
    second = [(.05, 1), (.053, 1), (.015, 1)]
    f, calls = _scripted_fit(monkeypatch, 1, 1., [first, second], polish=(.015, 0))
    d = f.fitDiagnostics
    assert f.flagg > 0 and d.attempts == 2 and d.inferiorAttempts == 1
    assert calls[6] == pytest.approx((2, 3, .015 / 10000.))
    assert f.fval == pytest.approx(1.015) and not d.rescalePass.improved
    assert d.startTrace.shape == (6, 11)  # Neither polish is an independent start.
    assert (d.nAttempted, d.nConverged, d.nNearOptimal) == (3, 3, 1)


def test_fixed_and_skipped_fits_do_not_count_phantom_starts():
    fixed = fit(flag=gp.EXP, opts={"rBounds": [.1, .1]})
    with pytest.warns(gp.GrowthPredictWarning, match="MultiStart"):
        skipped = fit(opts={"optimOptions": {"MaxIterations": 0}})
    assert fixed.flagg > 0 and fixed.fitDiagnostics.startAgreement == 1
    assert skipped.flagg <= 0 and np.isnan(skipped.fitDiagnostics.startAgreement)
    for d in (fixed.fitDiagnostics, skipped.fitDiagnostics):
        assert (d.nAttempted, d.nConverged, d.nNearOptimal) == (0, 0, 0)
        assert np.isnan(d.convergenceRate) and np.isnan(d.nearOptimalRate)
        assert np.size(d.startObjectives) == np.size(d.startExitflags) == 0
        assert d.startTrace.shape == (0, 11)


def test_nyc_nb2_agreement_uses_absolute_likelihood_differences():
    # Solver versions can find different endpoints. Assess the ones actually returned.
    from scipy.special import gammaln
    from scipy.stats import nbinom

    x = gp.load_timeseries("curve-covid-nyc-cases")[0][21:41]
    f = gp.fit_model(x, gp.initialParams(x[:, 1], gp.LM), 1, 10, 1, gp.LM, 4, method1=4, rng=1)
    d = f.fitDiagnostics
    assert f.flagg > 0 and d.nAttempted >= 10
    alpha = f.P[5]
    prob = 1 / (1 + alpha * f.fitcurve[1:])
    full_nll = -nbinom.logpmf(x[1:, 1], 1 / alpha, prob).sum()
    assert f.fval + gammaln(x[1:, 1] + 1).sum() == pytest.approx(full_nll, abs=1e-5)
    tol = .01 + 100 * np.spacing(abs(f.fval))
    values = np.asarray(d.startObjectives)
    good = (np.asarray(d.startExitflags) > 0) & np.isfinite(values)
    assert values.size == d.nAttempted and good.sum() == d.nConverged
    assert f.fval <= np.min(values[np.isfinite(values)]) + tol
    assert d.nNearOptimal == np.count_nonzero(good & (np.abs(values - f.fval) <= tol))
    if d.nConverged >= 2:
        assert d.startAgreement == pytest.approx(d.nNearOptimal / d.nConverged)
    else:
        assert np.isnan(d.startAgreement)


@pytest.mark.parametrize("slope, rejected", [(1., True), (.0001, False)])
def test_wider_search_cannot_hide_better_failed_point(monkeypatch, slope, rejected):
    # Early growth sets an upper bound below 10. In the wider search an
    # endpoint at 10 has a smaller NLL but no convergence certificate.
    y = np.arange(10., 25.)
    calls = []

    def objective(z, t, y, flag, method1, full_output=False, **kwargs):
        value = -689670. - slope * z[0]
        return (value, y.copy(), np.cumsum(y)) if full_output else value

    def solve(fun, u0, nFree, optim, trace, attempt, start):
        flag = 1 if not calls else 0
        calls.append(flag)
        u = np.ones_like(u0)
        return u, fun(u), flag

    monkeypatch.setattr(fitting, "growthObjective", objective)
    monkeypatch.setattr(fitting, "_local_solve", solve)
    with pytest.warns(gp.GrowthPredictWarning) as caught:
        f = fit(y, flag=gp.EXP, method=1, starts=0)
    assert any("MultiStart" in str(w.message) for w in caught)
    assert calls == [1, 0, 0, 0]
    assert (f.flagg <= 0) == rejected
    assert f.fitDiagnostics.rBoundsWidened == rejected
    if rejected:
        assert f.P[0] == pytest.approx(10.)
        assert f.fitDiagnostics.nConverged == 0
        assert np.isnan(f.fitDiagnostics.startAgreement)
