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
