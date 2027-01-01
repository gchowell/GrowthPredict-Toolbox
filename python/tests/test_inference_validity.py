"""v1.2.7. Statistical safeguards must survive rolling, export and plotting."""

import csv
import json
from contextlib import nullcontext

import numpy as np
import pytest
from scipy.io import loadmat

import growthpredict as gp
from growthpredict import runners
from growthpredict import growthInferenceValidity


# Sparse fixtures and three refits deliberately exercise these routine fit warnings.
# Keep every statistical validity warning visible to the assertions below.
pytestmark = pytest.mark.filterwarnings(
    "ignore:GrowthPredict.(EstimateOutsideCI|BoundLimited|BestFitOnBound|FirstPointZero):growthpredict.GrowthPredictWarning"
)


# With width 8 and fixed initial conditions only the middle window is empty
# after conditioning. Its next two outcomes are 20 and 3.
ROLLING = [5, 4] + [0] * 7 + [20, 3, 1]


def _options(**kwargs):
    settings = dict(cadfilename1="example", caddisease="Example", flag1=gp.EXP,
                    B=3, numstartpoints=2)
    settings.update(kwargs)
    return gp.Options(**settings)


def _run(tmp_path, y, opts, box=None, *, last=1, fit=False, verbose=False):
    np.savetxt(tmp_path / "example.txt", np.c_[np.arange(len(y)), y])
    kwargs = dict(input_dir=tmp_path, output_dir=tmp_path, plot=False, verbose=verbose, rng=1)
    if fit:
        return gp.Run_Fit_GrowthModels(1, last, 8, opts, box, **kwargs)
    return gp.Run_Forecasting_GrowthModels(1, last, 8, 2, opts, box,
                                            return_scores=True, **kwargs)


def _window(tmp_path, i=1):
    path = next(tmp_path.glob(f"runs/*/Forecast-growthModel-*-tstart-{i}-tend-*.mat"))
    return loadmat(path, simplify_cells=True)


def _status(tmp_path):
    folder = next((tmp_path / "runs").iterdir())
    assert json.loads((folder / "run.json").read_text())["complete"]
    archived = folder / "inference-status.csv"
    assert archived.read_bytes() == (tmp_path / "inference-status.csv").read_bytes()
    with archived.open(newline="") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize("flag", [gp.GRM, gp.RICH, gp.GLM])
def test_canada_window_rejected_before_solver(tmp_path, monkeypatch, flag):
    opts = _options(cadfilename1="weekly-Mpox-cases-Canada-05-31-2023", flag1=flag)
    source = gp.example_input_dir()
    data, _ = gp.load_timeseries(opts.cadfilename1, input_dir=source)
    np.testing.assert_array_equal(data[34:46, 1], [1] + [0] * 11)
    np.testing.assert_array_equal(data[46:50, 1], [18, 0, 2, 0])

    def unexpected_fit(*args, **kwargs):
        pytest.fail("An all-zero response after conditioning reached the optimizer")

    monkeypatch.setattr(runners, "fit_model", unexpected_fit)
    with pytest.warns(gp.GrowthPredictWarning, match="Window 35: NO_POSITIVE_INCIDENCE"):
        aicc, curves, scores, summary = gp.Run_Forecasting_GrowthModels(
            35, 35, 12, 4, opts, input_dir=source, output_dir=tmp_path,
            return_scores=True, plot=False, verbose=False)
    row, = _status(tmp_path)
    assert row["status"] == "NO_POSITIVE_INCIDENCE"
    assert int(row["time"]) == 35 and int(row["nInformative"]) == 11
    assert int(row["nPositive"]) == 0
    for key in ("fitEligible", "aiccEligible", "bootstrapEligible", "forecastEligible"):
        assert int(row[key]) == 0
    w = _window(tmp_path, 35)
    assert not w["inferenceEligible"] and w["inferenceStatus"] == row["status"]
    assert w["inferenceDiagnostics"]["allZeroWindow"]
    assert aicc.shape == (1, 5) and np.isnan(aicc[0, 1])
    assert curves.shape == (16, opts.B) and np.isnan(curves).all()
    base = scores[scores[:, 1] == 0]
    np.testing.assert_array_equal(base[:, 9], [18, 0, 2, 0])
    assert np.isnan(scores[scores[:, 1] == 1, 3:]).all()
    np.testing.assert_array_equal(summary[:, 2], [1] * 4 + [0] * 4)


@pytest.mark.parametrize("fit", [True, False])
def test_all_zero_raw_series_and_all_skipped_plots(tmp_path, fit):
    opts = _options()
    with pytest.warns(gp.GrowthPredictWarning, match="NO_POSITIVE_INCIDENCE"):
        aicc, curves, *_ = _run(tmp_path, [0] * 11, opts, last=2, fit=fit)
    assert np.isnan(aicc[:, 1]).all() and np.isnan(curves).all()
    assert [r["status"] for r in _status(tmp_path)] == ["NO_POSITIVE_INCIDENCE"] * 2
    np.testing.assert_array_equal(_window(tmp_path)["data"][:, 1], np.zeros(11))
    args = (1, 2, 8, opts) if fit else (1, 2, 8, 2, opts)
    plot = gp.plotFit_GrowthModels if fit else gp.plotForecast_GrowthModels
    plot_rt = gp.plotFit_ReproductionNumber if fit else gp.plotForecast_ReproductionNumber
    kw = dict(input_dir=tmp_path, output_dir=tmp_path, verbose=False)
    doubling, _, plotted = plot(*args, **kw)
    assert np.isnan(doubling).all()
    assert plotted.shape == curves.shape and np.isnan(plotted).all()
    rt, _, _ = plot_rt(*args, gp.options_Rt, **kw)
    assert rt.shape == (2, 5) and np.isnan(rt[:, 1:]).all()


def test_mixed_rolling_keeps_origins_and_excludes_missing_scores(tmp_path):
    opts = _options()
    with pytest.warns(gp.GrowthPredictWarning, match="Window 2: NO_POSITIVE_INCIDENCE"):
        aicc, curves, scores, summary = _run(tmp_path, ROLLING, opts, {"rBounds": [.001, 1.]}, last=3)
    np.testing.assert_array_equal(aicc[:, 0], [1, 2, 3])
    np.testing.assert_array_equal(np.isfinite(aicc[:, 1]), [True, False, True])
    assert [r["status"] for r in _status(tmp_path)] == ["OK", "NO_POSITIVE_INCIDENCE", "OK"]
    assert np.isfinite(curves).all()
    np.testing.assert_allclose(curves, _window(tmp_path, 3)["forecast_model1"])
    counts = np.genfromtxt(next(tmp_path.glob("MCSES-rollingwindow-*.csv")), delimiter=",", names=True)
    np.testing.assert_array_equal(counts["M_bootstrap"], [3, 0, 3])
    np.testing.assert_array_equal(counts["B2_resamples"], [500, 0, 500])
    assert scores.shape == (12, 12)
    model = scores[scores[:, 1] == 1]
    assert np.isnan(model[model[:, 0] == 2, 3:]).all()
    baseline = scores[(scores[:, 0] == 2) & (scores[:, 1] == 0)]
    np.testing.assert_array_equal(baseline[:, 9], [20, 3])
    np.testing.assert_array_equal(summary[:, 2], [3, 3, 2, 2])
    np.testing.assert_allclose(summary[2:, 3], (model[:2, 3] + model[-2:, 3]) / 2)
    kwargs = dict(input_dir=tmp_path, output_dir=tmp_path, verbose=False)
    _, _, last = gp.plotForecast_GrowthModels(1, 3, 8, 2, opts, **kwargs)
    np.testing.assert_allclose(last, curves)
    path = next(tmp_path.glob("Forecast-flag1-*-tstart-2-*.csv"))
    table = np.genfromtxt(path, delimiter=",", names=True)
    np.testing.assert_array_equal(table["time"], np.arange(1, 11))
    np.testing.assert_array_equal(table["data"], ROLLING[1:11])
    for key in ("point_forecast", "predictive_median", "LB", "UB"):
        assert np.isnan(table[key]).all()


def test_first_skip_and_missing_future_data_preserve_target_times(tmp_path):
    opts = _options()
    with pytest.warns(gp.GrowthPredictWarning, match="Window 1: NO_POSITIVE_INCIDENCE"):
        aicc, curves, scores, _ = _run(tmp_path, ROLLING[1:10], opts, {"rBounds": [.001, 1.]}, last=2)
    assert np.isnan(aicc[0, 1]) and np.isfinite(aicc[1, 1]) and np.isfinite(curves).all()
    baseline = scores[(scores[:, 0] == 1) & (scores[:, 1] == 0)]
    np.testing.assert_allclose(baseline[:, 9], [20, np.nan])
    assert np.isnan(scores[scores[:, 0] == 2, 9]).all()
    gp.plotForecast_GrowthModels(1, 2, 8, 2, opts, input_dir=tmp_path, output_dir=tmp_path, verbose=False)
    path = next(tmp_path.glob("Forecast-flag1-*-tstart-1-*.csv"))
    table = np.genfromtxt(path, delimiter=",", names=True)
    np.testing.assert_array_equal(table["time"], np.arange(10))
    np.testing.assert_allclose(table["data"][-2:], [20, np.nan])
    assert np.isnan(table["point_forecast"]).all()


def test_trailing_skip_does_not_reuse_previous_window(tmp_path, capsys):
    opts = _options()
    with pytest.warns(gp.GrowthPredictWarning, match="Window 2: NO_POSITIVE_INCIDENCE"):
        _, curves, scores, summary = _run(tmp_path, ROLLING, opts, {"rBounds": [.001, 1.]}, last=2, verbose=True)
    text = capsys.readouterr().out
    assert "Step WIS means use paired windows" in text
    np.testing.assert_array_equal(summary[:, 2], [2, 2, 1, 1])
    for h in (1, 2):
        first = (scores[:, 0] == 1) & (scores[:, 2] == h)
        b, = scores[first & (scores[:, 1] == 0), 11]
        m, = scores[first & (scores[:, 1] == 1), 11]
        assert summary[h + 1, 11] == pytest.approx(m / b)
        assert summary[h - 1, 10] == pytest.approx(scores[(scores[:, 1] == 0) & (scores[:, 2] == h), 11].mean())
        assert f"{h:7d} {1:7d} {m:12.6g} {b:12.6g} {m/b:14.2f}" in text
    assert _window(tmp_path)["inferenceEligible"]
    assert not _window(tmp_path, 2)["inferenceEligible"]
    assert curves.shape == (10, opts.B) and np.isnan(curves).all()
    _, _, last = gp.plotForecast_GrowthModels(
        1, 2, 8, 2, opts, input_dir=tmp_path, output_dir=tmp_path, verbose=False)
    assert last.shape == curves.shape and np.isnan(last).all()


@pytest.mark.parametrize("upper,expected", [(4, "NO_POSITIVE_INCIDENCE"), (5, "OK")])
def test_effective_conditioning_with_custom_bounds(tmp_path, upper, expected):
    # With a free I0, the first count supplies information even if fixI0=1.
    box = dict(LB=[.1, 1, 1, 0, 4 if upper == 4 else 1, 0, 0],
               UB=[.1, 1, 1, 0, upper, 0, 0])
    with pytest.warns(gp.GrowthPredictWarning, match="NO_POSITIVE_INCIDENCE") if upper == 4 else nullcontext():
        _run(tmp_path, [4] + [0] * 7, _options(fixI0=1), box, fit=True)
    diag = _window(tmp_path)["inferenceDiagnostics"]
    assert diag["status"] == expected
    assert diag["nPositive"] == int(upper == 5)
    assert diag["nInformative"] == (7 if upper == 4 else 8)


@pytest.mark.parametrize("flag", [gp.GRM, gp.RICH])
def test_zero_shape_even_when_sse_positive(tmp_path, flag):
    z = [.1, 1, 0, 100, 3, 0, 0]
    with pytest.warns(gp.GrowthPredictWarning, match="DEGENERATE_SHAPE"):
        aicc, curves, *_ = _run(tmp_path, [3] * 8, _options(flag1=flag), dict(LB=z, UB=z))
    assert np.isnan(aicc[0, 1]) and np.isnan(curves).all()
    diag = _window(tmp_path)["inferenceDiagnostics"]
    assert diag["status"] == "DEGENERATE_SHAPE" and not diag["zeroResidualVariance"]
    assert not diag["aiccEligible"] and not diag["bootstrapEligible"]


def test_near_zero_shape_warns_without_exclusion(tmp_path):
    z = [.2, 1, 1e-10, 100, 3, 0, 0]
    with pytest.warns(gp.GrowthPredictWarning, match="NearZeroShape"):
        _run(tmp_path, [3] * 8, _options(flag1=gp.GRM), dict(LB=z, UB=z))
    diag = _window(tmp_path)["inferenceDiagnostics"]
    assert diag["nearZeroShape"] and not diag["degenerateShape"]
    assert diag["aiccEligible"] and diag["bootstrapEligible"]
    # Shape zero is meaningful in Gompertz, and signed least squares permits revisions.
    z[2] = 0
    other = growthInferenceValidity([3, -1, 0, 0], True, gp.GOM, 0, 0, z, 1)
    assert not other.allZeroWindow and not other.degenerateShape and other.fitEligible


@pytest.mark.parametrize("dist", [0, 1])
def test_exact_positive_curve_with_gaussian_or_count_noise(tmp_path, dist):
    z = [.2, 1, 1, 0, 3, 0, 0]
    y = gp.growthIncidenceCurve(z, np.arange(8), gp.EXP)
    with pytest.warns(gp.GrowthPredictWarning) as notes:
        aicc, curves, *_ = _run(tmp_path, y, _options(dist1=dist), dict(LB=z, UB=z))
    identifiers = {item.message.identifier for item in notes}
    assert "GrowthPredict:DegenerateAICc" in identifiers
    assert ("GrowthPredict:InferenceUnavailable" in identifiers) == (dist == 0)
    diag = _window(tmp_path)["inferenceDiagnostics"]
    assert diag["status"] == "ZERO_RESIDUAL_VARIANCE"
    assert np.isnan(aicc[0, 1]) and not diag["aiccEligible"]
    assert bool(diag["bootstrapEligible"]) == (dist == 1)
    if dist == 0:
        assert np.isnan(curves).all()
    else:
        assert np.isfinite(curves).all()


def test_zero_sse_and_zero_count_nll_have_different_meanings():
    with pytest.warns(gp.GrowthPredictWarning, match="DegenerateAICc"):
        aicc, part1, _, k, n = gp.getAICc(0, 0, gp.EXP, 1, 0, 8)
    assert np.isnan(aicc) and np.isnan(part1) and (k, n) == (2, 7)
    for sse in [1e-24, np.nextafter(0., 1.)]:
        assert np.isfinite(gp.getAICc(0, 0, gp.EXP, 1, sse, 8)[0])
    assert np.isfinite(gp.getAICc(1, 1, gp.EXP, 1, 0, 8)[0])
    count = growthInferenceValidity([2] * 8, True, gp.EXP, 1, 1, fval=0)
    assert count.aiccEligible and count.bootstrapEligible
    # LS with count draws still reports Gaussian AICc, but uses a different bootstrap.
    for dist in (1, 2):
        ls = growthInferenceValidity([2] * 8, True, gp.EXP, 0, dist, fval=0)
        assert not ls.aiccEligible and ls.bootstrapEligible


@pytest.mark.parametrize("replicates", [1, 3])
def test_identical_simulations_with_sparse_poisson_draws(tmp_path, replicates):
    # A tiny fixed rate gives repeated all-zero increments for the specified seed.
    z = [1e-5, 1, 1, 0, 10, 0, 0]
    opts = _options(method1=1, B=replicates)
    with pytest.warns(gp.GrowthPredictWarning, match="IDENTICAL_BOOTSTRAP") if replicates > 1 else nullcontext():
        aicc, curves, *_ = _run(tmp_path, [10] + [1] * 7, opts, dict(LB=z, UB=z))
    diag = _window(tmp_path)["inferenceDiagnostics"]
    assert diag["nUniqueBootstrap"] == 1 and np.isfinite(aicc[0, 1])
    assert bool(diag["identicalBootstrap"]) == (replicates > 1)
    if replicates > 1:
        assert diag["status"] == "IDENTICAL_BOOTSTRAP" and np.isnan(curves).all()
    else:
        assert diag["status"] == "OK" and np.isfinite(curves).all()


def test_positive_constant_incidence_and_fixed_parameters_are_allowed(tmp_path):
    z = [.1, 1, 1, 0, 3, 0, 0]
    aicc, curves = _run(tmp_path, [3] * 8, _options(), dict(LB=z, UB=z), fit=True)
    diag = _window(tmp_path)["inferenceDiagnostics"]
    assert diag["status"] == "OK" and diag["nUniqueBootstrap"] == 3
    # Identical fitted curves are distinct from identical simulated datasets.
    assert np.all(curves == curves[:, :1]) and np.isfinite(aicc[0, 1])
