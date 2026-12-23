"""Run provenance, exact replay and generation-interval safety checks."""
import json
from pathlib import Path
import shutil

import numpy as np
import pytest

import growthpredict as gp
from growthpredict import runio
from growthpredict.utils import load_timeseries


def test_replay_and_input_matching(tmp_path):
    opts = gp.options_fit().replace(B=5, numstartpoints=1)
    data, name = load_timeseries(opts.cadfilename1)
    source = tmp_path / name
    np.savetxt(source, data)

    def reserve(first):
        path = runio.begin_run(tmp_path, "fit", opts, data, name, first, 2, 10, 0,
                               {"kBoundMode": "latent"}, 1, np.random.default_rng(123))
        return Path(path)

    def select(folder=tmp_path, first=1, observations=data):
        return runio.select_run(folder, "fit", opts, observations, name, first, 2, 10, 0)[0]

    original = reserve(1)
    with pytest.raises(gp.GrowthPredictError, match="incomplete"):
        select(original)
    runio.finish_run(original, False)
    other = reserve(2)
    runio.finish_run(other, False)
    assert select() == original
    assert select(first=2) == other
    with pytest.raises(gp.GrowthPredictError, match="RunMismatch"):
        select(other)
    replay = reserve(1)
    assert select() == original  # incomplete run is invisible
    runio.finish_run(replay, False)
    assert select() == replay and select(original) == original
    meta = json.loads((replay / "run.json").read_text())
    assert meta["complete"] and meta["rng_state"]["bit_generator"] == "PCG64"
    assert meta["fitopts"]["kBoundMode"] == "latent"
    future = data.copy()
    future[-1, 1] += 50
    assert select(observations=future) == replay
    future[0, 1] += 1
    with pytest.raises(gp.GrowthPredictError, match="InputMismatch"):
        select(observations=future)


def test_overlapping_runs_and_foreign_mat(tmp_path):
    opts = gp.options_forecast().replace(B=3, numstartpoints=1, flag1=gp.EXP)
    args = dict(output_dir=tmp_path, plot=False, verbose=False, return_scores=True)
    _, curves, _, _ = gp.Run_Forecasting_GrowthModels(1, 2, 10, 3, opts, rng=321, **args)
    original = next((tmp_path / "runs").iterdir())
    results = {p: p.read_bytes() for p in original.glob("performance*.csv")}
    assert results
    _, curves2, _, _ = gp.Run_Forecasting_GrowthModels(2, 2, 10, 3, opts, rng=246, **args)
    assert not np.array_equal(curves, curves2)
    _, _, reproduced = gp.plotForecast_GrowthModels(1, 2, 10, 3, opts, output_dir=tmp_path, verbose=False)
    np.testing.assert_array_equal(reproduced, curves)
    assert all(path.read_bytes() == content for path, content in results.items())
    other = next(d for d in (tmp_path / "runs").iterdir() if d != original)
    foreign = next(other.glob("Forecast-growthModel-*.mat"))
    shutil.copyfile(foreign, original / foreign.name)
    with pytest.raises(gp.GrowthPredictError, match="RunMismatch"):
        gp.plotForecast_GrowthModels(1, 2, 10, 3, opts, output_dir=original, verbose=False)


def test_generation_intervals_are_isolated(tmp_path):
    opts = gp.options_fit().replace(B=3, numstartpoints=1, flag1=gp.EXP)
    w = (1, 1, 10, opts)
    kw = dict(output_dir=tmp_path, verbose=False)
    gp.Run_Fit_GrowthModels(*w, rng=42, plot=False, **kw)
    a = gp.plotFit_ReproductionNumber(*w, gp.options_Rt_mpox, **kw)[0]
    with pytest.raises(gp.GrowthPredictError, match="GenerationInterval"):
        gp.plotRt(*w, gp.options_Rt_cholera, **kw)
    b = gp.plotFit_ReproductionNumber(*w, gp.options_Rt_cholera, **kw)[0]
    assert not np.isclose(a[0, 1], b[0, 1])
    for preset, expected in [(gp.options_Rt_mpox, a), (gp.options_Rt_cholera, b)]:
        actual = gp.plotRt(*w, preset, **kw)[0]
        np.testing.assert_allclose(actual, expected[:, :4], rtol=1e-11)
    assert len(list(tmp_path.glob("runs/*/generation_intervals/*/Rts-*.csv"))) == 2
