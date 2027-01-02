"""Keep lead-specific scores, cumulative scores and saved runs distinct."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest

import growthpredict as gp
from growthpredict import runio
from growthpredict.make_readme_figures import _archive, _lead_figure


def test_lead_panels_use_the_individual_step(tmp_path):
    path = tmp_path / "performance-forecasting-summary-test.csv"
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["model", "horizon", "windows", "WIS", "MAE", "WIS at this step", "MAE at this step"])
        for model in [1, 0]:
            for lead in [4, 1, 3, 2]:
                writer.writerow([model, lead, 6, 77, 88, 10 * model + lead, 100 * model + lead])
    fig = _lead_figure(tmp_path)
    for k, multiple in enumerate([10, 100]):
        for j, model in enumerate([1, 0]):
            np.testing.assert_equal(fig.axes[k].lines[j].get_ydata(), np.arange(1, 5) + model * multiple)
    plt.close(fig)
    path.write_text(path.read_text().replace("1,4,6,", "1,4,5,"))
    with pytest.raises(ValueError, match="fully scored"):
        _lead_figure(tmp_path)


def test_replay_rejects_another_seed_or_withheld_window(tmp_path):
    opts = gp.options_forecast()
    data, name = gp.load_timeseries(opts.cadfilename1)
    folder = runio.begin_run(tmp_path, "forecast", opts, data, name, 1, 1, 20, 4,
                             {"logscale": True, "useParallel": False}, 1, gp.rng(1))
    runio.finish_run(folder, verbose=False)
    manifest = Path(folder)
    status = manifest / "inference-status.csv"
    status.write_text("time,forecastEligible\n1,1\n")
    assert _archive(tmp_path, "./input", opts, 1) == manifest
    with pytest.raises(gp.GrowthPredictError, match="Rerun"):
        _archive(tmp_path, "./input", opts, 2)
    status.write_text("time,forecastEligible\n1,0\n")
    with pytest.raises(gp.GrowthPredictError, match="Rerun"):
        _archive(tmp_path, "./input", opts, 1)
