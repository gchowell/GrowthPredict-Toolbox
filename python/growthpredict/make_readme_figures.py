"""Build the README figures from verified U.S. mpox runs."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from . import runio
from .errors import GrowthPredictError
from .titles import fitParameterTitles
from .utils import load_timeseries, rng

_DEFAULT_IMAGE_DIR = Path(__file__).resolve().parents[1] / "docs" / "images"


def _archive(output_dir, input_dir, opts, seed):
    """Keep the plotted trajectories and score summary in the same archive."""
    from . import __version__

    data, name = load_timeseries(opts.cadfilename1, input_dir)
    mode = "forecast" if opts.forecastingperiod else "fit"
    folder, _, _ = runio.select_run(output_dir, mode, opts, data, name, opts.tstart1,
                                    opts.tend1, opts.windowsize1, opts.forecastingperiod)
    info = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    expected = json.loads(json.dumps(np.random.MT19937(seed).state, default=runio._json_value))
    with (folder / "inference-status.csv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if (info["rng_state"] != expected or info["input_sha256"] != runio._digest(data)
            or info["version"] != __version__ or info["baselineWindow"] != 1
            or info["fitopts"] != {"logscale": True, "useParallel": False}
            or len(rows) != opts.tend1 - opts.tstart1 + 1
            or any(int(r["forecastEligible"]) != 1 for r in rows)):
        raise GrowthPredictError("GrowthPredict:RunMismatch", "Rerun the README examples with the requested seed.")
    return folder


def _lead_figure(folder):
    """Compare lead-specific errors on the same six complete origins."""
    import matplotlib.pyplot as plt

    paths = list(folder.glob("performance-forecasting-summary-*.csv"))
    if len(paths) != 1:
        raise ValueError("Expected one forecast summary in the rolling archive.")
    with paths[0].open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 8 or not all(int(r["windows"]) == 6 for r in rows):
        raise ValueError("Expected four fully scored horizons for both models.")
    scores = {(int(r["model"]), int(r["horizon"])): r for r in rows}
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.3))
    fig.subplots_adjust(left=.075, right=.967, bottom=.22, top=.72, wspace=.23)
    ink, blue, rust = "#162e45", "#007a78", "#b24d26"
    fig.text(.044, .905, "U.S. mpox forecasts by lead time", size=21, color=ink, weight="bold")
    fig.text(.045, .837, "Six overlapping 20-week windows     /     Lower scores are better",
             size=12, color="#495f72")
    x = np.arange(1, 5)
    for ax, key, title in zip(axes, ["WIS at this step", "MAE at this step"],
                              ["Weighted interval score", "Mean absolute error (cases)"]):
        for m, color, label, style in [(1, blue, "Generalized logistic", "o-"),
                                         (0, rust, "Last weekly count", "s--")]:
            y = [float(scores[m, h][key]) for h in x]
            if not np.isfinite(y).all():
                raise ValueError("Missing lead-specific score.")
            ax.plot(x, y, style, color=color, lw=2.5, ms=7, label=label, zorder=3)
            for h, value in zip(x, y):
                other = float(scores[1 - m, h][key])
                offset = 9 if value > other or (value == other and m == 0) else -18
                ax.annotate(f"{value:.1f}", (h, value), xytext=(0, offset),
                            textcoords="offset points", ha="center", color=color, fontsize=10)
        ax.set_title(title, loc="left", color=ink, weight="bold", fontsize=13, pad=11)
        ax.set_xlim(.7, 4.3)
        ax.set_ylim(0, max(330, 1.15 * ax.get_ylim()[1]))
        ax.set_xticks(x)
        ax.set_xlabel("Weeks ahead", fontsize=11, color=ink, labelpad=5)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors="#435b70", labelsize=10)
        ax.grid(axis="y", color="#d9e3e8", lw=.8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower left",
               bbox_to_anchor=(.034, .012), ncol=2, frameon=False,
               fontsize=11, labelcolor=ink, handlelength=3)
    fig.text(.967, .046, "GrowthPredict   /   Python", color="#586f81", size=10, ha="right")
    return fig


def make_readme_figures(rerun=True, image_dir=None, *, input_dir="./input", output_dir="./output", seed=1):
    """Write seven PNGs. Use rerun=False with complete runs made with the same seed."""
    import matplotlib.pyplot as plt
    from .options import options_fit, options_forecast, options_forecast_mpoxCDC
    from .plotting import plotFit_GrowthModels, plotFit_ReproductionNumber, plotForecast_GrowthModels
    from .rt import options_Rt
    from .runners import Run_Fit_GrowthModels, Run_Forecasting_GrowthModels

    dest = _DEFAULT_IMAGE_DIR if image_dir is None else Path(image_dir)
    dest.mkdir(parents=True, exist_ok=True)
    presets = [options_forecast(), options_fit(), options_forecast_mpoxCDC()]
    folders = []
    for opts in presets:
        if rerun:
            rng(seed)
            runner = Run_Forecasting_GrowthModels if opts.forecastingperiod else Run_Fit_GrowthModels
            runner(options_pass=opts, input_dir=input_dir, output_dir=output_dir, plot=False, verbose=False)
        folders.append(_archive(output_dir, input_dir, opts, seed))

    with TemporaryDirectory(dir=dest) as tmp:
        written = []

        def export(num, name, size):
            if num not in plt.get_fignums():
                raise GrowthPredictError("make_readme_figures:Missing", "Missing figure for " + name)
            fig = plt.figure(num)
            fig.set_size_inches(*size)
            if num == 201:
                for ax in fig.axes:
                    ax.set_xticks([1, 2, 3, 4])
                    ax.set_xlabel("Weeks ahead")
                    if "Coverage" in ax.get_ylabel():
                        ax.set_ylabel("95% interval coverage (%)", fontsize=13)
                        ax.set_ylim(0, 100)
                        ax.set_yticks([0, 25, 50, 75, 100])
                        for line in ax.lines:
                            line.set_clip_on(False)
            fitParameterTitles(fig)
            fig.savefig(Path(tmp) / name, dpi=150, facecolor="white")
            written.append(str(dest / name))

        common = dict(input_dir=input_dir, verbose=False)
        plt.close("all")
        plotForecast_GrowthModels(options_pass=presets[0], output_dir=folders[0], **common)
        export(101, "forecast.png", (12, 6.6))
        export(201, "forecastPerformance.png", (8, 6))
        plt.close("all")
        plotFit_GrowthModels(options_pass=presets[1], output_dir=folders[1], **common)
        export(102, "fit.png", (12, 6.6))
        plt.close("all")
        plotFit_ReproductionNumber(1, 1, 20, presets[1], options_Rt, output_dir=folders[1], **common)
        export(501, "Rt.png", (9, 7))
        plt.close("all")
        plotForecast_GrowthModels(options_pass=presets[2], output_dir=folders[2], **common)
        export(400, "rollingForecasts.png", (12, 6.6))
        export(300, "rollingParameters.png", (12, 6.6))
        plt.close("all")
        export(_lead_figure(folders[2]).number, "leadScores.png", (12, 5.3))
        plt.close("all")
        for target in written:
            (Path(tmp) / Path(target).name).replace(target)
    return written
