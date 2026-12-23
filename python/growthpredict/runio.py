"""Isolate one runner invocation and its derived figures from every other run.

Only completed run directories are inputs to the plotters. The files copied
to the top level are conveniences for older scripts, never authoritative.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import time

import numpy as np
from scipy.io import loadmat

from .errors import GrowthPredictError, warn


def _json_value(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError("Unsupported value in run manifest: %s" % type(value).__name__)


def _write_json(path, value):
    # Commit the manifest in one rename so a reader never sees half a file.
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, encoding="utf-8") as f:
        json.dump(value, f, default=_json_value, indent=2, sort_keys=True)
    os.replace(f.name, path)


def _digest(data):
    return hashlib.sha256(np.ascontiguousarray(data, dtype="<f8").tobytes()).hexdigest()


def _settings(mode, opts, name, first, last, width, horizon):
    # These inputs are available to BOTH runner and plotter. Bounds and initial
    # RNG state are recorded separately for replays of the same windows.
    return dict(mode=mode, cadfilename1=name, caddisease=opts.caddisease,
                datatype=opts.datatype, flag1=opts.flag1, fixI0=opts.fixI0,
                method1=opts.method1, dist1=opts.dist1, tstart1=first, tend1=last,
                windowsize1=width, forecastingperiod=horizon, M=int(opts.B),
                numstartpoints=opts.numstartpoints, model_name1=opts.model_name1,
                getperformance=bool(opts.getperformance) if mode == "forecast" else True,
                options_baseline_window=opts.baselineWindow)


def begin_run(root, mode, opts, data, name, first, last, width, horizon, fitopts, baseline, rng):
    """Reserve a fresh directory without consuming the modeling random stream."""
    from . import __version__
    root = Path(root)
    if (root / "run.json").exists():
        raise GrowthPredictError("GrowthPredict:RunFolder", "Choose an output root outside a saved run.")
    runs = root / "runs"
    runs.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix=time.strftime("run_%Y%m%d_%H%M%S_"), dir=runs))
    manifest = dict(run_id=folder.name, version=__version__, complete=False,
                    settings=_settings(mode, opts, name, first, last, width, horizon),
                    input_sha256=_digest(data), calibration_sha256=_digest(data[:last+width-1]),
                    fitopts=fitopts, baselineWindow=baseline, rng_state=rng.bit_generator.state)
    _write_json(folder / "run.json", manifest)
    return str(folder)


def _publish(folder, root, patterns):
    """Replace each flat compatibility copy atomically, never link it to the archive."""
    if root is None or folder == root:
        return
    for pattern in patterns:
        for src in folder.glob(pattern):
            with tempfile.NamedTemporaryFile(dir=root, delete=False) as tmp:
                with src.open("rb") as fh:
                    shutil.copyfileobj(fh, tmp)
            os.replace(tmp.name, root / src.name)


def finish_run(folder, verbose):
    """Mark complete only once all windows and summaries have been saved."""
    folder = Path(folder)
    path = folder / "run.json"
    info = json.loads(path.read_text(encoding="utf-8"))
    info.update(complete=True, finished_ns=time.time_ns())
    _write_json(path, info)
    _publish(folder, folder.parent.parent, ("*.mat", "*.csv"))
    if verbose:
        print("Saved run in", folder)


def select_run(root, mode, opts, data, name, first, last, width, horizon):
    """Use a specified run or the latest completed run matching these options."""
    root = Path(root)
    settings = _settings(mode, opts, name, first, last, width, horizon)
    explicit = (root / "run.json").is_file()
    manifests = [root / "run.json"] if explicit else (root / "runs").glob("*/run.json")
    found = []
    for path in manifests:
        info = json.loads(path.read_text(encoding="utf-8"))
        if info.get("complete") and info.get("settings") == settings and info.get("run_id") == path.parent.name:
            found.append((info["finished_ns"], path.parent, info))
    if not found:
        if explicit:
            raise GrowthPredictError("GrowthPredict:RunMismatch", "Run incomplete or options do not match.")
        if (root / "runs").is_dir() or root.parent.name == "runs":
            raise FileNotFoundError("Run the matching runner first. No completed run matches the requested settings.")
        return root, None, None  # pre-v1.2.4. Validate saved metadata at each read.
    _, folder, info = max(found)
    if info["calibration_sha256"] != _digest(data[:last+width-1]):
        raise GrowthPredictError("GrowthPredict:InputMismatch",
                                 "Calibration data changed. Run the model again or restore the original input.")
    return folder, info["run_id"], None if explicit else root


def check_windows(setup):
    """Check every MAT header before creating any derived file or figure."""
    end = setup.tend1 + setup.windowsize1 - 1
    expected = dict(tstart1=setup.tstart1, tend1=setup.tend1,
                    windowsize1=setup.windowsize1, forecastingperiod=setup.forecastingperiod,
                    flag1=setup.opts.flag1, fixI0=setup.opts.fixI0, method1=setup.opts.method1,
                    dist1=setup.opts.dist1, M=setup.opts.B, numstartpoints=setup.opts.numstartpoints,
                    getperformance=setup.getperformance, cadfilename1=setup.cadfilename1,
                    caddisease=setup.opts.caddisease, datatype=setup.opts.datatype)
    for index in setup.windows:
        path = setup.names.window_mat(index, setup.tend1)
        if not os.path.isfile(path):
            raise FileNotFoundError('Missing window "%s". Run the matching analysis first.' % path)
        expected["i"] = index
        raw = loadmat(path, variable_names=[*expected, "run_id", "data"])
        if (str(np.asarray(raw.get("run_id", "")).item()) != (setup.run_id or "")
                or any(k not in raw or raw[k].size != 1 or raw[k].item() != v for k, v in expected.items())
                or "data" not in raw or not np.array_equal(raw["data"][:end], setup.data[:end], equal_nan=True)):
            raise GrowthPredictError("GrowthPredict:RunMismatch",
                                     "Saved window %d does not match this run, its options or its input." % index)
    if setup.windows and not setup.run_id:
        warn("GrowthPredict:LegacyRun", "Legacy results lack a run ID. Regenerate to verify run identity.")


def rt_folder(setup, gi, write=False):
    """Address the GI by exact floating-point values, not rounded display strings."""
    # Only the gamma family uses a variance. Other presets may pass None or NaN.
    gi = (gi[0], gi[1], gi[2] if gi[0] == 1 else 0.0)
    settings = dict(run_id=setup.run_id, distribution=int(gi[0]), mean=float(gi[1]),
                    variance=float(gi[2]) if gi[0] == 1 else None, units="input time steps")
    path = Path(setup.names.output_dir) / "generation_intervals" / np.asarray(gi, dtype=">f8").tobytes().hex()
    meta = path / "settings.json"
    if write:
        path.mkdir(parents=True, exist_ok=True)
        _write_json(meta, settings)
    elif not meta.exists() or json.loads(meta.read_text(encoding="utf-8")) != settings:
        raise GrowthPredictError("GrowthPredict:GenerationInterval",
                                 "Run plotFit_ReproductionNumber for the requested generation interval first.")
    return path


def publish_plots(setup, gi=None, rolling_rt=False):
    folder = Path(setup.names.output_dir)
    if setup.run_id and not rolling_rt:
        _publish(folder, setup.mirror, ("Fit-*.csv", "Forecast-*.csv", "quantile-*.csv", "doublingtimes-*.csv"))
    if gi is not None:
        source = rt_folder(setup, gi)
        patterns = ("Rts-*.csv",) if rolling_rt else ("Rt-*.csv",)
        _publish(source, folder, patterns)
        _publish(source, setup.mirror, patterns)
