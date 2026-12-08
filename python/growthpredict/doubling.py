"""Successive doubling times of cumulative incidence.

Python port of ``getDoublingTimeCurve.m``.
"""

from __future__ import annotations

import math

import numpy as np

from .errors import GrowthPredictError
from .rt import _colon, _is_real_scalar


def getDoublingTimeCurve(curve, DT, print1=0, priorCumulative=None):
    """Successive doubling times of cumulative incidence.

    Parameters
    ----------
    curve : sequence
        Incidence at successive time points.
    DT : float
        Time between points.
    print1 : 0 or 1
        1 to plot the cumulative curve and the doubling times.
    priorCumulative : float
        Cases counted before the first point of the curve (default 0). For a
        window that starts inside a series, pass the sum of the observations
        before the window.

    Returns
    -------
    tds : ndarray, k-by-2
        Rows ``[time, cumulative count]`` at the start and at each doubling.
    C0data : float or None
        Cumulative count at the first point (None for a curve of one point).
    curve : ndarray
        Cumulative curve sampled at unit-spaced output times, ``[time, count]``.
    doublingtimes : ndarray
        Time taken by each successive doubling; empty when the count does not
        double within the curve.

    The count that doubles is ``priorCumulative + cumsum(curve)``. Without
    ``priorCumulative`` the count restarts at the first point of the curve, so
    a window taken from the middle of an epidemic shows short 'doublings' of
    its own running total, even when incidence is falling.
    """
    if priorCumulative is None or np.size(priorCumulative) == 0:
        priorCumulative = 0

    if not _is_real_scalar(priorCumulative) or not math.isfinite(priorCumulative) or priorCumulative < 0:
        raise GrowthPredictError(
            "GrowthPredict:getDoublingTimeCurve:priorCumulative",
            "priorCumulative must be a number that is zero or positive.",
        )

    tds = np.zeros((0, 2))
    C0data = None
    doublingtimes = np.zeros(0)

    curve = np.asarray(curve, dtype=float).ravel()

    if curve.size <= 1:
        return tds, C0data, curve, doublingtimes

    tb = np.arange(curve.size, dtype=float) * DT

    cumulative1 = priorCumulative + np.cumsum(curve)

    C0data = float(cumulative1[0])
    # Keep the unit-spaced cumulative curve used by existing callers.
    sample_times = _colon(tb[0], 1.0, tb[-1])
    curveOut = np.column_stack([sample_times, np.interp(sample_times, tb, cumulative1)])

    rows = [(tb[0], C0data)]
    target = 2 * C0data
    for _ in range(30):
        if target <= 0 or target > cumulative1[-1]:
            break
        right = np.searchsorted(cumulative1, target, side="left")
        left = right - 1
        fraction = (target - cumulative1[left]) / (cumulative1[right] - cumulative1[left])
        rows.append((tb[left] + fraction * (tb[right] - tb[left]), target))
        target *= 2

    tds = np.asarray(rows)
    doublingtimes = np.diff(tds[:, 0])

    if print1:
        import matplotlib.pyplot as plt

        plt.subplot(1, 2, 1)
        plt.plot(tb, cumulative1, "-")
        plt.xlabel("Time", fontsize=16)
        plt.ylabel("Cumulative cases", fontsize=16)
        plt.subplot(1, 2, 2)
        plt.plot(tds[:, 1], np.r_[0.0, doublingtimes], "ro--")
        plt.ylabel("Doubling time", fontsize=16)
        plt.xlabel("Doubling cumulative incidence", fontsize=16)

    return tds, C0data, curveOut, doublingtimes
