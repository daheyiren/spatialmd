"""Calibration floor: the per-specimen (or per-panel) null ceiling.

The v4 lesson: control genes pushed through the *identical* pipeline yield a
per-specimen floor (95th pct |z|). Never collapse to a single meta floor.
"""

from __future__ import annotations

import numpy as np


def calibration_floor(scores, percentile=95.0):
    """Return the calibration floor from a list/array of null scores.

    ``scores`` are typically the absolute z / association statistics of
    detection-rate-matched control genes run through the same pipeline.
    """
    arr = np.asarray(scores, float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan")
    return float(np.percentile(arr, percentile))


def specific_rank(value, control_scores):
    """Is ``value`` in the tail of ``control_scores``?

    Returns ``(is_max, rank_frac)`` where ``rank_frac`` is the empirical CDF
    position of ``value`` among controls (1.0 == strictly the most extreme).
    """
    ctrl = np.asarray(control_scores, float)
    ctrl = ctrl[np.isfinite(ctrl)]
    if ctrl.size == 0:
        return (False, float("nan"))
    is_max = bool(value > ctrl.max())
    rank_frac = float((ctrl < value).mean())
    return is_max, rank_frac
