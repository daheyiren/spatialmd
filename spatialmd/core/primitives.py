"""Platform-agnostic spatial primitives.

These functions operate on *flat* arrays (one entry per location / ROI /
spot), so they serve both the GeoMx ROI edition and the Visium-HD bin
edition. The lattice toroidal-shift helpers additionally support 2-D
continuous fields.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import spearmanr


def niche_statistic(comp_frac, marker_high_bool):
    """Mean composition fraction in marker-high locations minus mean in
    marker-low locations.

    This is the canonical "apposition / exclusion" statistic: e.g. do
    MDK-high epithelial ROIs sit in compartments with higher Treg density?
    """
    comp = np.asarray(comp_frac, float)
    hi = comp[np.asarray(marker_high_bool, bool)]
    lo = comp[~np.asarray(marker_high_bool, bool)]
    if hi.size == 0 or lo.size == 0:
        return float("nan")
    return float(hi.mean() - lo.mean())


def label_perm_null(comp_frac, marker_high_bool, n_perm, seed, stat=None):
    """Label-permutation null (the torus-shift analog in *label space*).

    Shuffle the marker-high LABEL across locations, preserving its mass /
    frequency. This destroys the registration of marker-high status with the
    compartment composition while keeping the label size identical -- the
    exact spatial-null rationale, on ROI / spot lists where no lattice exists.

    Returns a dict with ``observed``, ``z``, ``null_mean``, ``null_sd``,
    ``p_value``, ``n_null`` and the full ``nulls`` array.
    """
    comp = np.asarray(comp_frac, float)
    lab = np.asarray(marker_high_bool, bool)
    if stat is None:
        stat = niche_statistic
    n = len(comp)
    k = int(lab.sum())
    if k == 0 or k >= n:
        return dict(observed=float("nan"), z=float("nan"), null_mean=float("nan"),
                    null_sd=float("nan"), n_null=0, p_value=float("nan"),
                    nulls=np.array([]))
    rng = np.random.default_rng(seed)
    obs = float(stat(comp, lab))
    idx = np.arange(n)
    nulls = np.empty(n_perm, float)
    for i in range(n_perm):
        perm = rng.permutation(n)
        nl = np.zeros(n, bool)
        nl[perm[:k]] = True
        nulls[i] = float(stat(comp, nl))
    mu = float(nulls.mean())
    sd = float(nulls.std(ddof=0))
    p = (1 + int((nulls >= obs).sum())) / (n_perm + 1)
    return dict(observed=obs, z=float((obs - mu) / (sd + 1e-12)),
                null_mean=mu, null_sd=sd, n_null=n_perm,
                p_value=float(p), nulls=nulls)


def spearman_slope(expr_vec, comp_frac):
    """Rank correlation of a gene's expression with a compartment fraction.

    Used by the specificity ladder (a depth-robust reference of whether a
    marker tracks a compartment)."""
    r, _ = spearmanr(np.asarray(expr_vec, float), np.asarray(comp_frac, float))
    return float(r) if np.isfinite(r) else float("nan")


def make_toroidal_shifts(H, W, n, min_shift=25, seed=0):
    """Generate ``n`` rigid toroidal (wrap-around) shifts for a lattice of
    shape ``(H, W)``. The lattice analog of label permutation: a rigid
    translation preserves local structure while destroying registration with
    the underlying biology."""
    rng = np.random.default_rng(seed)
    shifts = []
    attempts = 0
    while len(shifts) < n and attempts < n * 20:
        attempts += 1
        dr = int(rng.integers(-H + min_shift, H - min_shift + 1))
        dc = int(rng.integers(-W + min_shift, W - min_shift + 1))
        if abs(dr) < min_shift and abs(dc) < min_shift:
            continue
        shifts.append((dr, dc))
    return shifts


def apply_toroidal_shift(grid, shift):
    """Roll ``grid`` by ``shift`` (dr, dc) with wrap-around."""
    dr, dc = shift
    return np.roll(np.roll(np.asarray(grid, float), dr, axis=0), dc, axis=1)
