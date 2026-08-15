"""Hashimoto-style baseline (DeepCOLOR colocalisation / ligand-receptor
inference, EBioMedicine 2024).

Faithful *re-implementation* of the colocalisation-axis step, sufficient to
reproduce its behaviour on a controlled benchmark:

1. Identify "MDK-high epithelial" locations (top-decile MDK within epithelial
   locations).
2. Infer the ligand-receptor axis strength as the mean composition-difference
   of the Treg / receptor field at those locations vs other epithelial
   locations -- i.e. the *colocalisation* of MDK-high epithelium with Tregs.
3. Assess significance with a **naive value permutation** that shuffles MDK
   expression across all locations (it destroys spatial structure but does
   **not** control for compartment composition).

Crucially, this pipeline **does not** compare MDK to other epithelial markers
and **does not** regress out the composition gradient. Consequently it reports
a strong axis whenever MDK is *spatially patterned* -- including the
confounded case where MDK merely tracks a generic epithelial-compartment
architecture that borders a Treg-rich stroma.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..core.primitives import niche_statistic


def _top_decile_mask(vec, mask, quantile):
    v = np.asarray(vec, float)
    m = np.asarray(mask, bool)
    if m.any():
        thr = np.quantile(v[m], quantile)
    else:
        thr = np.quantile(v, quantile)
    out = np.zeros(len(v), bool)
    out[m & (v >= thr)] = True
    return out


def run_hashimoto(expr, meta, targets, marker="MDK", receptor="SDC4",
                  epi_col=None, mdk_quantile=0.90, n_perm_label=500, seed=20260814):
    """Run the composition-unaware colocalisation baseline.

    Returns ``dict(axis=DataFrame, detected=bool)`` where ``detected`` is True
    if any target yields a positive axis with naive-permutation p < 0.05.
    """
    if epi_col and epi_col in meta.columns:
        epi_mask = np.asarray(meta[epi_col].values, float) > np.median(meta[epi_col].values)
    else:
        epi_mask = np.ones(len(meta), bool)

    mdk = np.asarray(expr[marker].values, float)
    mdk_high = _top_decile_mask(mdk, epi_mask, mdk_quantile)

    rng = np.random.default_rng(seed)
    recs = []
    for name, key, direction in targets:
        comp = np.asarray(meta[key].values, float)
        obs = niche_statistic(comp, mdk_high)
        # naive spatial permutation: shuffle MDK VALUES across all locations
        nulls = np.empty(n_perm_label, float)
        for i in range(n_perm_label):
            perm = rng.permutation(len(mdk))
            mdk_p = mdk[perm]
            hi = _top_decile_mask(mdk_p, epi_mask, mdk_quantile)
            nulls[i] = niche_statistic(comp, hi)
        p = (1 + int((nulls >= obs).sum())) / (n_perm_label + 1)
        detected = bool(obs > 0 and p < 0.05)
        recs.append(dict(target=name, axis_strength=obs, naive_p=p,
                         detected=detected))
    axis = pd.DataFrame(recs)
    detected_any = bool(axis["detected"].any())
    return dict(axis=axis_view(axis), detected=detected_any, _raw=axis)


def axis_view(df):
    """Return the axis DataFrame (kept separate so callers see a clean table)."""
    return df
