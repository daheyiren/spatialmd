"""Specificity ladder: is the candidate marker's spatial pattern *distinct*
from compartment-control genes matched on detection rate?

Mirrors the v4 ROI/Visium discipline: never collapse to a single meta floor;
rank the candidate against detection-rate-matched null genes.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .primitives import spearman_slope


def specificity_ladder(expr, meta, comp_cols, marker, control_genes,
                       match_tol=0.10, n_match=200):
    """Compute the Spearman slope of each gene's expression vs each
    composition fraction, then rank the marker against detection-rate-matched
    control genes.

    Parameters
    ----------
    expr : pandas.DataFrame
        Locations (rows) x genes (columns).
    meta : pandas.DataFrame
        Same index as ``expr``; carries the composition columns.
    comp_cols : list[str]
        Composition / morphology fraction columns present in ``meta``.
    marker : str
        Candidate gene (e.g. ``"MDK"``).
    control_genes : list[str]
        Compartment-reference genes for the null ladder.

    Returns
    -------
    (df, summary)
        ``df`` : one row per gene with slopes + detection_rate.
        ``summary`` : dict with ``matched_slope`` (median slope of the
        detection-matched null per composition column) and ``marker_slope``.
    """
    comp = {c: np.asarray(meta[c].values, float) for c in comp_cols if c in meta}
    genes = [marker] + [g for g in control_genes if g in expr.columns]
    det = {}
    rows = []
    for g in genes:
        v = np.asarray(expr[g].values, float)
        det[g] = float((v > 0).mean())
        slopes = {c: spearman_slope(v, comp[c]) for c in comp}
        rows.append(dict(gene=g, detection_rate=det[g],
                         **{f"slope_{c}": slopes[c] for c in comp}))
    df = pd.DataFrame(rows)

    mdet = det.get(marker, float("nan"))
    if np.isfinite(mdet) and comp:
        lo, hi = mdet - match_tol, mdet + match_tol
        null_genes = [g for g in control_genes
                      if g in expr.columns and lo <= det.get(g, -1) <= hi][:n_match]
    else:
        null_genes = []

    matched = {}
    for c in comp:
        if null_genes:
            matched[c] = float(df[df.gene.isin(null_genes)][f"slope_{c}"].median())
        else:
            matched[c] = float("nan")

    marker_slope = ({c: float(df[df.gene == marker][f"slope_{c}"].iloc[0]) for c in comp}
                    if marker in df.gene.values else {})
    summary = dict(null_genes=null_genes, matched_slope=matched,
                  marker_slope=marker_slope)
    return df, summary
