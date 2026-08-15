"""Our method: specificity ladder + detection-rate-matched null + label
permutation.

Given a candidate ligand (e.g. MDK) and a set of compartment-composition
fields, this answers: *is the candidate's niche association specific to a
ligand-receptor mechanism, or does it merely track compartment composition?*

It does three things the DeepCOLOR/Hashimoto pipeline does not:

1. **Specificity ladder** -- ranks the candidate's slope-vs-composition
   against detection-rate-matched control genes. A generic epithelial marker
   will sit in the middle of the ladder; a *specific* ligand sits in the tail.
2. **Per-target association** -- for each candidate niche target (e.g. Treg
   apposition), computes the mean-composition-difference statistic and a
   label-permutation null ``z``.
3. **Calibration floor** -- the same statistic is computed for every control
   gene; the candidate must exceed the control ceiling (max) *and* its
   label-permutation ``|z|`` must exceed the 95th-percentile ``|z|`` of the
   control genes. ``specific`` is the CONJUNCTION of the two criteria
   (manuscript S2.3). This is what catches spatial confounding.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..core.primitives import niche_statistic, label_perm_null
from ..core.ladder import specificity_ladder
from ..core.calibration import calibration_floor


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


def run_ours(expr, meta, targets, marker="MDK", control_genes=None,
             epi_col=None, comp_cols=None, mdk_quantile=0.90,
             n_perm_label=2000, seed=20260814):
    """Run the composition-aware pipeline.

    Parameters
    ----------
    expr : DataFrame
        Locations x genes.
    meta : DataFrame
        Same index as ``expr``; composition columns + optional ``epi_col``.
    targets : list[(name, comp_key, direction)]
        Each target is a compartment field the candidate is hypothesised to
        appose ("+") or exclude ("-").
    marker : str
        Candidate ligand gene.
    control_genes : list[str] or None
        Ladder / calibration null genes. If None, all other columns of
        ``expr`` are used.
    epi_col : str or None
        Column defining epithelial enrichment (top half = epithelial
        locations). If None, all locations are considered.
    comp_cols : list[str] or None
        Explicit composition columns for the ladder. If None, all numeric
        columns of ``meta`` are used (fine for GeoMx where only the
        morphology fractions are numeric; for TCGA pass the proxy columns
        explicitly so clinical numerics are excluded).
    """
    if control_genes is None:
        control_genes = [c for c in expr.columns if c not in (marker, "SDC4")]
    # only numeric composition / morphology columns feed the ladder
    comp_cols = [c for c in meta.columns
                 if pd.api.types.is_numeric_dtype(meta[c])]
    ladder, ladder_summary = specificity_ladder(
        expr, meta, comp_cols, marker, control_genes)

    if epi_col and epi_col in meta.columns:
        epi_mask = np.asarray(meta[epi_col].values, float) > np.median(meta[epi_col].values)
    else:
        epi_mask = np.ones(len(meta), bool)

    mdk = np.asarray(expr[marker].values, float)
    mdk_high = _top_decile_mask(mdk, epi_mask, mdk_quantile)

    rows = []
    for name, key, direction in targets:
        comp = np.asarray(meta[key].values, float)
        obs = niche_statistic(comp, mdk_high)
        null = label_perm_null(comp[epi_mask], mdk_high[epi_mask],
                               n_perm_label, seed)

        ctrl_obs, ctrl_absz = [], []
        for g in control_genes:
            if g in expr.columns and g != marker:
                gv = np.asarray(expr[g].values, float)
                ghigh = _top_decile_mask(gv, epi_mask, mdk_quantile)
                ctrl_obs.append(niche_statistic(comp, ghigh))
                gn = label_perm_null(comp[epi_mask], ghigh[epi_mask],
                                    n_perm_label, seed)
                ctrl_absz.append(abs(float(gn["z"])))
        ctrl_obs = np.array(ctrl_obs, float)
        ctrl_absz = np.array(ctrl_absz, float)
        # Calibration floor = 95th-pct |z| of detection-rate-matched controls
        # (unit-consistent with the candidate's |z|; manuscript S2.3).
        floor = calibration_floor(ctrl_absz, 95.0)
        # Criterion 1 -- ceiling: candidate must exceed the control ceiling.
        above_ceiling = bool(np.isfinite(obs) and ctrl_obs.size > 0
                             and obs > ctrl_obs.max())
        # Criterion 2 -- calibration floor on the label-permutation |z|.
        clears = bool(np.isfinite(null["z"]) and abs(null["z"]) > floor)
        # Manuscript S2.3 verdict rule is the CONJUNCTION of the two.
        specific = bool(above_ceiling and clears)
        rows.append(dict(
            target=name, compartment_key=key, predicted=direction,
            observed=obs, z_label=null["z"], p_label=null["p_value"],
            calib_floor=floor,
            clears_calib=clears,
            above_ceiling=above_ceiling,
            specific=specific,
            n_control=len(ctrl_obs)))

    assoc = pd.DataFrame(rows)
    verdict = bool(assoc["specific"].iloc[0]) if len(assoc) else False
    any_specific = bool(assoc["specific"].any()) if len(assoc) else False
    return dict(ladder=ladder, ladder_summary=ladder_summary, assoc=assoc,
                verdict_specific=verdict, verdict_any_specific=any_specific,
                mdk_high=mdk_high, epi_mask=epi_mask)
