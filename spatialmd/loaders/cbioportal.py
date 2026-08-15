"""cBioPortal cohort loader + B-module orchestration (step 2 expansion).

Loads a bulk RNA-seq expression matrix fetched from cBioPortal (e.g.
``coad_silu_2022``) and runs the *same* composition-aware specificity ladder
as the TCGA B-module, so the "MDK / SDC4 niche is NOT specific" conclusion
can be tested on an independent external cohort. Patient-level clinical
(age / survival) is not available from this cBioPortal instance, so only the
ladder (full cohort) is run here; EO/AO split + survival are flagged for a
user-machine follow-up.
"""

from __future__ import annotations

import json
import numpy as np
import pandas as pd

from ..methods.ours import run_ours
from .tcga import PANELS, TCGA_TARGETS, TCGA_CONTROLS


def load_cbioportal(expr_path, log2=False):
    """Load a cBioPortal expression matrix (samples x genes, symbols).

    cBioPortal RNA-seq CONTINUOUS values are already log2-normalised, so
    ``log2`` defaults to False. Returns the unified data dict consumed by
    :func:`spatialmd.methods.ours.run_ours`.
    """
    expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    expr = expr[~expr.index.duplicated()]
    if log2:
        expr = np.log2(expr.astype(float).clip(lower=0) + 1.0)

    comp = pd.DataFrame(index=expr.index)
    for name, genes in PANELS.items():
        avail = [g for g in genes if g in expr.columns]
        comp[name] = expr[avail].mean(axis=1)
    for c in comp.columns:  # min-max -> [0,1] "fraction" proxy
        mn, mx = comp[c].min(), comp[c].max()
        comp[c] = (comp[c] - mn) / (mx - mn + 1e-12)

    meta = comp.copy()
    return dict(expr=expr, meta=meta, genes=list(expr.columns),
                n_samples=len(expr), panels=PANELS)


def run_cbioportal_bmodule(expr_path, mdk_quantile=0.90, n_perm_label=2000,
                           seed=20260814, out_json=None):
    """Full B-module ladder on an external cBioPortal cohort (no clinical)."""
    data = load_cbioportal(expr_path)
    expr, meta = data["expr"], data["meta"]
    comp_cols = ["epi_frac", "immune_frac", "stromal_frac"]

    full = run_ours(expr, meta, TCGA_TARGETS, marker="MDK",
                    control_genes=TCGA_CONTROLS, epi_col="epi_frac",
                    comp_cols=comp_cols, mdk_quantile=mdk_quantile,
                    n_perm_label=n_perm_label, seed=seed)

    result = dict(n_samples=len(expr), full=full,
                  note="patient-level clinical (age/OS) unavailable from "
                       "cBioPortal instance; ladder only")
    if out_json:
        serial = dict(
            n_samples=result["n_samples"],
            full_assoc=full["assoc"].to_dict(orient="records"),
            full_verdict_specific=full["verdict_specific"],
            note=result["note"],
        )
        with open(out_json, "w") as f:
            json.dump(serial, f, indent=2, default=str)
    return result
