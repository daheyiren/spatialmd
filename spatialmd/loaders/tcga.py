"""TCGA-COAD/READ loader + B-module orchestration.

Turns a bulk RNA-seq cohort into the *same* data shape consumed by
:func:`spatialmd.methods.ours.run_ours`: each tumour sample becomes a
"location" with estimated compartment-composition proxies (epithelial /
immune / stromal), derived from marker panels, plus clinical fields. This is
the B-module "independent application" of the specificity-ladder method on
real bulk data, and it replicates the Hashimoto clinical claim (MDK/SDC4-high
<-> poor OS) through a specificity-aware lens.
"""

from __future__ import annotations

import re
import json
import numpy as np
import pandas as pd

from ..methods.ours import run_ours
from ..core.primitives import niche_statistic


# Marker panels -> RNA compositional proxies (mean log2 expression).
PANELS = {
    "epi_frac":     ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
    "immune_frac":  ["LYZ", "CD68", "CD3D", "CD3E", "CD8A", "FOXP3"],
    "stromal_frac": ["COL1A1", "COL1A2", "ACTA2", "VIM", "POSTN", "FAP"],
}

# Candidate niche targets for the MDK -> Treg / stroma axis on bulk tumour.
TCGA_TARGETS = [
    ("MDK-high tumour apposed to immune / Treg", "immune_frac", "+"),
    ("MDK-high tumour apposed to stroma", "stromal_frac", "+"),
]

# Generic epithelial / proliferation markers (the S2 "confound" controls).
TCGA_CONTROLS = ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "MKI67", "TOP2A", "CLDN7"]


def _sample_type(sample_id):
    m = re.search(r"-(\d\d)[A-Z]$", str(sample_id))
    return m.group(1) if m else "?"


def load_tcga(counts_path, clinical_path, keep_primary_only=True, log2=True):
    """Load TCGA-COAD/READ bulk RNA-seq into the unified data dict.

    Returns ``dict(expr, meta, genes, n_samples, panels)`` where ``expr`` is
    samples x genes (symbols) and ``meta`` carries the composition proxies
    (``epi_frac`` / ``immune_frac`` / ``stromal_frac``, min-max scaled to
    [0,1]) plus clinical fields (age, onset_group, survival).
    """
    counts = pd.read_csv(counts_path, sep="\t", index_col=0)
    counts = counts[~counts.index.duplicated()]
    expr = counts.T  # samples x genes
    expr.index.name = "sample_id"
    if log2:
        expr = np.log2(expr.astype(float).clip(lower=0) + 1.0)

    if keep_primary_only:
        st = expr.index.to_series().map(_sample_type)
        prim = [s for s, t in zip(expr.index, st) if t == "01"]
        expr = expr.loc[prim]

    comp = pd.DataFrame(index=expr.index)
    for name, genes in PANELS.items():
        avail = [g for g in genes if g in expr.columns]
        comp[name] = expr[avail].mean(axis=1)
    for c in comp.columns:  # min-max -> [0,1] "fraction" proxy
        mn, mx = comp[c].min(), comp[c].max()
        comp[c] = (comp[c] - mn) / (mx - mn + 1e-12)

    cl = pd.read_csv(clinical_path, sep="\t").set_index("sample_id")
    cl = cl.loc[cl.index.intersection(expr.index)]
    meta = comp.join(cl, how="inner")

    age = pd.to_numeric(meta.get("age_at_diagnosis"), errors="coerce")
    meta["onset_group"] = np.where(age < 50, "EO",
                            np.where(age >= 50, "AO", "unknown"))
    vs = (meta.get("vital_status", pd.Series(index=meta.index, dtype=object))
          .astype(str).str.lower())
    meta["event"] = (vs == "dead").astype(float)
    dt = pd.to_numeric(meta.get("days_to_death"), errors="coerce")
    dl = pd.to_numeric(meta.get("days_to_last_followup"), errors="coerce")
    meta["surv_time_days"] = dt.where(vs == "dead", dl)
    meta["surv_time_years"] = meta["surv_time_days"] / 365.25

    return dict(expr=expr, meta=meta, genes=list(expr.columns),
                n_samples=len(expr), panels=PANELS)


def _eo_ao_contrast(expr, meta, targets, marker, epi_col, mdk_quantile, seed,
                    n_perm=2000):
    """Permutation contrast of the MDK-high niche association between EO and AO.

    The MDK-high label is fixed (top-decile within epithelial-enriched
    tumours); only the EO/AO group label is shuffled, exactly as the ROI
    edition's ``group_contrast``.
    """
    mdk = np.asarray(expr[marker].values, float)
    epi = np.asarray(meta[epi_col].values, float)
    epi_mask = epi > np.median(epi)
    thr = np.quantile(mdk[epi_mask], mdk_quantile)
    mdk_high = np.zeros(len(mdk), bool)
    mdk_high[epi_mask & (mdk >= thr)] = True

    onset = meta["onset_group"].values
    eo = onset == "EO"
    ao = onset == "AO"
    rng = np.random.default_rng(seed)
    recs = []
    for name, key, _ in targets:
        comp = np.asarray(meta[key].values, float)
        obs_eo = float(comp[mdk_high & eo].mean()) if (mdk_high & eo).any() else np.nan
        obs_ao = float(comp[mdk_high & ao].mean()) if (mdk_high & ao).any() else np.nan
        obs_diff = (obs_eo - obs_ao) if (eo.any() and ao.any()) else np.nan

        known = eo | ao
        labels = onset[known]
        n_eo = int((labels == "EO").sum())
        pool = np.where(known)[0]
        diffs = np.empty(n_perm, float)
        for i in range(n_perm):
            perm = rng.permutation(len(labels))
            lab = np.zeros(len(labels), bool)
            lab[perm[:n_eo]] = True
            eo_p = np.zeros(len(mdk), bool)
            eo_p[pool[lab]] = True
            ao_p = np.zeros(len(mdk), bool)
            ao_p[pool[~lab]] = True
            de = comp[mdk_high & eo_p].mean() if (mdk_high & eo_p).any() else np.nan
            da = comp[mdk_high & ao_p].mean() if (mdk_high & ao_p).any() else np.nan
            diffs[i] = de - da if (np.isfinite(de) and np.isfinite(da)) else np.nan
        p = (1 + int(np.nansum(np.abs(diffs) >= abs(obs_diff)))) / (n_perm + 1)
        recs.append(dict(target=name, eo_stat=obs_eo, ao_stat=obs_ao,
                         eo_minus_ao=obs_diff, perm_p=float(p)))
    return pd.DataFrame(recs)


def _stage_groups(series):
    """Map full AJCC pathologic stage strings to ordered groups I/II/III/IV.

    Collapses sub-stages (``IIA`` -> ``II``, ``IIIB`` -> ``III``, ``IV`` /
    ``IVA`` -> ``IV``) so an ordered categorical can be built with Stage I as
    the reference. Non-strings / NaN pass through as NaN.
    """
    def _map(x):
        if not isinstance(x, str):
            return np.nan
        s = x.strip().upper()
        if s.startswith("IV"):
            return "IV"
        if s.startswith("III"):
            return "III"
        if s.startswith("II"):
            return "II"
        if s.startswith("I"):
            return "I"
        return np.nan
    return series.map(_map)


def _stage_dummies(meta_series):
    """One-hot dummies for Stage I/II/III/IV with Stage I as reference."""
    grp = _stage_groups(meta_series)
    dum = pd.get_dummies(grp, prefix="stage")
    for c in ["stage_II", "stage_III", "stage_IV"]:
        if c not in dum:
            dum[c] = 0
    return dum[["stage_II", "stage_III", "stage_IV"]].astype(int)


def _survival(data):
    """MDK/SDC4-high vs low overall survival (log-rank + age- & stage-adjusted Cox).

    Per reviewer R1, pathologic stage is now controlled for as an ordered
    categorical covariate (AJCC I/II/III/IV, Stage I = reference) alongside
    age. This removes tumour-burden confounding from the MDK/SDC4 HR estimate.
    """
    try:
        from lifelines import KaplanMeierFitter, CoxPHFitter
        from lifelines.statistics import logrank_test
    except Exception as e:  # pragma: no cover
        return dict(error=f"lifelines unavailable: {e}")
    meta = data["meta"].copy()
    expr = data["expr"]
    known = meta["vital_status"].astype(str).str.lower().isin(["dead", "alive"])
    m = meta[known].copy()
    e = expr.loc[m.index]
    if m.shape[0] < 30:
        return dict(error="too few samples with known survival")
    m["mdk_high"] = (e["MDK"] >= e["MDK"].quantile(2 / 3)).astype(int)
    m["sdc4_high"] = (e["SDC4"] >= e["SDC4"].quantile(2 / 3)).astype(int)
    m["both_high"] = ((m["mdk_high"] == 1) & (m["sdc4_high"] == 1)).astype(int)
    m["age"] = pd.to_numeric(m["age_at_diagnosis"], errors="coerce")

    # Pathologic stage -> ordered dummies (reference = Stage I).
    m = m.join(_stage_dummies(m.get("ajcc_pathologic_stage")))
    stage_cols = ["stage_II", "stage_III", "stage_IV"]

    T = m["surv_time_years"].values.astype(float)
    E = m["event"].values.astype(float)

    out = {}
    for grp, col in [("MDK", "mdk_high"), ("SDC4", "sdc4_high"),
                     ("MDK&SDC4", "both_high")]:
        hi = m[col] == 1
        lo = m[col] == 0
        if hi.sum() < 5 or lo.sum() < 5:
            out[grp] = dict(error="insufficient group size")
            continue
        lr = logrank_test(T[hi], T[lo], event_observed_A=E[hi],
                          event_observed_B=E[lo])
        rec = dict(n_high=int(hi.sum()), n_low=int(lo.sum()),
                   logrank_p=float(lr.p_value))
        dfc = m[[col, "age", *stage_cols, "surv_time_years", "event"]].dropna()
        try:
            cph = CoxPHFitter()
            cph.fit(dfc, duration_col="surv_time_years", event_col="event")
            hr = float(np.exp(cph.params_[col]))
            ci = cph.confidence_intervals_.loc[col]  # DataFrame indexed by covariate
            rec["cox_hr"] = hr
            rec["cox_hr_lo"] = float(np.exp(ci.iloc[0]))
            rec["cox_hr_hi"] = float(np.exp(ci.iloc[1]))
            rec["cox_p"] = float(cph.summary.loc[col, "p"])
            # Stage covariate HRs reported for transparency / reviewer check.
            stage_hr = {}
            for sc in stage_cols:
                if sc in cph.params_:
                    sci = cph.confidence_intervals_.loc[sc]
                    stage_hr[sc] = dict(
                        hr=float(np.exp(cph.params_[sc])),
                        lo=float(np.exp(sci.iloc[0])),
                        hi=float(np.exp(sci.iloc[1])),
                        p=float(cph.summary.loc[sc, "p"]),
                    )
            rec["stage_covariates"] = stage_hr
            rec["stage_n"] = int(len(dfc))
        except Exception as ex:  # pragma: no cover
            rec["cox_error"] = str(ex)
        out[grp] = rec
    return out


def run_tcga_bmodule(counts_path, clinical_path, keep_primary_only=True,
                     mdk_quantile=0.90, n_perm_label=2000, seed=20260814,
                     do_survival=True, out_json=None):
    """Full B-module: load TCGA, run the specificity ladder (full + EO/AO
    subgroups), EO-vs-AO contrast, and survival."""
    data = load_tcga(counts_path, clinical_path, keep_primary_only)
    expr, meta = data["expr"], data["meta"]
    comp_cols = ["epi_frac", "immune_frac", "stromal_frac"]

    full = run_ours(expr, meta, TCGA_TARGETS, marker="MDK",
                    control_genes=TCGA_CONTROLS, epi_col="epi_frac",
                    comp_cols=comp_cols, n_perm_label=n_perm_label, seed=seed)
    eo = meta["onset_group"] == "EO"
    ao = meta["onset_group"] == "AO"
    res_eo = run_ours(expr[eo], meta[eo], TCGA_TARGETS, marker="MDK",
                      control_genes=TCGA_CONTROLS, epi_col="epi_frac",
                      comp_cols=comp_cols, n_perm_label=n_perm_label, seed=seed)
    res_ao = run_ours(expr[ao], meta[ao], TCGA_TARGETS, marker="MDK",
                      control_genes=TCGA_CONTROLS, epi_col="epi_frac",
                      comp_cols=comp_cols, n_perm_label=n_perm_label, seed=seed)
    contrast = _eo_ao_contrast(expr, meta, TCGA_TARGETS, "MDK", "epi_frac",
                               mdk_quantile, seed)
    surv = _survival(data) if do_survival else None

    result = dict(
        n_primary=len(expr), n_eo=int(eo.sum()), n_ao=int(ao.sum()),
        full=full, eo=res_eo, ao=res_ao, contrast=contrast, survival=surv,
    )
    if out_json:
        serial = dict(
            n_primary=result["n_primary"], n_eo=result["n_eo"], n_ao=result["n_ao"],
            full_assoc=full["assoc"].to_dict(orient="records"),
            full_verdict_specific=full["verdict_specific"],
            eo_verdict_specific=res_eo["verdict_specific"],
            ao_verdict_specific=res_ao["verdict_specific"],
            contrast=contrast.to_dict(orient="records"),
            survival=surv,
        )
        with open(out_json, "w") as f:
            json.dump(serial, f, indent=2, default=str)
    return result
