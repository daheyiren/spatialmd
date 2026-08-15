"""GeoMx DSP loader (ROI edition), ported from spatial_roi_validation.py.

Parses a GSE281413-style GeoMx export:
  * ``counts_path`` : genes x ROIs matrix (.tsv/.tsv.gz/.txt/.txt.gz/.csv).
  * ``meta_path``   : GEO SOFT family file (or a pre-made ROI metadata tsv).

Returns the unified ``data`` dict consumed by :func:`spatialmd.methods.ours.run_ours`:
``{"expr": DataFrame[roi x genes], "roi_meta": DataFrame, "gene_index", ...}``.
"""

from __future__ import annotations

import os
import re
import gzip
from pathlib import Path

import numpy as np
import pandas as pd


def _parse_soft_metadata(soft_path):
    """Parse a GEO SOFT family file into an roi_meta DataFrame."""
    open_func = gzip.open if str(soft_path).endswith(".gz") else open
    with open_func(soft_path, "rt", encoding="utf-8", errors="ignore") as f:
        content = f.read()

    samples, current = [], {}
    for line in content.split("\n"):
        line = line.strip()
        if line.startswith("^SAMPLE ="):
            if current:
                samples.append(current)
            current = {"accession": line.split("=", 1)[1].strip()}
        elif line.startswith("!Sample_title"):
            current["title"] = line.split("=", 1)[1].strip() if "=" in line else ""
        elif line.startswith("!Sample_source_name"):
            current["source"] = line.split("=", 1)[1].strip() if "=" in line else ""
        elif line.startswith("!Sample_characteristics_ch1"):
            val = line.split("=", 1)[1].strip() if "=" in line else ""
            if ":" in val:
                k, v = val.split(":", 1)
                current[k.strip()] = v.strip()

    rows = []
    for s in samples:
        roi_id = s.get("title", "")
        gsm = s.get("accession", "")
        source = s.get("source", "")
        treatment = s.get("treatment", "")
        segment = s.get("segment", "unknown")
        pat = re.search(r"(CA\d+)", treatment) if treatment else None
        patient = pat.group(1) if pat else "unknown"
        onset = ("EO" if treatment and "EO" in treatment else
                 ("AO" if treatment and "AO" in treatment else "unknown"))
        tissue = ("normal adjacent" if source and "normal" in source.lower()
                  else "tumour")
        rows.append(dict(roi_id=roi_id, gsm=gsm, patient=patient,
                         tissue=tissue, onset_group=onset, segment=segment))
    roi_meta = pd.DataFrame(rows)
    return roi_meta


def load_geomx(counts_path, meta_path=None, mdk="MDK"):
    """Load a GeoMx DSP export into the unified data dict.

    If ``meta_path`` is a SOFT file it is parsed; if it is a tsv/csv with the
    columns roi_id/gsm/patient/tissue/onset_group/segment it is read directly.
    Morphology fractions (pct_panck / pct_vimentin / pct_cd45) are derived from
    the ROI ``segment`` field when not present.
    """
    _ext = str(counts_path).lower()
    sep = "\t" if _ext.endswith((".tsv", ".tsv.gz", ".txt", ".txt.gz")) else ","
    open_func = gzip.open if _ext.endswith(".gz") else open
    with open_func(counts_path, "rt", encoding="utf-8", errors="ignore") as f:
        expr = pd.read_csv(f, sep=sep, index_col=0)
    expr = expr.T  # genes x ROIs -> ROI x genes
    expr.index.name = "roi_id"

    if meta_path is None:
        roi_meta = pd.DataFrame({"roi_id": expr.index.values})
    else:
        if str(meta_path).lower().endswith((".soft", ".soft.gz")):
            roi_meta = _parse_soft_metadata(meta_path)
        else:
            msep = "\t" if str(meta_path).lower().endswith((".tsv", ".tsv.gz")) else ","
            mopen = gzip.open if str(meta_path).endswith(".gz") else open
            with mopen(meta_path, "rt", encoding="utf-8", errors="ignore") as f:
                roi_meta = pd.read_csv(f, sep=msep)

    common = expr.index.intersection(roi_meta["roi_id"])
    if len(common) < len(expr):
        expr = expr.loc[common]
        roi_meta = (roi_meta.set_index("roi_id").loc[common].reset_index())

    if "pct_panck" not in roi_meta.columns:
        _seg = {
            "PanCK":   dict(pct_panck=0.80, pct_vimentin=0.10, pct_cd45=0.10),
            "Vimentin": dict(pct_panck=0.10, pct_vimentin=0.80, pct_cd45=0.10),
            "CD45":    dict(pct_panck=0.10, pct_vimentin=0.10, pct_cd45=0.80),
        }
        _def = dict(pct_panck=0.33, pct_vimentin=0.34, pct_cd45=0.33)
        for i, row in roi_meta.iterrows():
            frac = _seg.get(row.get("segment", ""), _def)
            for k, v in frac.items():
                roi_meta.loc[i, k] = v

    genes = list(expr.columns)
    gene_index = {g: i for i, g in enumerate(genes)}
    if mdk not in gene_index:
        raise SystemExit(
            f"[Step-1 fork] MDK NOT in GeoMx panel ({mdk} absent from "
            f"{len(genes)} genes).")
    return dict(expr=expr, roi_meta=roi_meta, gene_index=gene_index,
                genes=genes, provenance=dict(source=str(counts_path)))


# Real-data niche targets (GeoMx morphology fractions)
GEOMX_TARGETS = [
    ("Fibroblast apposition (vimentin %)", "pct_vimentin", "+"),
    ("Immune exclusion (1 - CD45 %)", "pct_cd45", "-"),
    ("Epithelial identity (pan-CK %)", "pct_panck", "+"),
]

GEOMX_CONTROLS = [
    "EPCAM", "KRT8", "KRT18", "KRT19", "CLDN7", "CDH1",
    "COL1A1", "COL1A2", "PDGFRB", "ACTA2", "FAP", "POSTN", "VIM",
    "LYZ", "CD68", "CD14", "FCGR3A", "C1QA", "C1QB", "MARCO",
    "PECAM1", "CD34", "VWF", "CD3D", "CD3E", "CD8A", "FOXP3",
    "CD163", "HLA-DRA", "MKI67", "TOP2A", "SDC4", "NCL", "LRP1", "SDC2",
]
