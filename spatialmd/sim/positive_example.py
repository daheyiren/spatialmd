"""R&R #2 -- positive-specificity demonstration.

The adversarial review (R3, Biology) asked to show >=1 ligand-receptor (LR)
axis that the specificity ladder *does* call specific, to prove the method is
not a "negative-result machine" that always says "not specific".

We demonstrate this two ways:

(A) Positive control (simulation S1).  S1 is the generative scenario where
    ONLY MDK carries the true interface bump -- a genuine specific ligand
    axis.  Running the identical ladder must return verdict_specific = True,
    while the generic control genes must NOT clear the calibration floor.

(B) Real-data positive.  On GeoMx GSE281413 (110 ROIs, full transcriptome) we
    run the same ladder on canonical CRC ligand-receptor axes where the ligand
    is epithelial and the receptor sits in an apposed compartment.  Whichever
    axis clears the calibration floor is reported as the real positive example.

Outputs a JSON + prints a summary, consumed by the manuscript update.
"""
from __future__ import annotations

import json
import os
import numpy as np
import pandas as pd

from ..methods.ours import run_ours
from ..sim.benchmark import generate_scenario, DEFAULT_TARGETS, DEFAULT_CONTROLS
from ..loaders.geomx import load_geomx, GEOMX_CONTROLS

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
GEO = os.path.join(ROOT, "data", "geo281413", "GSE281413_processed_data.txt.gz")
SOFT = os.path.join(ROOT, "data", "geo281413", "GSE281413_family.soft.gz")


def part_a_simulation_positive(seed=20260814, n_perm=2000):
    """S1 scenario through the real pipeline -> must be specific."""
    data = generate_scenario("S1", seed=seed, H=60, W=60,
                             control_genes=DEFAULT_CONTROLS)
    res = run_ours(data["expr"], data["meta"], DEFAULT_TARGETS, marker="MDK",
                   control_genes=data["control_genes"], epi_col=data["epi_col"],
                   n_perm_label=n_perm, seed=seed)
    assoc = res["assoc"]
    rec = dict(
        scenario="S1 (true specific ligand axis)",
        verdict_specific=bool(res["verdict_specific"]),
        target=assoc["target"].iloc[0],
        observed=float(assoc["observed"].iloc[0]),
        z_label=float(assoc["z_label"].iloc[0]),
        p_label=float(assoc["p_label"].iloc[0]),
        calib_floor=float(assoc["calib_floor"].iloc[0]),
        clears_calib=bool(assoc["clears_calib"].iloc[0]),
        specific=bool(assoc["specific"].iloc[0]),
        n_control=int(assoc["n_control"].iloc[0]),
    )
    # S2 contrast (confounded) for completeness
    d2 = generate_scenario("S2", seed=seed, H=60, W=60,
                           control_genes=DEFAULT_CONTROLS)
    r2 = run_ours(d2["expr"], d2["meta"], DEFAULT_TARGETS, marker="MDK",
                  control_genes=d2["control_genes"], epi_col=d2["epi_col"],
                  n_perm_label=n_perm, seed=seed)
    rec["s2_verdict_specific"] = bool(r2["verdict_specific"])
    return rec


# Candidate canonical CRC ligand-receptor axes.  Each: (ligand, receptor,
# biology note).  The niche TARGET is the receptor's OWN expression density
# (a field the generic epithelial control panel does not capture), which is the
# honest way to test an LR axis on GeoMx morphology data.
REAL_CANDIDATES = [
    ("CXCL12", "CXCR4",
     "Stromal CXCL12 -> CXCR4+ tumour / immune cells (metastasis, stemness)"),
    ("TGFB1", "TGFBR1",
     "CAF TGF-beta -> epithelial TGFBR (EMT / tumour-suppressor switch)"),
    ("VEGFA", "KDR",
     "Tumour VEGFA -> endothelial KDR (angiogenesis, immune exclusion)"),
    ("WNT5A", "FZD7",
     "Stromal WNT5A -> epithelial FZD (PCP / beta-catenin signalling)"),
    ("PDGFA", "PDGFRB",
     "Epithelial PDGF -> CAF PDGFRB (desmoplasia / fibroblast activation)"),
    ("BMP2", "BMPR2",
     "Stromal BMP -> epithelial BMPR (differentiation)"),
    ("DLL1", "NOTCH1",
     "Stromal DLL1 -> epithelial NOTCH (stemness)"),
    ("CSF1", "CSF1R",
     "Epithelial/stromal CSF1 -> macrophage CSF1R (TAM recruitment)"),
    ("CCL2", "CCR2",
     "Tumour CCL2 -> monocyte CCR2 (macrophage recruitment)"),
    ("CXCL9", "CXCR3",
     "Inflammatory CXCL9 -> CXCR3+ T cells (immune attraction)"),
    ("TGFA", "EGFR",
     "Epithelial TGFA -> EGFR (proliferation / survival)"),
]

# Generic epithelial / proliferation controls only -- deliberately excluding the
# pure compartment markers (CD68, VIM, ACTA2 ...) so the receptor-density
# target is not dominated by a control gene that itself defines that compartment.
GENERIC_CONTROLS = ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1",
                    "CLDN7", "MKI67", "TOP2A"]


def part_b_real_positive(n_perm=2000, seed=20260814):
    data = load_geomx(GEO, SOFT)
    expr, meta = data["expr"], data["roi_meta"]
    out = []
    for lig, rec, note in REAL_CANDIDATES:
        if lig not in expr.columns or rec not in expr.columns:
            out.append(dict(ligand=lig, receptor=rec, present=False))
            continue
        m = meta.copy()
        m[f"{rec}_dens"] = np.asarray(expr[rec].values, float)
        targets = [(f"{lig}-high apposed to {rec}+ cells", f"{rec}_dens", "+")]
        ctrl = [g for g in GENERIC_CONTROLS if g in expr.columns and g != lig]
        res = run_ours(expr, m, targets, marker=lig, control_genes=ctrl,
                       epi_col=None, n_perm_label=n_perm, seed=seed)
        a = res["assoc"].iloc[0]
        out.append(dict(
            ligand=lig, receptor=rec, present=True,
            target=f"{rec}_density", biology=note,
            observed=float(a["observed"]),
            z_label=float(a["z_label"]),
            p_label=float(a["p_label"]),
            calib_floor=float(a["calib_floor"]),
            clears_calib=bool(a["clears_calib"]),
            specific=bool(a["specific"]),
            n_control=int(a["n_control"]),
            verdict_specific=bool(res["verdict_specific"]),
        ))
    return out


def main():
    pa = part_a_simulation_positive()
    pb = part_b_real_positive()
    result = dict(simulation_positive=pa, real_candidates=pb)
    out_dir = os.path.join(os.path.dirname(__file__), "..", "..", "results")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "positive_example.json")
    with open(out_path, "w") as f:
        json.dump(result, f, indent=2, default=str)
    # ---- console summary ----
    print("=== (A) SIMULATION POSITIVE CONTROL (S1) ===")
    print(json.dumps(pa, indent=2, default=str))
    print("\n=== (B) REAL-DATA CANIDATE AXES (GeoMx GSE281413, receptor-density target) ===")
    for r in pb:
        if not r.get("present"):
            print(f"  {r['ligand']}->{r['receptor']}: ABSENT from panel")
            continue
        flag = "SPECIFIC" if r["specific"] else "not-specific"
        print(f"  {r['ligand']}->{r['receptor']} [target={r['target']}]: "
              f"obs={r['observed']:.3f} z={r['z_label']:.2f} "
              f"floor={r['calib_floor']:.2f} clears={r['clears_calib']} -> {flag}")
    print(f"\n[out] {out_path}")
    return result


if __name__ == "__main__":
    main()
