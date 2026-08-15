"""Fetch an independent CRC bulk RNA-seq cohort from cBioPortal for the
B-module expansion (step 2).

Target: coad_silu_2022 (Sidra-LUMC / AC-ICAM, Nat Med 2023), n=348,
RNA-seq CONTINUOUS. NOTE: this cBioPortal instance blocks patient-level
clinical (AGE_AT_DX / OS_*) via every API route, so only the expression
matrix is fetched here; the EO/AO split + survival are flagged for a
user-machine follow-up (or UCSC Xena).

Gene mapping uses GET /genes/{symbol} (the /genes/fetch POST 400s on this
instance). Expression via POST /molecular-data/fetch (gene-filtered).

Saves raw TSV under data/raw/cbioportal/ so the loader can re-run offline.
"""
import json
import os
import urllib.request
import pandas as pd

BASE = "https://www.cbioportal.org/api"
OUTDIR = "../data/raw/cbioportal"
STUDY = "coad_silu_2022"
RNA_MP = "coad_silu_2022_rna_seq_mrna"

GENES = [
    "EPCAM", "KRT8", "KRT18", "KRT19", "CDH1",          # epithelial
    "LYZ", "CD68", "CD3D", "CD3E", "CD8A", "FOXP3",     # immune
    "COL1A1", "COL1A2", "ACTA2", "VIM", "POSTN", "FAP",  # stromal
    "MDK", "SDC4", "MKI67", "TOP2A", "CLDN7",            # target + controls
]


def _get(path):
    req = urllib.request.Request(BASE + path, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())


def _post(path, body):
    data = json.dumps(body).encode()
    req = urllib.request.Request(
        BASE + path, data=data,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode())


def main():
    os.makedirs(OUTDIR, exist_ok=True)

    # 1) symbols -> Entrez (GET /genes/{symbol})
    sym2ent = {}
    for g in GENES:
        rec = _get(f"/genes/{g}")
        sym2ent[g] = rec["entrezGeneId"]
    print("mapped:", sym2ent)

    # 2) expression (all genes at once, gene-filtered)
    expr_pts = _post("/molecular-data/fetch", {
        "molecularProfileIds": [RNA_MP],
        "entrezGeneIds": list(sym2ent.values()),
    })
    ent2sym = {v: k for k, v in sym2ent.items()}
    recs = [(p["sampleId"], ent2sym[p["entrezGeneId"]], float(p["value"]))
            for p in expr_pts if p["entrezGeneId"] in ent2sym]
    df = pd.DataFrame(recs, columns=["sample_id", "gene", "value"])
    mat = df.pivot(index="sample_id", columns="gene", values="value")
    mat = mat.reindex(columns=GENES)
    mat.index.name = "sample_id"
    print("expr matrix:", mat.shape, "| any NA:", int(mat.isna().any().any()))
    mat.to_csv(os.path.join(OUTDIR, "coad_silu_2022_expr.tsv"), sep="\t")

    meta = {"study": STUDY, "rna_mp": RNA_MP, "n_genes": len(GENES),
            "n_samples": mat.shape[0], "gene_entrez": sym2ent,
            "note": "patient-level clinical (age/OS) blocked on this cBioPortal instance"}
    with open(os.path.join(OUTDIR, "coad_silu_2022_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print("DONE ->", OUTDIR)


if __name__ == "__main__":
    main()
