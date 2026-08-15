"""R&R #4 -- is the MDK receptor engagement SDC4-*specific*?

Reviewer R3 (Biology) asked for MDK biology to be engaged rather than merely
reported as a null.  The mechanistic literature gives a concrete, falsifiable
prediction that we can test on the same GeoMx data.

MDK (midkine, NEGF2) is a 13-kDa heparin-binding growth factor with **no single
cognate high-affinity receptor**.  Documented binding partners include
PTPRZ1 (via chondroitin-sulfate chains), LRP1 (highest reported affinity),
ALK, NOTCH2, integrins alpha4beta1 / alpha6beta1, glypican-2, neuroglycan C
(CSPG5) and syndecan-1, -3 *and* -4 -- and the syndecan interaction is mediated
by the **heparan-sulfate chains**, not by a specific protein-protein interface.

Prediction.  If MDK engages a *family* of heparan-sulfate proteoglycans rather
than SDC4 in particular, then swapping SDC4 for its paralogues (SDC1, SDC2,
SDC3) or another HS/CS proteoglycan (GPC2, CSPG5) must yield an association of
*comparable* strength.  A genuinely SDC4-specific axis would instead show SDC4
standing clearly apart from its paralogues.

This script runs the identical ladder with MDK as the candidate and each
receptor's own expression density as the niche target, then reports where SDC4
ranks among the alternatives.  Output: results/mdk_receptor_promiscuity.json
"""
from __future__ import annotations

import json
import os
import numpy as np

from ..methods.ours import run_ours
from ..loaders.geomx import load_geomx

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
GEO = os.path.join(ROOT, "data", "geo281413", "GSE281413_processed_data.txt.gz")
SOFT = os.path.join(ROOT, "data", "geo281413", "GSE281413_family.soft.gz")

# Generic epithelial / proliferation controls (same panel as the positive-example
# analysis) so the receptor-density target is not dominated by a control gene
# that itself defines the receptor's compartment.
GENERIC_CONTROLS = ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1",
                    "CLDN7", "MKI67", "TOP2A"]

# The claimed receptor, its paralogues, and the other documented MDK receptors.
RECEPTORS = [
    ("SDC4",    "syndecan-4 -- the receptor claimed by ref [2]; HS-mediated"),
    ("SDC1",    "syndecan-1 paralogue; HS-mediated MDK binding"),
    ("SDC2",    "syndecan-2 paralogue; HS proteoglycan"),
    ("SDC3",    "syndecan-3 (N-syndecan) paralogue; HS-mediated MDK binding"),
    ("GPC2",    "glypican-2; HS proteoglycan, MDK-binding"),
    ("CSPG5",   "neuroglycan C; CS proteoglycan, MDK-binding"),
    ("PTPRZ1",  "RPTP-beta/zeta; CS-chain-dependent MDK receptor"),
    ("LRP1",    "LDL-receptor-related protein 1; highest reported MDK affinity"),
    ("ALK",     "anaplastic lymphoma kinase; MDK-activated RTK"),
    ("NOTCH2",  "NOTCH2; MDK-driven EMT"),
    ("ITGA6",   "integrin alpha-6 (alpha6beta1 complex)"),
    ("ITGB1",   "integrin beta-1 (alpha4/alpha6 beta1 complexes)"),
]


def run_receptor_panel(n_perm=2000, seed=20260814):
    data = load_geomx(GEO, SOFT)
    expr, meta = data["expr"], data["roi_meta"]
    out = []
    for gene, note in RECEPTORS:
        if gene not in expr.columns:
            out.append(dict(receptor=gene, present=False, biology=note))
            continue
        m = meta.copy()
        m[f"{gene}_dens"] = np.asarray(expr[gene].values, float)
        targets = [(f"MDK-high apposed to {gene}+ cells", f"{gene}_dens", "+")]
        ctrl = [g for g in GENERIC_CONTROLS if g in expr.columns and g != "MDK"]
        res = run_ours(expr, m, targets, marker="MDK", control_genes=ctrl,
                       epi_col=None, n_perm_label=n_perm, seed=seed)
        a = res["assoc"].iloc[0]
        out.append(dict(
            receptor=gene, present=True, biology=note,
            observed=float(a["observed"]),
            z_label=float(a["z_label"]),
            p_label=float(a["p_label"]),
            calib_floor=float(a["calib_floor"]),
            above_ceiling=bool(a["above_ceiling"]),
            clears_calib=bool(a["clears_calib"]),
            specific=bool(a["specific"]),
            n_control=int(a["n_control"]),
        ))
    return out


def summarise(panel):
    """Where does SDC4 rank among the alternative MDK receptors?"""
    got = [r for r in panel if r.get("present")]
    if not got:
        return {}
    sdc4 = next((r for r in got if r["receptor"] == "SDC4"), None)
    absz = {r["receptor"]: abs(r["z_label"]) for r in got}
    order = sorted(absz, key=absz.get, reverse=True)
    paralogues = [r for r in got
                  if r["receptor"] in ("SDC1", "SDC2", "SDC3", "GPC2", "CSPG5")]
    n_specific = [r["receptor"] for r in got if r["specific"]]
    rec = dict(
        n_receptors_tested=len(got),
        sdc4_absz=abs(sdc4["z_label"]) if sdc4 else None,
        sdc4_rank_by_absz=(order.index("SDC4") + 1) if sdc4 else None,
        ranking_by_absz=order,
        n_receptors_called_specific=len(n_specific),
        receptors_called_specific=n_specific,
        sdc4_specific=bool(sdc4["specific"]) if sdc4 else None,
    )
    if sdc4 and paralogues:
        par_absz = [abs(r["z_label"]) for r in paralogues]
        rec.update(
            paralogue_absz_median=float(np.median(par_absz)),
            paralogue_absz_max=float(np.max(par_absz)),
            n_paralogues_exceeding_sdc4=int(
                sum(1 for v in par_absz if v > abs(sdc4["z_label"]))),
            n_paralogues=len(paralogues),
        )
        # SDC4-specific iff SDC4 is called specific AND no HSPG paralogue is
        rec["sdc4_uniquely_specific"] = bool(
            sdc4["specific"] and not any(r["specific"] for r in paralogues))
    return rec


def coexpression_contrast(n_perm=2000, seed=20260814):
    """The single most direct test of the claim.

    The MDK->SDC4 axis requires, at minimum, that MDK co-varies with SDC4 more
    tightly than with a generic epithelial marker.  We compare rho(MDK, SDC4)
    against rho(MDK, control) for every gene in the generic epithelial panel.
    """
    from scipy.stats import spearmanr

    data = load_geomx(GEO, SOFT)
    expr, meta = data["expr"], data["roi_meta"]
    mdk = np.asarray(expr["MDK"].values, float)

    def rho(g):
        return float(spearmanr(mdk, np.asarray(expr[g].values, float)).correlation)

    if "SDC4" not in expr.columns:
        return {}
    rho_sdc4 = rho("SDC4")
    ctrls = {g: rho(g) for g in GENERIC_CONTROLS if g in expr.columns}
    beaten_by = {g: v for g, v in ctrls.items() if v >= rho_sdc4}
    # permutation test: is rho(MDK,SDC4) larger than the control rho's?
    rng = np.random.default_rng(seed)
    sdc4v = np.asarray(expr["SDC4"].values, float)
    null = np.empty(n_perm)
    for i in range(n_perm):
        null[i] = spearmanr(rng.permutation(mdk), sdc4v).correlation
    p_perm = float((np.abs(null) >= abs(rho_sdc4)).mean())
    return dict(
        rho_MDK_SDC4=rho_sdc4,
        rho_MDK_controls=ctrls,
        control_rho_median=float(np.median(list(ctrls.values()))),
        control_rho_max=float(np.max(list(ctrls.values()))),
        n_controls_matching_or_exceeding_SDC4=len(beaten_by),
        controls_matching_or_exceeding_SDC4=beaten_by,
        n_controls=len(ctrls),
        p_label_permutation=p_perm,
        # The axis is distinguishable only if NO generic epithelial marker
        # co-varies with MDK as tightly as SDC4 does.
        sdc4_distinguishable_from_epithelium=bool(len(beaten_by) == 0),
    )


def main():
    panel = run_receptor_panel()
    summary = summarise(panel)
    coexpr = coexpression_contrast()
    result = dict(receptor_panel=panel, summary=summary,
                  coexpression_contrast=coexpr)
    out_dir = os.path.join(os.path.dirname(__file__), "..", "..", "results")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "mdk_receptor_promiscuity.json")
    with open(out_path, "w") as f:
        json.dump(result, f, indent=2, default=str)

    print("=== MDK vs its documented receptors (GeoMx GSE281413) ===")
    print(f"{'receptor':9s} {'obs':>9s} {'|z|':>7s} {'p':>7s} {'floor':>7s} "
          f"{'ceil':>5s} {'clears':>6s} {'SPEC':>5s}")
    for r in panel:
        if not r.get("present"):
            print(f"{r['receptor']:9s}  -- absent from panel --")
            continue
        print(f"{r['receptor']:9s} {r['observed']:9.3f} {abs(r['z_label']):7.2f} "
              f"{r['p_label']:7.4f} {r['calib_floor']:7.2f} "
              f"{str(r['above_ceiling']):>5s} {str(r['clears_calib']):>6s} "
              f"{('YES' if r['specific'] else 'no'):>5s}")
    print("\n--- summary ---")
    for k, v in summary.items():
        print(f"  {k} = {v}")
    if coexpr:
        print("\n=== direct co-expression contrast (Spearman rho with MDK) ===")
        print(f"  rho(MDK, SDC4)          = {coexpr['rho_MDK_SDC4']:+.3f}  "
              f"(perm p = {coexpr['p_label_permutation']:.4f})")
        for g, v in sorted(coexpr["rho_MDK_controls"].items(),
                           key=lambda kv: -kv[1]):
            mark = "  <== matches/exceeds SDC4" if v >= coexpr["rho_MDK_SDC4"] else ""
            print(f"  rho(MDK, {g:6s})       = {v:+.3f}{mark}")
        print(f"  -> {coexpr['n_controls_matching_or_exceeding_SDC4']}"
              f"/{coexpr['n_controls']} generic epithelial markers co-vary with "
              f"MDK at least as tightly as SDC4 does")
        print(f"  -> SDC4 distinguishable from epithelium: "
              f"{coexpr['sdc4_distinguishable_from_epithelium']}")
    print(f"\n[out] {out_path}")
    return result


if __name__ == "__main__":
    main()
