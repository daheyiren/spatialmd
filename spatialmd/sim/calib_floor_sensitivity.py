"""R&R #3 -- calibration-floor sensitivity analysis.

Reviewer R1 (Methods) asked to stress-test the *calibration floor*: is the
"MDK niche not specific" verdict an artefact of how the floor is built?

We probe the floor along four axes, applied to the same GeoMx GSE281413 MDK
analysis used in the paper:

1. Calibration percentile  : 90 / 95 / 99
2. Permutation count        : 500 / 1000 / 2000
3. Floor definition         : 'zscore' (the SHIPPED definition, manuscript
                              S2.3 -- 95th pct of control |z| from the
                              label-permutation null) vs 'observed' (a legacy
                              variant -- 95th pct of control OBSERVED niche
                              statistics, kept as a stress-test contrast)
4. Control-gene set         : 'full' panel vs 'generic' epithelial/proliferation
                              subset (the latter excludes pure compartment markers)

For every combination we recompute the MDK association for each of the three
GeoMx niche targets and record z, the floor, above_ceiling, clears_calib and the
verdict. The verdict follows manuscript S2.3: ``specific`` = candidate observed
exceeds the control ceiling AND |z| exceeds the calibration floor. The verdict
is robust iff it never flips to "specific" across the grid.
"""
from __future__ import annotations

import os
import json
import numpy as np
import pandas as pd

from ..methods.ours import _top_decile_mask
from ..core.primitives import niche_statistic, label_perm_null
from ..core.calibration import calibration_floor
from ..loaders.geomx import load_geomx, GEOMX_CONTROLS, GEOMX_TARGETS

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
GEO = os.path.join(ROOT, "data", "geo281413", "GSE281413_processed_data.txt.gz")
SOFT = os.path.join(ROOT, "data", "geo281413", "GSE281413_family.soft.gz")

GENERIC_CONTROLS = ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1",
                    "CLDN7", "MKI67", "TOP2A"]


def mdk_target_sweep(expr, meta, target, marker="MDK", control_genes=None,
                     epi_col=None, mdk_quantile=0.90, n_perm_label=2000,
                     seed=20260814, calib_percentile=95.0, floor_def="zscore"):
    if control_genes is None:
        control_genes = [c for c in expr.columns if c not in (marker, "SDC4")]
    if epi_col and epi_col in meta.columns:
        epi_mask = np.asarray(meta[epi_col].values, float) > np.median(
            np.asarray(meta[epi_col].values, float))
    else:
        epi_mask = np.ones(len(meta), bool)

    mdk = np.asarray(expr[marker].values, float)
    mdk_high = _top_decile_mask(mdk, epi_mask, mdk_quantile)

    name, key, direction = target
    comp = np.asarray(meta[key].values, float)
    obs = niche_statistic(comp, mdk_high)
    null = label_perm_null(comp[epi_mask], mdk_high[epi_mask],
                           n_perm_label, seed)
    z = float(null["z"])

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

    if floor_def == "observed":
        floor = calibration_floor(ctrl_obs, calib_percentile)
    else:  # 'zscore' -- shipped definition (manuscript S2.3)
        floor = calibration_floor(ctrl_absz, calib_percentile)

    above_ceiling = bool(np.isfinite(obs) and ctrl_obs.size > 0
                         and obs > ctrl_obs.max())
    clears = bool(np.isfinite(z) and abs(z) > floor)
    specific = bool(above_ceiling and clears)   # S2.3 conjunctive rule
    return dict(target=name, observed=float(obs), z=z, floor=float(floor),
                above_ceiling=above_ceiling,
                clears_calib=clears, specific=specific,
                n_control=int(ctrl_obs.size))


# --- two-sided control: the axes the ladder DOES call specific (R&R #2) ---
# If the floor were merely tuned to always answer "not specific", these would
# collapse under a stricter percentile.  They must not.
POSITIVE_AXES = [("PDGFA", "PDGFRB"), ("CSF1", "CSF1R"), ("TGFA", "EGFR")]


def positive_axis_sweep(expr, meta, pct_grid=(90.0, 95.0, 99.0),
                        n_perm_grid=(500, 1000, 2000)):
    """Apply the identical floor grid to the real positive axes."""
    out = []
    for lig, rcp in POSITIVE_AXES:
        if lig not in expr.columns or rcp not in expr.columns:
            continue
        m = meta.copy()
        m[f"{rcp}_dens"] = np.asarray(expr[rcp].values, float)
        tgt = (f"{lig}->{rcp}", f"{rcp}_dens", "+")
        ctrl = [g for g in GENERIC_CONTROLS if g in expr.columns and g != lig]
        for pct in pct_grid:
            for np_ in n_perm_grid:
                r = mdk_target_sweep(expr, m, tgt, marker=lig,
                                     control_genes=ctrl, n_perm_label=np_,
                                     calib_percentile=pct, floor_def="zscore")
                r.update(percentile=pct, n_perm=np_, axis=f"{lig}->{rcp}")
                out.append(r)
    return out


def main():
    data = load_geomx(GEO, SOFT)
    expr, meta = data["expr"], data["roi_meta"]
    targets = GEOMX_TARGETS
    full_ctrl = [g for g in GEOMX_CONTROLS if g in expr.columns]
    generic_ctrl = [g for g in GENERIC_CONTROLS if g in expr.columns]

    grid = {}
    # (1)+(2) percentile x n_perm, shipped ('zscore') floor definition
    grid["percentile_x_nperm"] = []
    for pct in (90.0, 95.0, 99.0):
        for np_ in (500, 1000, 2000):
            rec = dict(percentile=pct, n_perm=np_, floor_def="zscore",
                       control_set="full")
            rec["targets"] = [mdk_target_sweep(
                expr, meta, t, control_genes=full_ctrl, n_perm_label=np_,
                calib_percentile=pct) for t in targets]
            grid["percentile_x_nperm"].append(rec)

    # (3) floor definition, fixed n_perm=2000, full controls
    grid["floor_definition"] = []
    for fd in ("zscore", "observed"):
        rec = dict(percentile=95.0, n_perm=2000, floor_def=fd,
                   control_set="full")
        rec["targets"] = [mdk_target_sweep(
            expr, meta, t, control_genes=full_ctrl, n_perm_label=2000,
            calib_percentile=95.0, floor_def=fd) for t in targets]
        grid["floor_definition"].append(rec)

    # (4) control-set, fixed n_perm=2000, shipped zscore floor
    grid["control_set"] = []
    for cs, cg in (("full", full_ctrl), ("generic", generic_ctrl)):
        rec = dict(percentile=95.0, n_perm=2000, floor_def="zscore",
                   control_set=cs)
        rec["targets"] = [mdk_target_sweep(
            expr, meta, t, control_genes=cg, n_perm_label=2000,
            calib_percentile=95.0) for t in targets]
        grid["control_set"].append(rec)

    # (5) two-sided control -- the positive axes on the same grid
    pos = positive_axis_sweep(expr, meta)

    # stability summary: does ANY MDK target flip to specific under ANY setting?
    flips = 0
    for family in grid.values():
        for rec in family:
            for t in rec["targets"]:
                if t["specific"]:
                    flips += 1
    # ... and do the positive axes ever LOSE specificity?
    pos_losses = sum(0 if r["specific"] else 1 for r in pos)
    result = dict(grid=grid, n_specific_flips=flips,
                  verdict_stable=bool(flips == 0),
                  positive_axis_grid=pos,
                  n_positive_configs=len(pos),
                  n_positive_losses=pos_losses,
                  positive_stable=bool(pos_losses == 0))
    out_dir = os.path.join(os.path.dirname(__file__), "..", "..", "results")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "calib_floor_sensitivity.json")
    with open(out_path, "w") as f:
        json.dump(result, f, indent=2, default=str)

    # ---- console summary ----
    print(f"verdict_stable (no flip to 'specific'): {result['verdict_stable']} "
          f"(flips={flips})")
    print("\n--- percentile x n_perm (zscore floor, full controls) ---")
    for rec in grid["percentile_x_nperm"]:
        line = f"pct={rec['percentile']:.0f} nperm={rec['n_perm']}: "
        line += " | ".join(
            f"{t['target'].split('(')[0].strip()[:10]}:z={t['z']:.2f}"
            f"/fl={t['floor']:.2f}/spec={t['specific']}"
            for t in rec["targets"])
        print("  " + line)
    print("\n--- floor definition (nperm=2000, full controls) ---")
    for rec in grid["floor_definition"]:
        line = f"{rec['floor_def']}: "
        line += " | ".join(
            f"{t['target'].split('(')[0].strip()[:10]}:z={t['z']:.2f}"
            f"/fl={t['floor']:.2f}/spec={t['specific']}"
            for t in rec["targets"])
        print("  " + line)
    print("\n--- control set (nperm=2000, zscore floor) ---")
    for rec in grid["control_set"]:
        line = f"{rec['control_set']}: "
        line += " | ".join(
            f"{t['target'].split('(')[0].strip()[:10]}:z={t['z']:.2f}"
            f"/fl={t['floor']:.2f}/spec={t['specific']}"
            for t in rec["targets"])
        print("  " + line)
    print("\n--- two-sided control: POSITIVE axes on the same grid ---")
    print(f"  positive_stable = {result['positive_stable']} "
          f"({result['n_positive_configs'] - result['n_positive_losses']}"
          f"/{result['n_positive_configs']} configs remain SPECIFIC)")
    for ax in sorted({r['axis'] for r in pos}):
        sub = [r for r in pos if r['axis'] == ax]
        kept = sum(r['specific'] for r in sub)
        zr = (min(r['z'] for r in sub), max(r['z'] for r in sub))
        fr = (min(r['floor'] for r in sub), max(r['floor'] for r in sub))
        print(f"  {ax:16s} specific in {kept}/{len(sub)} configs; "
              f"z in [{zr[0]:.2f},{zr[1]:.2f}]  floor in [{fr[0]:.2f},{fr[1]:.2f}]")
    print(f"\n[out] {out_path}")
    return result


if __name__ == "__main__":
    main()
