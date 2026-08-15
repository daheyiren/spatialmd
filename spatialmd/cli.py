"""Unified command-line interface for spatialmd.

Subcommands
-----------
  selftest   Run a quick S1/S2 sanity check (no external data).
  benchmark  Run the full head-to-head simulation and print a metrics table.
  demo       Generate one S1 + one S2 scenario, run both methods, print results.
  validate   Run our composition-aware pipeline on a real GeoMx DSP export.
"""

from __future__ import annotations

import argparse
import sys
import json
import warnings
import pandas as pd

warnings.filterwarnings("ignore", category=RuntimeWarning)

from .methods.ours import run_ours
from .methods.hashimoto import run_hashimoto
from .sim.benchmark import generate_scenario, evaluate_one, run_benchmark, DEFAULT_TARGETS
from .loaders.geomx import load_geomx, GEOMX_TARGETS, GEOMX_CONTROLS
from .loaders.tcga import run_tcga_bmodule, TCGA_TARGETS, TCGA_CONTROLS
from .loaders.cbioportal import run_cbioportal_bmodule


def _log(m):
    print(m, flush=True)


def cmd_selftest(args):
    _log("=" * 64)
    _log("SELF-TEST: S1 (specific) should be flagged; S2 (confounded) not")
    _log("=" * 64)
    s1 = evaluate_one(generate_scenario("S1", seed=7))
    s2 = evaluate_one(generate_scenario("S2", seed=7))
    checks = [
        ("S1: ours calls axis SPECIFIC", s1["ours_specific"] is True),
        ("S1: hashimoto DETECTS axis", s1["hashimoto_detected"] is True),
        ("S2: ours correctly flags CONFOUNDED (not specific)",
         s2["ours_specific"] is False),
        ("S2: hashimoto FALSE-POSITIVE (detects confounded axis)",
         s2["hashimoto_detected"] is True),
    ]
    ok = True
    for name, cond in checks:
        _log(f"  [{'PASS' if cond else 'FAIL'}] {name}")
        ok = ok and cond
    _log("=" * 64)
    _log("SELF-TEST RESULT: " + ("ALL CHECKS PASSED" if ok else "FAILURES PRESENT"))
    _log("=" * 64)
    return 0 if ok else 1


def cmd_demo(args):
    for scen in ("S1", "S2"):
        d = generate_scenario(scen, seed=args.seed)
        r = evaluate_one(d, n_perm_label=args.n_perm)
        _log(f"\n--- scenario {scen} ---")
        _log(f"  ours_specific       = {r['ours_specific']}")
        _log(f"  ours_obs / z        = {r['ours_obs']:+.3f} / {r['ours_z']:+.2f}")
        _log(f"  hashimoto_detected  = {r['hashimoto_detected']}")
        _log(f"  hashimoto p / axis   = {r['hashimoto_p']:.3f} / {r['hashimoto_axis']:+.3f}")
    return 0


def cmd_benchmark(args):
    _log(f"Running benchmark: n={args.n} replicates/scenario, "
         f"{args.n_perm} permutations/run ...")
    res = run_benchmark(n=args.n, seed=args.seed, n_perm_label=args.n_perm)
    df = res["records"]
    pd.set_option("display.width", 160)
    _log("\nPer-scenario means:")
    _log(str(df_group := df.groupby("scenario")[
        ["ours_specific", "hashimoto_detected", "ours_z", "hashimoto_axis"]
    ].mean()))
    _log("\nHead-to-head metrics:")
    _log(f"  ours       sensitivity={res['ours_sensitivity']:.2f}  "
         f"false_positive={res['ours_false_pos']:.2f}")
    _log(f"  hashimoto  sensitivity={res['hashimoto_sensitivity']:.2f}  "
         f"false_positive={res['hashimoto_false_pos']:.2f}")
    _log(f"  ours FPR < hashimoto FPR : {res['ours_fpr_lower_than_hashimoto']}")
    if args.json:
        with open(args.json, "w") as f:
            json.dump({k: v for k, v in res.items() if k != "records"}, f, indent=2,
                      default=str)
        _log(f"\n[out] metrics written to {args.json}")
    return 0


def cmd_validate(args):
    data = load_geomx(args.counts, args.meta)
    _log(f"[load] {len(data['expr'])} ROIs x {len(data['expr'].columns)} genes; "
         f"MDK present.")
    res = run_ours(data["expr"], data["roi_meta"], GEOMX_TARGETS,
                   marker="MDK", control_genes=GEOMX_CONTROLS,
                   epi_col=None, n_perm_label=args.n_perm)
    _log("\nSpecificity ladder (marker slope vs composition):")
    _log(str(res["ladder_summary"]["marker_slope"]))
    _log("\nPer-target association:")
    _log(str(res["assoc"][["target", "observed", "z_label", "p_label",
                           "calib_floor", "specific"]]))
    _log(f"\nVerdict (Treg target specific): {res['verdict_specific']}")
    if args.json:
        res["assoc"].to_csv(args.json, sep="\t", index=False)
        _log(f"[out] association table written to {args.json}")
    return 0


def cmd_tcga(args):
    res = run_tcga_bmodule(args.counts, args.clinical,
                           keep_primary_only=not args.all_samples,
                           n_perm_label=args.n_perm, seed=args.seed,
                           do_survival=not args.no_survival,
                           out_json=args.json)
    _log(f"\nTCGA-COAD/READ B-module: n_primary={res['n_primary']} "
         f"(EO={res['n_eo']}, AO={res['n_ao']})")
    _log("\nFull primary cohort -- specificity ladder / association:")
    _log(str(res["full"]["assoc"][["target", "observed", "z_label", "p_label",
                                    "calib_floor", "specific"]]))
    _log(f"\nVerdict (MDK niche SPECIFIC in bulk TCGA): "
         f"{res['full']['verdict_specific']}")
    _log(f"EO(<50) subgroup verdict: {res['eo']['verdict_specific']}")
    _log(f"AO(>=50) subgroup verdict: {res['ao']['verdict_specific']}")
    _log("\nEO vs AO contrast (MDK-high niche association):")
    _log(str(res["contrast"][["target", "eo_stat", "ao_stat",
                                "eo_minus_ao", "perm_p"]]))
    if res["survival"]:
        _log("\nSurvival (MDK/SDC4 high vs low, overall survival):")
        _log(json.dumps(res["survival"], indent=2, default=str))
    return 0


def cmd_silu(args):
    res = run_cbioportal_bmodule(args.counts, n_perm_label=args.n_perm,
                                 seed=args.seed, out_json=args.json)
    _log(f"\ncoad_silu_2022 (external cBioPortal) B-module: "
         f"n_samples={res['n_samples']}")
    _log("\nSpecificity ladder / association (MDK niche on independent cohort):")
    _log(str(res["full"]["assoc"][["target", "observed", "z_label", "p_label",
                                    "calib_floor", "specific"]]))
    _log(f"\nVerdict (MDK niche SPECIFIC in coad_silu_2022): "
         f"{res['full']['verdict_specific']}")
    _log(f"Note: {res['note']}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="spatialmd",
        description="Specificity-aware spatial validation of ligand-receptor axes.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("selftest", help="Quick S1/S2 sanity check.")
    p.set_defaults(func=cmd_selftest)

    p = sub.add_parser("demo", help="Generate S1+S2 and run both methods.")
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--n-perm", type=int, default=500)
    p.set_defaults(func=cmd_demo)

    p = sub.add_parser("benchmark", help="Full head-to-head simulation.")
    p.add_argument("--n", type=int, default=40)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--n-perm", type=int, default=500)
    p.add_argument("--json", default=None, help="Write metrics JSON here.")
    p.set_defaults(func=cmd_benchmark)

    p = sub.add_parser("validate", help="Run on a real GeoMx DSP export.")
    p.add_argument("--counts", required=True, help="genes x ROIs matrix")
    p.add_argument("--meta", default=None, help="SOFT or roi_metadata tsv")
    p.add_argument("--n-perm", type=int, default=2000)
    p.add_argument("--json", default=None, help="Write association TSV here.")
    p.set_defaults(func=cmd_validate)

    p = sub.add_parser("tcga", help="B-module: TCGA-COAD/READ bulk RNA-seq "
                                      "via ours.run_ours.")
    p.add_argument("--counts", default="../data/raw/tcga_coad_read_counts.tsv")
    p.add_argument("--clinical", default="../data/raw/tcga_clinical.tsv")
    p.add_argument("--n-perm", type=int, default=2000)
    p.add_argument("--seed", type=int, default=20260814)
    p.add_argument("--all-samples", action="store_true",
                   help="Include normal tissue (default: primary tumours only).")
    p.add_argument("--no-survival", action="store_true")
    p.add_argument("--json", default=None, help="Write full B-module JSON here.")
    p.set_defaults(func=cmd_tcga)

    p = sub.add_parser("silu", help="B-module expansion: external cBioPortal "
                                      "cohort (coad_silu_2022) via ours.run_ours.")
    p.add_argument("--counts", default="../data/raw/cbioportal/coad_silu_2022_expr.tsv")
    p.add_argument("--n-perm", type=int, default=2000)
    p.add_argument("--seed", type=int, default=20260814)
    p.add_argument("--json", default=None, help="Write association JSON here.")
    p.set_defaults(func=cmd_silu)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
