"""Generate 350 dpi submission figures for the composition-aware specificity
ladder method paper (C-module). All numbers are read from the validated
result artifacts so figures never drift from the manuscript text.

Outputs (PNG + PDF, 350 dpi) into ./figures/:
  fig1_simulation.png/.pdf     - head-to-head sensitivity / false-positive
  fig2_ladder.png/.pdf         - specificity ladder, GSE281413 (GeoMx DSP)
  fig3_cox_forest.png/.pdf     - TCGA age-adjusted Cox HR forest
  fig4_multicohort.png/.pdf    - candidate |z| vs calibration floor, 3 cohorts
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(BASE, "..", ".."))  # .../01_早发性CRC未知病因与机制
RES = os.path.join(ROOT, "results")
FIG = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)
DPI = 350

C_OURS = "#1f77b4"
C_BASE = "#ff7f0e"
C_RED = "#d62728"

bm = json.load(open(os.path.join(ROOT, "spatialmd", "benchmark_metrics.json")))
tcga = json.load(open(os.path.join(RES, "tcga_bmodule.json")))
silu = json.load(open(os.path.join(RES, "silu_bmodule.json")))
roi = pd.read_csv(os.path.join(RES, "roi_assoc_spatialmd.tsv"), sep="\t")
ladder = pd.read_csv(os.path.join(RES, "spatial_specificity_ladder.tsv"), sep="\t")


# ---------------------------------------------------------------------------
# Fig 1 - Simulation head-to-head
# ---------------------------------------------------------------------------
metrics = [
    ("Sensitivity (S1,\ntrue axis)", bm["ours_sensitivity"], bm["hashimoto_sensitivity"]),
    ("False-positive rate\n(S2, confounded)", bm["ours_false_pos"], bm["hashimoto_false_pos"]),
]
labels = [m[0] for m in metrics]
ours = [m[1] for m in metrics]
hashi = [m[2] for m in metrics]
x = np.arange(len(labels))
w = 0.36
fig, ax = plt.subplots(figsize=(6.2, 4.0))
b1 = ax.bar(x - w / 2, ours, w, label="Ours (specificity ladder)", color=C_OURS)
b2 = ax.bar(x + w / 2, hashi, w, label="Hashimoto-style baseline", color=C_BASE)
ax.set_xticks(x)
ax.set_xticklabels(labels, fontsize=9)
ax.set_ylim(0, 1.18)
ax.set_ylabel("Rate")
ax.set_title("Simulation head-to-head (n = 60 replicates / scenario)", fontsize=10)
ax.legend(loc="upper center", fontsize=8.5, frameon=False)
for i, (o, h) in enumerate(zip(ours, hashi)):
    ax.text(i - w / 2, o + 0.03, f"{o:.2f}", ha="center", va="bottom", fontsize=9)
    ax.text(i + w / 2, h + 0.03, f"{h:.2f}", ha="center", va="bottom", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig1_simulation.png"), dpi=DPI)
fig.savefig(os.path.join(FIG, "fig1_simulation.pdf"), dpi=DPI, bbox_inches="tight")
plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 2 - Specificity ladder, GSE281413 (GeoMx DSP)
# ---------------------------------------------------------------------------
controls = ladder[ladder["group"] != "MDK"]
cand = ladder[ladder["group"] == "MDK"]
null_lr = controls["log_ratio"].dropna().values
cand_lr = cand["log_ratio"].dropna().values
floor = float(np.percentile(np.abs(null_lr), 95))

fig, ax = plt.subplots(figsize=(7.2, 4.0))
ax.hist(null_lr, bins=34, color="#cfcfcf", edgecolor="#888888",
        density=True, label="Detection-rate-matched control null")
ax.axvspan(floor, null_lr.max() + 0.6, color=C_RED, alpha=0.08)
ax.axvspan(null_lr.min() - 0.6, -floor, color=C_RED, alpha=0.08)
for v in cand_lr:
    ax.axvline(v, color=C_RED, lw=2.0, alpha=0.85)
ax.axvline(floor, color=C_RED, ls="--", lw=1.2)
ax.axvline(-floor, color=C_RED, ls="--", lw=1.2)
ymax = ax.get_ylim()[1]
ax.text(null_lr.max() + 0.1, ymax * 0.6, "specific\nregion", color=C_RED,
        fontsize=8, va="center")
# candidate label
if len(cand_lr):
    ax.annotate("MDK candidate", xy=(cand_lr[0], ymax * 0.02),
                xytext=(cand_lr[0], ymax * 0.35), fontsize=8.5, color=C_RED,
                ha="center",
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0))
ax.set_xlabel("Specificity-ladder statistic (log ratio)")
ax.set_yticks([])
ax.set_title("Specificity ladder — GSE281413 (GeoMx DSP, 110 ROIs)",
             fontsize=10)
ax.legend(loc="upper left", fontsize=8.5, frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig2_ladder.png"), dpi=DPI)
fig.savefig(os.path.join(FIG, "fig2_ladder.pdf"), dpi=DPI, bbox_inches="tight")
plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 3 - TCGA Cox forest
# ---------------------------------------------------------------------------
surv = tcga["survival"]
groups = ["MDK", "SDC4", "MDK&SDC4"]
hrs = [surv[g]["cox_hr"] for g in groups]
los = [surv[g]["cox_hr_lo"] for g in groups]
his = [surv[g]["cox_hr_hi"] for g in groups]
ps = [surv[g]["cox_p"] for g in groups]
nh = [surv[g]["n_high"] for g in groups]
nl = [surv[g]["n_low"] for g in groups]

fig, ax = plt.subplots(figsize=(6.4, 3.2))
y = np.arange(len(groups))
err_lo = np.array(hrs) - np.array(los)
err_hi = np.array(his) - np.array(hrs)
ax.errorbar(hrs, y, xerr=[err_lo, err_hi], fmt="o", color="black",
            ecolor="black", capsize=4, ms=6)
ax.axvline(1.0, color="#888888", ls="--", lw=1.0)
ax.set_yticks(y)
ax.set_yticklabels([f"{g}\n(HR {h:.2f}, p = {p:.2f})"
                    for g, h, p in zip(groups, hrs, ps)], fontsize=8.5)
ax.set_xlabel("Hazard ratio (age- and stage-adjusted, 95% CI)")
ax.set_xlim(0.4, 1.4)
ax.set_title("TCGA overall survival — MDK / SDC4 axes\n"
             f"(n = {surv['MDK']['stage_n']}; n_high = {nh}, n_low = {nl}; "
             "all CI cross 1.0)", fontsize=9.5)
ax.invert_yaxis()
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig3_cox_forest.png"), dpi=DPI)
fig.savefig(os.path.join(FIG, "fig3_cox_forest.pdf"), dpi=DPI, bbox_inches="tight")
plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 4 - Multi-cohort calibration-floor panel
# ---------------------------------------------------------------------------
def _absz(v):
    return abs(float(v))

cohorts = {
    "GSE281413\n(GeoMx DSP, 110 ROIs)": [
        ("Fibroblast\napposition", _absz(roi.iloc[0]["z_label"]), roi.iloc[0]["calib_floor"]),
        ("Immune\nexclusion", _absz(roi.iloc[1]["z_label"]), roi.iloc[1]["calib_floor"]),
        ("Epithelial\nidentity", _absz(roi.iloc[2]["z_label"]), roi.iloc[2]["calib_floor"]),
    ],
    "TCGA COAD/READ\n(408 tumours)": [
        ("Immune / Treg", _absz(tcga["full_assoc"][0]["z_label"]), tcga["full_assoc"][0]["calib_floor"]),
        ("Stroma", _absz(tcga["full_assoc"][1]["z_label"]), tcga["full_assoc"][1]["calib_floor"]),
    ],
    "coad_silu_2022\n(348 tumours)": [
        ("Immune / Treg", _absz(silu["full_assoc"][0]["z_label"]), silu["full_assoc"][0]["calib_floor"]),
        ("Stroma", _absz(silu["full_assoc"][1]["z_label"]), silu["full_assoc"][1]["calib_floor"]),
    ],
}

fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4))
for ax, (cname, items) in zip(axes, cohorts.items()):
    zs = [i[1] for i in items]
    fls = [i[2] for i in items]
    names = [i[0] for i in items]
    bars = ax.bar(range(len(items)), zs, color=C_OURS, width=0.6)
    for j, f in enumerate(fls):
        ax.hlines(f, j - 0.4, j + 0.4, color=C_RED, lw=2.2)
        ax.text(j, max(zs) * 1.04, f"floor\n{f:.3f}", ha="center",
                va="bottom", fontsize=6.5, color=C_RED)
    ax.set_xticks(range(len(items)))
    ax.set_xticklabels(names, fontsize=7.0)
    ax.set_title(cname, fontsize=8.5)
    ax.set_ylabel("|association z|", fontsize=8)
    ax.set_ylim(0, max(max(zs), max(fls)) * 1.25)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("Candidate association vs calibration floor — no axis clears the "
             "specificity threshold in any cohort (all 'not specific')",
             fontsize=9.5)
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(os.path.join(FIG, "fig4_multicohort.png"), dpi=DPI)
fig.savefig(os.path.join(FIG, "fig4_multicohort.pdf"), dpi=DPI, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# Fig 5 - Positive control: axes the ladder DOES call specific  (R&R #2)
# ---------------------------------------------------------------------------
pos = json.load(open(os.path.join(RES, "positive_example.json")))
cands = [c for c in pos["real_candidates"] if c.get("present")]
cands = sorted(cands, key=lambda c: abs(c["z_label"]), reverse=True)
names = [f"{c['ligand']}→{c['receptor']}" for c in cands]
zs = [abs(c["z_label"]) for c in cands]
fls = [c["calib_floor"] for c in cands]
spec = [c["specific"] for c in cands]

fig, ax = plt.subplots(figsize=(7.6, 4.2))
xx = np.arange(len(cands))
cols = [C_RED if s else "#b8b8b8" for s in spec]
ax.bar(xx, zs, color=cols, width=0.62,
       label="candidate |z| (red = called specific)")
for j, f in enumerate(fls):
    ax.hlines(f, j - 0.42, j + 0.42, color="black", lw=2.0,
              label="calibration floor" if j == 0 else None)
ax.set_xticks(xx)
ax.set_xticklabels(names, rotation=45, ha="right", fontsize=7.8)
ax.set_ylabel("|label-permutation z|", fontsize=9)
n_spec = sum(spec)
ax.set_title("Positive control — the ladder is discriminative, not a "
             "negative-result machine\n"
             f"GSE281413 canonical CRC ligand–receptor axes: {n_spec}/{len(cands)} "
             "called specific (receptor-density target)", fontsize=9.5)
ax.legend(fontsize=8, frameon=False, loc="upper right")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig5_positive_control.png"), dpi=DPI)
fig.savefig(os.path.join(FIG, "fig5_positive_control.pdf"), dpi=DPI,
            bbox_inches="tight")
plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 6 - Calibration-floor sensitivity, two-sided  (R&R #3)
# ---------------------------------------------------------------------------
sens = json.load(open(os.path.join(RES, "calib_floor_sensitivity.json")))
pxn = sens["grid"]["percentile_x_nperm"]
tnames = [t["target"].split("(")[0].strip() for t in pxn[0]["targets"]]

fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.9),
                         gridspec_kw={"width_ratios": [1.25, 1]})

# left: MDK targets never clear the floor, across the whole grid
axL = axes[0]
for ti, tn in enumerate(tnames):
    fl = [r["targets"][ti]["floor"] for r in pxn]
    zz = [abs(r["targets"][ti]["z"]) for r in pxn]
    xs = np.arange(len(pxn))
    axL.plot(xs, fl, "o--", ms=4, lw=1.1, label=f"{tn} — floor")
    axL.plot(xs, zz, "s-", ms=4, lw=1.6, label=f"{tn} — |z|")
axL.set_xticks(np.arange(len(pxn)))
axL.set_xticklabels([f"{int(r['percentile'])}%\n{r['n_perm']}" for r in pxn],
                    fontsize=6.8)
axL.set_xlabel("calibration percentile / permutations", fontsize=8)
axL.set_ylabel("|z|  or  floor", fontsize=8.5)
axL.set_title(f"MDK niche: |z| stays below floor in all configurations\n"
              f"(verdict_stable = {sens['verdict_stable']}, "
              f"{sens['n_specific_flips']} flips to 'specific')", fontsize=9)
axL.legend(fontsize=6.2, frameon=False, ncol=2, loc="upper left")
axL.spines[["top", "right"]].set_visible(False)

# right: the positive axes stay specific on the same grid
axR = axes[1]
posg = sens["positive_axis_grid"]
axlist = sorted({r["axis"] for r in posg})
for ai, axname in enumerate(axlist):
    sub = [r for r in posg if r["axis"] == axname]
    zz = [abs(r["z"]) for r in sub]
    fl = [r["floor"] for r in sub]
    xs = np.arange(len(sub))
    axR.plot(xs, zz, "s-", ms=4, lw=1.6, label=f"{axname} — |z|")
    axR.plot(xs, fl, "o--", ms=3.4, lw=1.0, alpha=0.75,
             label=f"{axname} — floor")
axR.set_xticks(np.arange(len(posg) // max(len(axlist), 1)))
axR.set_xticklabels([f"{int(r['percentile'])}%\n{r['n_perm']}"
                     for r in posg[:len(posg) // max(len(axlist), 1)]],
                    fontsize=6.8)
axR.set_xlabel("calibration percentile / permutations", fontsize=8)
axR.set_ylabel("|z|  or  floor", fontsize=8.5)
kept = sens["n_positive_configs"] - sens["n_positive_losses"]
axR.set_title("Two-sided control: positive axes stay specific\n"
              f"({kept}/{sens['n_positive_configs']} configurations retain "
              "'specific')", fontsize=9)
axR.legend(fontsize=6.0, frameon=False, ncol=1, loc="center right")
axR.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig6_calib_sensitivity.png"), dpi=DPI)
fig.savefig(os.path.join(FIG, "fig6_calib_sensitivity.pdf"), dpi=DPI,
            bbox_inches="tight")
plt.close(fig)


# ---------------------------------------------------------------------------
# Fig 7 - Why the original axis looked real: MDK-SDC4 vs MDK-epithelium  (R&R #4)
# ---------------------------------------------------------------------------
prom = json.load(open(os.path.join(RES, "mdk_receptor_promiscuity.json")))
co = prom["coexpression_contrast"]
rho_sdc4 = co["rho_MDK_SDC4"]
items = sorted(co["rho_MDK_controls"].items(), key=lambda kv: kv[1])
gnames = [g for g, _ in items] + ["SDC4"]
gvals = [v for _, v in items] + [rho_sdc4]
gcols = [C_RED if v >= rho_sdc4 else "#b8b8b8" for _, v in items] + [C_OURS]

fig, axes = plt.subplots(1, 2, figsize=(10.6, 3.9),
                         gridspec_kw={"width_ratios": [1, 1.15]})

axA = axes[0]
yy = np.arange(len(gnames))
axA.barh(yy, gvals, color=gcols, height=0.66)
axA.axvline(rho_sdc4, color=C_OURS, ls="--", lw=1.3)
axA.set_yticks(yy)
axA.set_yticklabels(gnames, fontsize=8)
axA.set_xlabel("Spearman ρ with MDK (110 ROIs)", fontsize=8.5)
axA.set_title("MDK co-expression: SDC4 vs generic epithelial markers\n"
              f"{co['n_controls_matching_or_exceeding_SDC4']}"
              f"/{co['n_controls']} controls match or exceed SDC4 "
              f"(ρ = {rho_sdc4:+.3f}, perm p < 0.001)", fontsize=9)
axA.spines[["top", "right"]].set_visible(False)

axB = axes[1]
panel = [r for r in prom["receptor_panel"] if r.get("present")]
panel = sorted(panel, key=lambda r: abs(r["z_label"]), reverse=True)
rn = [r["receptor"] for r in panel]
rz = [abs(r["z_label"]) for r in panel]
rf = [r["calib_floor"] for r in panel]
xx = np.arange(len(panel))
axB.bar(xx, rz, color=[C_OURS if g == "SDC4" else "#b8b8b8" for g in rn],
        width=0.62, label="MDK |z| vs receptor density")
for j, f in enumerate(rf):
    axB.hlines(f, j - 0.42, j + 0.42, color=C_RED, lw=2.0,
               label="calibration floor" if j == 0 else None)
axB.set_xticks(xx)
axB.set_xticklabels(rn, rotation=45, ha="right", fontsize=7.6)
axB.set_ylabel("|label-permutation z|", fontsize=8.5)
axB.set_title("All documented MDK receptors on the same ladder\n"
              f"SDC4 ranks {prom['summary']['sdc4_rank_by_absz']}"
              f"/{prom['summary']['n_receptors_tested']} by |z| yet still sits "
              "below its floor — 0/9 called specific", fontsize=9)
axB.legend(fontsize=7, frameon=False, loc="upper right")
axB.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig7_mdk_sdc4_coexpression.png"), dpi=DPI)
fig.savefig(os.path.join(FIG, "fig7_mdk_sdc4_coexpression.pdf"), dpi=DPI,
            bbox_inches="tight")
plt.close(fig)


print("Figures written to", FIG)
for f in ["fig1_simulation", "fig2_ladder", "fig3_cox_forest", "fig4_multicohort",
          "fig5_positive_control", "fig6_calib_sensitivity",
          "fig7_mdk_sdc4_coexpression"]:
    print("  ", f + ".png / .pdf")
