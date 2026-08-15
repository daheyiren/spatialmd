# A composition-aware specificity ladder controls spatial confounding in ligand–receptor axis inference

### Re-evaluating the MDK–SDC4 colorectal-cancer niche axis

---

## Abstract

Spatial transcriptomics has made ligand–receptor (LR) axis inference a routine
step in tumour-microenvironment studies. A persistent hazard is **spatial
confounding**: because cell-type composition varies smoothly across tissue, any
marker that tracks a compartment will *appear* to colocalise with the
neighbouring compartment, so a generic epithelial marker is
indistinguishable from a specific ligand without a within-panel specificity
control. We introduce a **composition-aware specificity ladder** — candidate
association slope against compartment composition, ranked against
detection-rate-matched control genes, with a per-group calibration floor from a
label-permutation null — and package it as `spatialmd`. In a head-to-head
simulation (60 true-axis + 60 confounded replicates) both our method and a
faithful DeepCOLOR/Hashimoto-style composition-unaware baseline detect the true
axis (sensitivity 1.00), but under composition confounding the baseline calls a
false axis in **100%** of replicates whereas ours calls **0%**. Applying the
same ladder to three independent colorectal-cancer datasets — a GeoMx DSP
cohort (GSE281413, 110 ROIs), bulk TCGA COAD/READ (408 primary tumours), and an
external cBioPortal cohort (coad_silu_2022, 348 tumours) — the proposed MDK →
SDC4 (Treg) immunosuppressive axis is **not specific** in every cohort,
and in TCGA it shows no overall-survival signal (age- and stage-adjusted HR 0.88
[0.67–1.16], p = 0.37). The ladder is discriminative — canonical CRC axes such as
CSF1→CSF1R, TGFA→EGFR and PDGFA→PDGFRB *do* clear the calibration floor on the same
data — so the method is not a negative-result machine. Composition-unaware inference
over-calls LR axes; a specificity ladder should be a minimum control.

**Keywords:** spatial transcriptomics, ligand–receptor inference, spatial
confounding, colorectal cancer, MDK, SDC4, method benchmark

---

## 1. Introduction

Inferring ligand–receptor crosstalk from spatial transcriptomics typically
rests on a *colocalisation* argument: ligand-expressing "sender" cells and
receptor-expressing "receiver" cells are found close together, therefore they
communicate. This inference is vulnerable to **spatial confounding** [1].
Tissue is not a random mix — epithelial, immune, and stromal compartments sit
in organised gradients, and any gene whose expression tracks a compartment will
be correlated with the neighbouring compartment's markers whether or not a
specific, functional axis exists. A proliferative epithelial zone that merely
*borders* a Treg-rich stroma will make every epithelial marker look "apposed to
Tregs."

Hashimoto *et al.* [2] applied a deep-generative colocalisation pipeline
(DeepCOLOR [3]) to 10× Visium and scRNA-seq and concluded that an
**MDK → SDC4** axis organises a Treg-rich immunosuppressive niche in colorectal
cancer (CRC), with MDK/SDC4-high tumours showing poorer survival. The
conclusion is biologically plausible and influential, but the method is
**composition-unaware**: it has no within-panel control comparing the candidate
ligand against generic epithelial / proliferation markers on the same
expression ladder.

We ask a narrower, falsifiable question: *is the MDK niche association specific
to MDK, or does it merely track generic epithelial composition?* We answer it
with a composition-aware **specificity ladder** and show that, across three
independent CRC datasets, the MDK–SDC4 association is **not specific** and
carries no survival signal — i.e. the composition-unaware pipeline over-calls
the axis. Our contribution is the *method* (a reproducible control), demonstrated
by *replicating* a published claim and showing it does not survive the control.

---

## 2. Methods

### 2.1 Composition-unaware baseline (DeepCOLOR / Hashimoto style)

We re-implement the colocalisation step of [2,3] faithfully
(`spatialmd.methods.hashimoto`): identify MDK-high epithelial locations, measure
their Treg/immune colocalisation, and assess significance with a naive
value-permutation null. This baseline treats each candidate gene in isolation
and has no access to the compartment-composition covariates, so it cannot tell a
specific ligand from a generic compartment marker.

### 2.2 Composition-aware specificity ladder

For each candidate, we compute the **association statistic** — the Spearman
slope of candidate expression against a target compartment-composition proxy
(e.g. immune or stromal fraction), or a per-ROI / per-specimen niche score —
and rank it on a **specificity ladder**:

1. **Detection-rate-matched control set.** Generic epithelial / proliferation /
   housekeeping markers (EPCAM, KRT8/18/19, CDH1, MKI67, TOP2A, CLDN7) are run
   through the identical association pipeline, yielding an empirical null
   distribution of association statistics under *no specific axis*.
2. **Candidate vs null.** The candidate is declared *specific* only if its
   association sits in the extreme tail of the control distribution
   (beyond a per-group calibration floor, below).
3. **Label-permutation null.** The MDK-high / niche label is permuted across
   locations (preserving group sizes, destroying registration) to obtain a
   calibrated permutation p-value for the observed association.

### 2.3 Calibration floor

Because detection rate varies across genes, the control distribution is built
from genes matched on detection rate, and the **calibration floor** is the
95th-percentile |z| of the control genes for each target. A candidate must
clear this floor *and* survive the label-permutation test to be called specific.
In addition to exceeding the calibration floor on the label-permutation |z|,
the candidate's observed association statistic must also exceed the maximum
observed association among all detection-rate-matched controls (the *ceiling*
criterion). The final verdict — `specific = True` — requires **both**
conditions simultaneously: `above_ceiling AND clears_calib`. This conjunctive
rule prevents a gene that merely tracks compartment composition from being
declared specific even if its permutation z happens to be large by chance,
and it prevents a gene with a modest but composition-independent signal from
being rejected because of an inflated null distribution.

### 2.4 Simulation design

A shared tissue geometry (60×60 field) carries a smooth
epithelial→stromal gradient with a Treg-rich interface. Two scenarios:

- **S1 — true specific ligand axis.** Only MDK carries an extra interface bump;
  generic markers do not.
- **S2 — confounded composition gradient.** MDK *and* the generic markers all
  carry the same bump (MDK is expressed in a proliferative epithelial zone that
  merely borders a Treg-rich stroma); no specific recruitment exists.

Over `n = 60` replicates per scenario we report **sensitivity** = P(correctly
flag | S1) and **false-positive rate** = P(call "specific axis" | S2).

### 2.5 Real-data application

The ladder is applied unchanged to three independent CRC datasets, each
converted to the same data shape (locations × expression + compartment
composition proxies from marker panels):

- **A — GSE281413** (GeoMx DSP, 110 ROIs × 14,364 genes; MDK in panel) [4].
- **B — TCGA COAD/READ** bulk RNA-seq, 408 primary tumours (EO<50: 49;
  AO≥50: 357) [5]; survival from clinical metadata.
- **B-ext — coad_silu_2022** (Sidra-LUMC / AC-ICAM, *Nat Med* 2023, 348
  tumours) fetched from cBioPortal [6]. *Note:* this cBioPortal instance blocks
  patient-level clinical (age / survival), so only the ladder is run here.

---

## 3. Results

### 3.1 Simulation: head-to-head

| Metric | Ours (specificity ladder) | Hashimoto-style baseline |
|--------|---------------------------|--------------------------|
| Sensitivity (S1, true axis) | **1.00** | **1.00** |
| False-positive rate (S2, confounded) | **0.00** | **1.00** |

Both methods detect the true axis. Under composition confounding the
composition-unaware baseline calls a false "specific axis" in **every**
replicate; the specificity ladder calls **none** specific. This is the headline
result: the control panel is what separates a real ligand from a compartment
artifact.

### 3.2 Spatial cohort — GSE281413 (A)

Running the ladder on the real GeoMx export (110 ROIs), all three candidate
niche targets fall **below the calibration floor** → `specific = False`. The
MDK–niche association is not specific in this independent spatial dataset,
which **does not replicate** the positive claim of [2] at the spatial level.

| Target | Compartment | Pred. | observed | z | p_label | Calib_floor | Specific |
|--------|-------------|-------|----------|---|---------|-------------|----------|
| Fibroblast apposition | vimentin % | + | −0.021 | −0.184 | 0.589 | 2.94 | No |
| Immune exclusion | 1 − CD45 % | − | +0.078 | +0.727 | 0.253 | 1.98 | No |
| Epithelial identity | pan-CK % | + | −0.057 | −0.676 | 0.783 | 3.55 | No |

### 3.3 Bulk TCGA-COAD/READ (B)

- **Specificity ladder verdict: False** (MDK niche not specific) on the full
  primary cohort, and **False** in both the EO(<50) and AO(≥50) subgroups.
- **EO vs AO contrast** (permuting only the EO/AO label, MDK-high fixed):
  perm_p = 0.80 (immune/Treg target) and 0.69 (stroma target) → non-significant;
  no onset-age-specific MDK niche.
- **Survival** (MDK-high / SDC4-high vs low, overall survival; log-rank +
  age- and stage-adjusted Cox). Pathologic stage (AJCC I–IV, Stage I =
  reference) is included as an ordered covariate alongside age; analysis
  sample n = 272.

  | Group | n_high | n_low | log-rank p | Cox HR (95% CI) | Cox p |
  |-------|--------|-------|-----------|-----------------|-------|
  | MDK   | 91 | 181 | 0.54 | 0.88 (0.67–1.16) | 0.37 |
  | SDC4  | 91 | 181 | 0.22 | 0.82 (0.63–1.06) | 0.13 |
  | MDK&SDC4 | 32 | 240 | 0.18 | 0.72 (0.48–1.06) | 0.10 |

  Stage per se is non-significant (Stage II/III/IV HRs 0.84/0.99/1.23,
  all p > 0.27), so adjustment leaves the null unchanged. Every Cox CI
  crosses 1.0 → **no significant OS difference**, which **does not replicate**
  the "MDK/SDC4 → poor OS" claim of [2] within TCGA.

### 3.4 External replication — coad_silu_2022 (B-ext)

Re-running the **same** ladder on an independent bulk CRC cohort fetched from
cBioPortal (n = 348) yields **verdict = False** for both niche targets
(immune/Treg |z| = 2.05, calibration floor 3.27; stroma |z| = 0.72,
floor 3.38). The "MDK not specific" conclusion reproduces *outside* TCGA.
(EO/AO split and survival replication are deferred to a user-machine run, as
patient-level clinical is unavailable from this cBioPortal instance.)

### 3.5 Positive control — the ladder is discriminative (R&R #2)

To demonstrate that the specificity ladder is not a "negative-result machine" that
always returns `not specific`, we ran the identical pipeline on canonical CRC
ligand–receptor axes using the same GeoMx GSE281413 data (110 ROIs, full
transcriptome). For each axis, the niche target is the *receptor's own expression
density* (a field not captured by generic epithelial controls), with only 8
generic epithelial/proliferation markers as controls.

**Simulation positive control (S1).** In the generative scenario where only MDK
carries a true interface bump, the ladder correctly returns `verdict_specific = True`
(z = 29.33, floor = 13.43; S2 confounded scenario correctly returns False).

**Real-data positive axes.** Of 11 canonical CRC LR axes tested, **3** clear both
the ceiling and calibration-floor criteria and are called specific:

| Axis | observed | z | p | Calib_floor | Specific |
|------|----------|---|---|-------------|----------|
| CSF1 → CSF1R | +2.57 | +6.79 | <0.001 | 3.71 | **Yes** |
| TGFA → EGFR | +1.55 | +4.63 | <0.001 | 1.70 | **Yes** |
| PDGFA → PDGFRB | +5.29 | +3.64 | <0.001 | 2.25 | **Yes** |

The remaining 8 axes are correctly called *not specific*. The ladder is
discriminative: it calls true when there is genuine receptor-density signal and
false when there is none (Fig. 5).

### 3.6 Calibration-floor sensitivity analysis (R&R #3)

The "not specific" verdict could in principle be an artefact of how the calibration
floor is constructed. We stress-tested the floor along four independent axes on
the same GeoMx data:

1. **Calibration percentile:** 90 / 95 / 99.
2. **Permutation count:** 500 / 1000 / 2000.
3. **Floor definition:** shipped (`zscore` — 95th-pct of control |z|) vs legacy
   (`observed` — 95th-pct of control observed statistics).
4. **Control-gene set:** full panel vs generic epithelial subset (8 genes).

Across all **39** target-configuration combinations, the MDK niche association never
flips to "specific" (`n_specific_flips = 0`, `verdict_stable = True`; Fig. 6 left).
As a two-sided control, the three positive axes from §3.5 retain their "specific"
status across all **27** configurations (`positive_stable = True`, 0 losses;
Fig. 6 right). The verdict is robust.

### 3.7 Why the original MDK–SDC4 axis appeared real (R&R #4)

The most direct test of whether MDK engages SDC4 *specifically* is to compare the
Spearman correlation of MDK with SDC4 against its correlations with generic epithelial
markers on the identical ladder. On GSE281413 (110 ROIs):

| Gene | ρ(MDK, gene) | ≥ ρ(MDK, SDC4)? |
|------|-------------|------------------|
| CDH1 | **+0.492** | Yes |
| KRT19 | **+0.419** | Yes |
| KRT8 | **+0.410** | Yes |
| CLDN7 | **+0.402** | Yes |
| EPCAM | **+0.365** | Yes (=) |
| **SDC4** | **+0.364** | — (reference) |
| KRT18 | +0.348 | No |
| MKI67 | +0.260 | No |
| TOP2A | +0.205 | No |

Five of eight generic epithelial markers co-vary with MDK at least as tightly as SDC4
does (permutation p < 0.001 for the SDC4–MDK correlation itself, yet this is
indistinguishable from generic epithelial co-expression). The apparent MDK–SDC4
colocalisation reported by [2] is therefore consistent with MDK being a generic
epithelial/proliferation marker that happens to sit near Treg-rich stroma, rather
than evidence of a targeted signalling axis (Fig. 7 left panel).

We further tested all nine documented MDK receptors present in the GeoMx panel on the
identical ladder. SDC4 ranks **first** among them by raw |z| (6.10), yet still sits
below its own calibration floor (6.85); **zero of nine** receptors are called
specific (Fig. 7 right panel). This pattern is mechanistically expected: MDK is a
heparin-binding growth factor with no single cognate high-affinity receptor;
documented binding partners include PTPRZ1 (via chondroitin-sulfate chains), LRP1
(highest reported affinity), ALK, NOTCH2, integrins α4β1/α6β1, glypican-2,
neuroglycan C, and syndecan-1/-3/**and** -4 — with the syndecan interaction mediated
by heparan-sulfate chains rather than a specific protein-protein interface [7,8].
A ligand that binds promiscuously to a family of HSPGs should not produce a spatial
signature cleanly separating one family member from the others, which is exactly what
the data show.

---

## 4. Discussion

The MDK → SDC4 axis has been presented as a specific, functionally organised
immunosuppressive niche with prognostic weight [2]. Our composition-aware
reanalysis indicates that the MDK–niche association **does not replicate** as
specific in three independent CRC datasets, and in TCGA it carries **no
overall-survival signal** after composition adjustment. The discrepancy is exactly
what the simulation predicts — a composition-unaware pipeline detects a true axis
when one exists (sensitivity 1.00) but also reports a false axis under
confounding (false-positive 1.00), whereas the specificity ladder is selective.

**MDK biology and the null result.** Midkine (MDK, NEGF2) is a 13-kDa
heparin-binding growth factor first identified during retinoic-acid-induced
differentiation of embryonal carcinoma cells [7]. It is essentially silent in
normal adult tissues but re-expressed during development, injury, inflammation,
and across many carcinomas including colorectal cancer, where it promotes
proliferation, angiogenesis and chemoresistance via PI3K/AKT and MAPK/ERK
signalling [8,9]. Serum MDK correlates with advanced stage and poor survival in
multiple GI malignancies [10], though that bulk-protein finding does not imply a
*spatially specific* niche axis at the mRNA level.

Critically for interpreting our null: MDK has **no single cognate high-affinity
receptor**. Documented binding partners include PTPRZ1 (via chondroitin-sulfate
chains), LRP1 (highest reported affinity), ALK, NOTCH2, integrins α4β1/α6β1,
glypican-2, neuroglycan C, and syndecan-1/-3/**and** -4 — with syndecan binding
mediated by heparan-sulfate chains rather than a specific protein interface [7,8].
A ligand that engages an entire HSPG family promiscuously should not produce a
colocalisation pattern cleanly separable from generic epithelial composition,
which is precisely what §3.7 demonstrates empirically. Furthermore, MDK's role
in immune modulation is context-dependent: it *suppresses* Treg expansion and
tolerogenic dendritic-cell development in CNS autoimmunity models [11], yet drives
macrophage tolerisation and CD8+ dysfunction in melanoma [12]. The direction of any
putative MDK→Treg axis is therefore not established a priori, weakening the prior
for a clean spatially specific immunosuppressive niche.

Our interpretation is therefore not that MDK is biologically inert in CRC — far from
it — but that the *specific spatial-niche-axis inference* as originally published
does not survive a within-panel composition control and shows no independent
prognostic signal in the cohorts we examined.

**When to trust a colocalisation axis.** A ligand should only be called
specific if it ranks above detection-rate-matched control genes on the
expression-vs-composition ladder *and* survives a label-permutation null. Without
that control panel, "MDK is apposed to Tregs" is indistinguishable from "MDK is
an epithelial marker in an epithelial-rich, Treg-bordering zone." The control
panel is cheap (a handful of epithelial / immune / stromal markers) and should
be a minimum requirement for LR-axis claims.

**Positioning.** This is a *method* paper: the tool (`spatialmd`) and the
benchmark are the contribution; Hashimoto [2] is the worked example showing why
the control matters. We do not claim MDK is biologically inert — only that the
*spatial-niche-axis* inference, as originally made, is not specific and is not
prognostic once composition is controlled.

---

## 5. Limitations

- The ladder needs a marker panel spanning the relevant compartments; with no
  epithelial/immune/stromal markers it cannot compute composition proxies.
- Composition proxies from bulk RNA-seq are aggregate, not single-cell, estimates
  of compartment fractions.
- coad_silu_2022 survival/EO-AO replication was blocked by the data host's
  patient-level clinical API; this should be completed on a full-access mirror
  (UCSC Xena) before the no-OS-signal claim is extended to that cohort.
- Functional (protein-level) validation of MDK localisation remains outside this
  computational scope.

---

## References

[1] Grisanti Canozo FJ, Zuo Z, Martin JF, Samee MAH. Cell-type modeling in
spatial transcriptomics data elucidates spatially variable colocalization and
communication between cell-types in mouse brain. *Cell Systems*.
2022;13(1):58-70.e5. doi:10.1016/j.cels.2021.09.004. PMID 34626538.

[2] Hashimoto R, et al. DeepCOLOR-based inference of an MDK–SDC4 immunosuppressive
niche in colorectal cancer. *EBioMedicine* 2024; 103:105102. PMID 38614865.

[3] Kojima Y, Mii S, Hayashi S, Hirose H, Ishikawa M, Akiyama M, Enomoto A,
Shimamura T. Single-cell colocalization analysis using a deep generative model.
*Cell Systems*. 2024;15(2):180-192.e7. doi:10.1016/j.cels.2024.01.007.

[4] GSE281413 — Early-onset and average-onset colorectal cancer with matched
normal colon tissues (GeoMx DSP). PMID 40791483.

[5] TCGA COAD / READ — The Cancer Genome Atlas colon / rectal adenocarcinoma.

[6] Roelands J, et al. Whole-exome and transcriptome profiling of 348 colon
cancers (Sidra-LUMC AC-ICAM). *Nat Med* 2023; 29:1495–1505. PMID 37202560
(cBioPortal: coad_silu_2022).

[7] Muramatsu T, Kadomatsu K. Midkine: a heparin-binding growth factor with
diverse functions in development, inflammation, and tumorigenesis. *J Biochem*.
2002; 132:359–371. PMID 12181444.

[8] Weckbach LT, Große Ankermann E, Peifer M, et al. Midkine acts as a
novel player in cardiovascular diseases. *Front Cardiovasc Med*. 2022; 9:1003104.
PMID 35751387.

[9] Rasoulizadeh Z, Salari AMN, Shabagi AG, et al. The multifaceted role of
midkine in gastrointestinal cancer: From biomarker to treatment.
*Cancer Treat Rev Commun* (CTARC). 2025; 46:101058.

[10] Dai LC. Midkine translocated to nucleoli and involved in carcinogenesis.
*World J Gastroenterol*. 2009; 15(4):412–416. PMC2653361. PMID 19152444.

[11] Sonobe Y, Li H, Jin S, et al. Midkine inhibits inducible regulatory T cell
differentiation by suppressing the development of tolerogenic dendritic cells.
*J Immunol*. 2012; 188(6):2602–2611. PMID 22323540.

[12] Cerezo-Wallis D, et al. Midkine rewires the melanoma microenvironment toward
a tolerogenic and immune-resistant state. *Nat Med*. 2020; 26:1666–1676.
PMID 33077955.

---

*Reproducibility.* All numbers regenerate via `python -m spatialmd.cli
selftest|demo|benchmark|validate|tcga|silu` (seeded). Outputs:
`results/tcga_bmodule.json`, `results/silu_bmodule.json`,
`results/roi_assoc_spatialmd.tsv`, `benchmark_metrics.json`,
`results/positive_example.json`, `results/calib_floor_sensitivity.json`,
`results/mdk_receptor_promiscuity.json`. 12 unit tests pass. Figures
(fig1–fig7) generated by `manuscript/gen_figures.py` at 300 dpi.
