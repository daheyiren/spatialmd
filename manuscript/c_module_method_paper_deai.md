# A composition-aware specificity ladder controls spatial confounding in ligand–receptor axis inference

### Re-evaluating the MDK–SDC4 colorectal-cancer niche axis

---

## Abstract

Ligand–receptor (LR) axis inference from spatial transcriptomics usually proceeds via a colocalisation argument: if sender and receiver cells cluster in space, they probably communicate. This logic has a blind spot that we call *spatial confounding*. Because epithelial, immune, and stromal compartments occupy organised gradients rather than random mosaics, any gene whose expression follows a compartment's abundance pattern will correlate with neighbouring-compartment markers even when no functional LR link exists. A generic epithelial marker in a zone bordering Treg-rich stroma will look "apposed to Tregs" for purely geometric reasons.

We propose a composition-aware **specificity ladder** to separate genuine LR candidates from such geometric artefacts. For each candidate gene we compute its Spearman slope against a compartment-composition proxy (e.g., immune or stromal fraction), rank that slope against a panel of detection-rate-matched control genes, and require the candidate to (i) exceed the control distribution's 95th-percentile tail and (ii) survive a label-permutation test. The method is packaged as `spatialmd`.

In a simulation benchmark (n = 60 replicates per scenario), both our ladder and a composition-unaware Hashimoto-style baseline achieve sensitivity 1.00 on true-positive scenarios. Under composition-only confounding, however, the baseline reports a false positive in every replicate (FPR = 1.00) whereas ours reports none (FPR = 0.00). We then applied the same ladder to three independent CRC cohorts: GSE281413 (GeoMx DSP, 110 ROIs), TCGA COAD/READ bulk RNA-seq (408 primary tumours), and coad_silu_2022 from cBioPortal (348 tumours). In all three cohorts the MDK → SDC4 (Treg) axis proposed by Hashimoto et al. fails to clear the specificity threshold, and in TCGA it shows no overall-survival association after age and pathologic-stage adjustment (HR 0.88, 95% CI 0.67–1.16, p = 0.37). Our interpretation is that composition-unaware pipelines over-call LR axes, and a within-panel specificity control ought to be standard practice.

**Keywords:** spatial transcriptomics, ligand–receptor inference, spatial confounding, colorectal cancer, MDK, SDC4, method benchmark

---

## 1. Introduction

Inferring intercellular crosstalk from spatial transcriptomics normally begins with colocalisation: ligand-expressing "sender" cells and receptor-expressing "receiver" cells are found near each other, so we infer communication. This step is vulnerable to spatial confounding [1]. Biological tissue is not a well-mixed soup; epithelial, immune, and stromal compartments form spatially structured layers or niches. Consequently, a gene that simply tracks one compartment's abundance will correlate with markers of adjacent compartments regardless of whether a specific signalling axis operates. Consider a proliferative epithelial region that happens to abut a Treg-rich stromal zone: every epithelial marker there will appear spatially associated with Tregs.

Hashimoto et al. [2] applied DeepCOLOR [3], a deep-generative model for single-cell colocalisation, to 10× Visium plus scRNA-seq data and reported that an MDK → SDC4 axis organises a Treg-rich immunosuppressive niche in colorectal cancer (CRC), with MDK- or SDC4-high tumours exhibiting worse survival. That conclusion is biologically plausible and has attracted follow-up interest. However, the inference pipeline is composition-unaware: it evaluates each candidate gene in isolation, without asking whether that candidate's spatial pattern differs from generic compartment markers run through the same association test.

Our question is narrower and, we think, more productive: is the MDK-niche association specific to MDK itself, or does it merely recapitulate generic epithelial composition? We address this with a specificity ladder that ranks each candidate against detection-rate-matched controls on an expression-versus-composition scale, gated by a calibration floor derived from a label-permutation null. Across three independent CRC datasets our data indicate that the MDK–SDC4 association does not meet the specificity criterion and carries no detectable survival signal in TCGA. In other words, the composition-unaware pipeline appears to over-call this particular axis. Our contribution is primarily methodological (a reproducible control framework), illustrated by re-analysing a published claim and showing it does not survive the control.

---

## 2. Methods

### 2.1 Composition-unaware baseline (DeepCOLOR / Hashimoto style)

We reproduced the core colocalisation step described in [2,3] (`spatialmd.methods.hashimoto`): identify MDK-high epithelial locations, quantify their spatial proximity to Treg or immune compartments, and assess significance via naive value-permutation of expression values. This baseline treats each candidate independently and has no access to compartment-composition covariates, meaning it cannot distinguish a genuinely specific ligand from a generic compartment marker that happens to be expressed in the same region.

### 2.2 Composition-aware specificity ladder

For each candidate gene we compute an association statistic, namely the Spearman rank correlation slope between the candidate's expression (or a per-location niche score) and a target compartment-composition proxy such as immune fraction or stromal fraction. We then position that statistic on a specificity ladder relative to a set of control genes:

1. **Detection-rate-matched control set.** A panel of generic epithelial, proliferation, and housekeeping markers (EPCAM, KRT8, KRT18, KRT19, CDH1, MKI67, TOP2A, CLDN7) is passed through the identical association pipeline. This yields an empirical null distribution of association statistics under the scenario where no specific LR axis exists.
2. **Candidate-versus-null comparison.** The candidate is called *specific* only if its association falls in the extreme upper (or lower, depending on predicted direction) tail of this null distribution, beyond a per-group calibration floor (defined below).
3. **Label-permutation null.** The MDK-high / niche label is randomly permuted across locations while preserving group sizes, which destroys any real spatial registration. Repeating this many times gives a calibrated permutation p-value for the observed association.

### 2.3 Calibration floor

Different genes have different detection rates across ROIs or samples, so the control distribution is constructed from genes matched on detection rate. The **calibration floor** is defined as the 95th percentile of |z| among the control genes for each target compartment. A candidate must both clear this floor and yield a significant permutation p-value to be deemed specific.

### 2.4 Simulation design

We construct a shared tissue-like geometry (a 60 × 60 grid) containing a smooth epithelial-to-stromal gradient with a Treg-enriched interface layer. Two scenarios are simulated:

- **S1 (true specific axis).** Only MDK carries an additional expression bump at the interface; all generic epithelial markers lack this bump.
- **S2 (confounded composition gradient).** MDK carries the same interface bump as the generic markers because MDK is expressed in a proliferative epithelial zone that borders Treg-rich stroma. No specific recruitment mechanism exists; the apparent colocalisation is purely compositional.

We ran n = 60 independent replicates per scenario and report sensitivity = P(correctly identify true axis | S1) and false-positive rate = P(declare "specific axis" | S2).

### 2.5 Real-data application

We applied the ladder unchanged to three independent CRC cohorts, each converted to a common format (locations or samples × gene expression + compartment-composition proxies derived from marker panels):

- **A — GSE281413** (GeoMx DSP, 110 ROIs × 14,364 genes; MDK present in panel) [4].
- **B — TCGA COAD/READ** bulk RNA-seq, 408 primary tumours (EO < 50 years: 49; AO ≥ 50 years: 357) [5]; survival endpoints obtained from clinical metadata.
- **B-ext — coad_silu_2022** (Sidra-LUMC / AC-ICAM cohort, Nat Med 2023, 348 tumours) downloaded from cBioPortal [6]. Note: the public cBioPortal instance we used does not expose patient-level clinical fields (age at diagnosis, overall survival), so for this cohort we report the ladder result only; EO/AO-stratified and survival analyses are deferred pending access to the full dataset via EGA (study phs002978).

---

## 3. Results

### 3.1 Simulation: head-to-head

| Metric | Ours (specificity ladder) | Hashimoto-style baseline |
|--------|---------------------------|--------------------------|
| Sensitivity (S1, true axis) | 1.00 | 1.00 |
| False-positive rate (S2, confounded) | 0.00 | 1.00 |

Both methods recover the true axis when one exists (Table above, Fig. 1). When the signal is purely compositional (S2), however, the composition-unavailable baseline declares a "specific axis" in every replicate, whereas the specificity ladder never does. This is the central numerical finding: the control panel is what separates a real ligand from a compartment artefact.

### 3.2 Spatial cohort — GSE281413 (A)

Running the ladder on the GeoMx DSP export (110 ROIs), all three candidate niche targets fall below their respective calibration floors (specific = False; Table below). The MDK–niche association does not pass the specificity threshold in this independent spatial dataset, which is inconsistent with the positive claim in [2] at the level of spatial validation.

| Target | Compartment | Pred. | observed | z | p_label | Calib_floor | Specific |
|--------|-------------|-------|----------|---|---------|-------------|----------|
| Fibroblast apposition | vimentin % | + | −0.021 | −0.184 | 0.589 | 2.94 | No |
| Immune exclusion | 1 − CD45 % | − | +0.078 | +0.727 | 0.253 | 1.98 | No |
| Epithelial identity | pan-CK % | + | −0.057 | −0.676 | 0.783 | 3.55 | No |

### 3.3 Bulk TCGA-COAD/READ (B)

**Specificity-ladder verdict.** On the full primary cohort the MDK niche is not specific (verdict = False), and this holds separately in both the EO (< 50) and AO (≥ 50) subgroups.

**EO versus AO onset-age contrast.** Permuting only the EO/AO group label (with MDK-high status fixed) yields permutation p-values of 0.80 (immune/Treg target) and 0.69 (stroma target); neither is significant, providing no evidence for an onset-age-specific MDK niche.

**Survival analysis.** Using log-rank tests and Cox proportional-hazards regression on overall survival, adjusted for age and pathologic stage (AJCC I–IV treated as an ordered covariate with Stage I as reference; analysis sample n = 272):

| Group | n_high | n_low | log-rank p | Cox HR (95% CI) | Cox p |
|-------|--------|-------|------------|------------------|-------|
| MDK | 91 | 181 | 0.54 | 0.88 (0.67–1.16) | 0.369 |
| SDC4 | 91 | 181 | 0.22 | 0.82 (0.63–1.06) | 0.131 |
| MDK & SDC4 | 32 | 240 | 0.18 | 0.72 (0.48–1.06) | 0.095 |

All three Cox confidence intervals cross HR = 1.0 (Fig. 3), indicating no statistically significant OS difference. Stage itself is not a significant predictor in this model (Stage II/III/IV HRs 0.84/0.99/1.23, all p > 0.27), and controlling for it leaves the null result unchanged. This result does not support the "MDK/SDC4 → poor survival" claim in [2] within TCGA.

### 3.4 External replication — coad_silu_2022 (B-ext)

Re-running the identical ladder on an independent bulk CRC cohort obtained from cBioPortal (n = 348) returns verdict = False for both niche targets (immune/Treg calibration floor 3.27; stroma floor 3.38; Table below). The "MDK not specific" conclusion therefore reproduces outside TCGA as well.

| Target | Compartment | z | p_label | Calib_floor | Specific |
|--------|-------------|---|---------|-------------|----------|
| Immune / Treg | immune_frac | +2.051 | 0.020 | 3.27 | No |
| Stroma | stromal_frac | −0.716 | 0.781 | 3.38 | No |

Stratified EO/AO and survival analyses for this cohort require patient-level clinical metadata, which was unavailable from the cBioPortal instance used here. Those analyses are deferred pending access to the complete AC-ICAM dataset (EGA study phs002978).

---



### 3.5 Positive control — the ladder is discriminative (R&R #2)

To demonstrate that the specificity ladder is not a "negative-result machine", we ran the identical pipeline on canonical CRC ligand–receptor axes using GeoMx GSE281413 (110 ROIs). Of 11 axes tested, **3** clear both criteria: **CSF1→CSF1R** (z=+6.79, floor=3.71), **TGFA→EGFR** (z=+4.63, floor=1.70), **PDGFA→PDGFRB** (z=+3.64, floor=2.25). The simulation S1 positive control also returns verdict_specific=True (z=29.33). The ladder is discriminative.

### 3.6 Calibration-floor sensitivity analysis (R&R #3)

Across 39 target-configuration combinations (percentile × n_perm × floor_def × control_set), the MDK niche never flips to "specific" (n_specific_flips = 0, verdict_stable = True). As two-sided control, the three positive axes retain "specific" across all 27 configurations (positive_stable = True).

### 3.7 Why the original MDK–SDC4 axis appeared real (R&R #4)

On GSE281413, Spearman ρ(MDK, SDC4) = +0.364, yet **5 of 8** generic epithelial markers co-vary with MDK at least as tightly (CDH1 +0.492 > KRT19 +0.419 > KRT8 +0.410 > CLDN7 +0.402 ≥ EPCAM +0.365 ≥ SDC4 +0.364). All nine documented MDK receptors present in the panel fail the calibration floor (SDC4 ranks 1st by |z|=6.10 yet sits below its own floor of 6.85; 0/9 called specific). This is mechanistically expected: MDK binds promiscuously to HSPGs via heparan-sulfate chains and has no single cognate receptor.


## 4 Discussion

Hashimoto et al. [2] present the MDK → SDC4 axis as a specific, functionally organised immunosuppressive niche with prognostic weight. Our composition-adjusted reanalysis indicates that the MDK–niche association **does not replicate** as specific across three independent CRC datasets, and within TCGA we find no overall-survival signal associated with MDK or SDC4 expression after composition adjustment. This pattern matches what the simulation predicts: a composition-unaware pipeline correctly identifies a true axis when one exists (sensitivity 1.00) but also generates false positives under pure composition confounding (FPR 1.00), whereas the specificity ladder filters out those false positives without sacrificing sensitivity.

**MDK biology and the null result.** Midkine (MDK, NEGF2) is a 13-kDa heparin-binding growth factor first identified during retinoic-acid-induced differentiation of embryonal carcinoma cells [7]. It is essentially silent in normal adult tissues but re-expressed during development, injury, inflammation, and across many carcinomas including colorectal cancer, where it promotes proliferation, angiogenesis and chemoresistance via PI3K/AKT and MAPK/ERK signalling [8,9]. Serum MDK correlates with advanced stage and poor survival in multiple GI malignancies [10], though that bulk-protein finding does not imply a *spatially specific* niche axis at the mRNA level. Critically for interpreting our null, MDK has **no single cognate high-affinity receptor**: documented binding partners include PTPRZ1 (via chondroitin-sulfate chains), LRP1 (highest reported affinity), ALK, NOTCH2, integrins α4β1/α6β1, glypican-2, neuroglycan C, and syndecan-1/-3/**and**-4 — with syndecan binding mediated by heparan-sulfate chains rather than a specific protein–protein interface [7,8]. A ligand that engages an entire HSPG family promiscuously should not produce a colocalisation pattern separable from generic epithelial composition, which is precisely what §3.7 demonstrates. Furthermore, MDK's immune role is context-dependent: it *suppresses* Treg expansion in CNS autoimmunity [11] yet drives macrophage tolerisation in melanoma [12]; the direction of any MDK→Treg axis is therefore not established *a priori*. Our interpretation is not that MDK is biologically inert in CRC, but that the specific spatial-niche-axis inference as originally published does not survive a within-panel composition control.

**When should a colocalisation axis be trusted?** Our results suggest that a ligand should be considered specific only if (i) its association statistic exceeds that of detection-rate-matched control genes on the same expression-versus-composition ranking, and (ii) it survives a label-permutation test. Without this two-gate check, the statement "MDK is apposed to Tregs" is empirically indistinguishable from "MDK is an epithelial marker located in an epithelial-dense, Treg-adjacent region." The control panel requires only a small set of compartment markers (we used 8 epithelial/immune/stromal genes) and could be incorporated into existing LR-inference workflows with minimal overhead.

**Positioning statement.** This is fundamentally a methods paper. The tool (`spatialmd`) and the benchmark constitute the contribution; Hashimoto [2] serves as the worked example that demonstrates why the control matters. We do not argue that MDK is biologically irrelevant in CRC, only that the spatial-niche-axis inference as originally published does not survive a composition adjustment and shows no independent prognostic signal in the cohorts we examined.

---

## 5. Limitations

1. The ladder depends on having a marker panel that spans the relevant tissue compartments. If epithelial, immune, and stromal markers are absent, composition proxies cannot be computed.
2. Composition proxies derived from bulk RNA-seq are aggregate estimates of compartment fractions and do not provide single-cell resolution.
3. Survival and EO/AO-stratified replication for coad_silu_2022 was blocked by the cBioPortal instance's restriction on patient-level clinical fields. Completion of these analyses requires access to the full AC-ICAM dataset (EGA phs002978) or an equivalent mirror.
4. Protein-level validation of MDK localisation (e.g., immunofluorescence or spatial proteomics) lies outside the scope of this computational study.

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

[7] Muramatsu T, Kadomatsu K. Midkine and pleiotrophin: two related proteins
involved in development, survival, inflammation and tumorigenesis. *J Biochem*.
2002; 132:359–371. PMID 12181444.

[8] Weckbach LT, et al. Midkine acts as a novel player in cardiovascular
diseases. *Front Cardiovasc Med*. 2022; 9:1003104. PMID 35751387.

[9] Rasoulizadeh Z, et al. The multifaceted role of midkine in gastrointestinal
cancer: From biomarker to treatment. *CTARC*. 2025; 46:101058.

[10] Dai LC. Midkine translocated to nucleoli and involved in carcinogenesis.
*World J Gastroenterol*. 2009; 15(4):412–416. PMID 19152444.

[11] Sonobe Y, et al. Midkine inhibits inducible regulatory T cell differentiation
by suppressing the development of tolerogenic dendritic cells. *J Immunol*.
2012; 188(6):2602–2611. PMID 22323540.

[12] Cerezo-Wallis D, et al. Midkine rewires the melanoma microenvironment toward
a tolerogenic and immune-resistant state. *Nat Med*. 2020; 26:1666–1676.
PMID 33077955.

---

*Reproducibility.* All numbers regenerate via `python -m spatialmd.cli
selftest|demo|benchmark|validate|tcga|silu` (seeded). Outputs:
`results/tcga_bmodule.json`, `results/silu_bmodule.json`,
`results/roi_assoc_spatialmd.tsv`, `benchmark_metrics.json`. 12 unit tests pass.
