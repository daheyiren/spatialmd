# Hashimoto 2024 — method & core claims (reference for the benchmark)

**Citation**
Hashimoto M, Kojima Y, Sakamoto T, Ozato Y, Nakano Y, Abe T, … Mimori K.
*Spatial and single-cell colocalisation analysis reveals MDK-mediated
immunosuppressive environment with regulatory T cells in colorectal
carcinogenesis.* **EBioMedicine** 103:105102 (May 2024).
doi:10.1016/j.ebiom.2024.105102 · PMID **38614865** · PMCID PMC11121171.
(Lancet-family journal; IF ≈ 9.7, Q1.)

**Our reuse cohort**
GSE281413 (PubMed 40791483; DDBJ PRJDB16055/DRP011478) — an *independent*
GeoMx DSP cohort from the same group, **not** the Hashimoto study itself:
3 early-onset (EO) + 3 average-onset (AO) CRC + matched normal colon.

---

## What they did (method)

1. **Spatial transcriptomics** — 10× Genomics **Visium** on 6 CRC specimens:
   5 early carcinoma-in-adenomatous-polyp (adenoma + carcinoma in one block)
   + 1 advanced CRC. Both fresh-frozen and FFPE. A colorectal pathologist
   labelled every spot as normal / adenoma / carcinoma.
2. **Single-cell RNA-seq** — integrated public dataset **GSE132465**
   (63,689 cells from 33 samples: 23 carcinoma + 10 normal).
3. **DeepCOLOR** — a **variational-autoencoder (VAE) deep-generative model**
   that (a) projects scRNA-seq cells onto the spatial grid, (b) builds a
   **colocalisation network** of cell types, and (c) infers
   **ligand–receptor (LR) communication** from the *spatial proximity of
   inferred cell types* combined with LR-pair expression databases.
4. **Wet-lab validation** — RKO (MDK knock-down) / MT-2 Treg-like
   (SDC4 knock-down) Transwell migration; recombinant MDK rescue; IHC/IF for
   MDK·FOXP3·SDC4; mouse subcutaneous tumours.
5. **Clinical** — 137-patient cohort + TCGA: MDK/SDC4-high ⇔ poor OS
   (own HR ≈ 3.09, p = 0.011; TCGA HR ≈ 2.41).

## Core claim

> CRC epithelial cells secrete **MDK**, which binds **SDC4** on Tregs and
> recruits them to the adenoma–carcinoma interface, building an
> immunosuppressive niche that drives early immune escape. MDK/SDC4 is an
> early diagnostic marker and a therapeutic target.

Key quantitative findings: 87.2 % of MDK-high carcinoma epithelial cells
colocalise with Tregs; SDC4 is the highest Treg-expressed MDK-receptor
candidate; MDK is an independent prognostic factor from Tis/T1 onwards.

---

## Why it is vulnerable to spatial confounding (our critique)

The DeepCOLOR colocalisation "axis" is inferred from **spatial proximity of
compositional cell types** + co-expression. It does **not** explicitly
control for compartment-composition confounds:

- A spot/cell typed "epithelial" is *defined* by high epithelial fraction.
  If MDK expression simply **tracks general epithelial composition** (a
  generic epithelial / proliferation marker), then "MDK-high epithelial
  cells are near Tregs" is largely a restatement of the fact that epithelial
  regions border a Treg-rich stroma — *not* evidence of a specific MDK→SDC4
  recruitment.
- The paper **singles out MDK** and does **not** benchmark its
  colocalisation against a panel of generic epithelial / proliferation
  markers (KRT8, EPCAM, MKI67, TOP2A, CDH1). Without that ladder, a
  confounded signal is indistinguishable from a specific one.
- The statistical assessment is a **naive permutation** that shuffles
  expression values across locations, destroying spatial structure but
  leaving the composition gradient intact — so any spatially patterned gene
  (confounded or not) is declared significant.

Our `spatialmd.methods.hashimoto` re-implements exactly this pipeline
(identification of MDK-high epithelial locations → Treg colocalisation →
naive value permutation). It reproduces the behaviour: it flags the axis
whenever MDK is spatially patterned, including the **S2 confounded** case.

## How our benchmark maps onto it

| Step | Hashimoto / DeepCOLOR | Ours (`spatialmd.methods.ours`) |
|------|----------------------|---------------------------------|
| Mark "MDK-high epithelium" | top-decile MDK in epithelial locations | same |
| Infer axis | colocalisation with Tregs (no composition control) | same statistic **+** specificity ladder vs detection-matched controls |
| Null / significance | naive value permutation (structure only) | label-permutation **+** calibration floor from control genes |
| Confounded S2 verdict | **axis detected (false positive)** | **not specific (withheld)** |

See `docs/c_module_benchmark.md` and `sim/benchmark.py` for the executable
head-to-head (ours FPR = 0.00 vs Hashimoto FPR = 1.00 at 100 % sensitivity).
