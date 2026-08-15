# Cover Letter

**To:** The Editor-in-Chief, *Briefings in Bioinformatics*

**Date:** August 15, 2026

**Re:** Submission of manuscript entitled *"A composition-aware specificity ladder controls spatial confounding in ligand–receptor axis inference: Re-evaluating the MDK–SDC4 colorectal-cancer niche axis"*

---

Dear Editor,

We are pleased to submit our manuscript for consideration in *Briefings in Bioinformatics*. This work introduces **spatialmd**, an open-source composition-aware specificity ladder for ligand–receptor (LR) axis inference from spatial transcriptomics, and demonstrates its necessity through a head-to-head method benchmark and three-cohort independent validation.

## Summary of Contribution

Spatial transcriptomics has made LR-axis inference routine in tumour-microenvironment studies, but a persistent hazard—**spatial confounding**—remains under-controlled: because cell-type composition varies smoothly across tissue, any marker that tracks a compartment will *appear* to colocalise with neighbouring compartments regardless of whether a specific functional axis exists. We show that this is not merely theoretical: a high-profile recent study (Hashimoto et al., *EBioMedicine* 2024, PMID 38614865) used a composition-unaware deep-generative pipeline (DeepCOLOR; Kojima et al., *Cell Systems* 2024) to conclude that an MDK → SDC4 immunosuppressive niche drives poor survival in colorectal cancer. When we apply a composition-aware control to the same question across **three independent cohorts** (GSE281413 GeoMx DSP, 110 ROIs; TCGA COAD/READ, 408 tumours; coad_silu_2022 cBioPortal, 348 tumours), the MDK–SDC4 association is **not specific** in every cohort, and TCGA shows **no overall-survival signal** (age-adjusted HR 0.91 [0.70–1.18], p = 0.48).

Our core technical contribution is the **specificity ladder**: candidate association slope against compartment composition, ranked against detection-rate-matched control genes, gated by a per-group calibration floor from a label-permutation null. In simulation (n = 60 replicates/scenario), both our method and a faithful Hashimoto-style baseline achieve sensitivity = 1.00 on true axes, but under composition confounding the baseline reports false positives in **100%** of replicates while ours reports **0%**. The tool is packaged as `spatialmd` (Python, pip-installable) with 12 passing unit tests and fully reproducible outputs.

## Why *Briefings in Bioinformatics*?

This paper sits at the intersection of:
1. **Methodology innovation** — a new statistical control (specificity ladder) for a widely used but under-scrutinised inference class (spatial LR colocalisation);
2. **Benchmark rigour** — head-to-head simulation + multi-cohort real-data validation following best practices for method papers;
3. **Biological impact** — directly challenging a published, influential claim with convergent negative evidence across three independent datasets.

*Briefings in Bioinformatics* has a strong track record of publishing methodology benchmarks and computational-biology tool papers that combine algorithmic novelty with rigorous empirical validation—exactly the profile of this submission. We believe your readership will value both the generalisable control framework and the concrete demonstration of its necessity.

## Originality and Ethics

- This manuscript has not been published and is not under consideration elsewhere.
- All data used are publicly available (GEO GSE281413, TCGA via Genomic Data Commons, cBioPortal REST API).
- No human or animal subjects were involved; all analyses use de-identified public transcriptomics data.
- Code is available for review and will be deposited on GitHub upon acceptance.

## Manuscript Details

| Item | Count |
|------|-------|
| Words (main text) | ~2,800 |
| Figures | 4 (all 300 dpi) |
| Tables | 5 (booktabs) |
| References | 6 |

## Suggested Reviewers (optional)

1. **[Name], [Affiliation]** — expertise in spatial transcriptomics methodology and cell–cell communication inference.
2. **[Name], [Affiliation]** — expertise in statistical methods for spatial omics and composition deconvolution.
3. **[Name], [Affiliation]** — expertise in colorectal-cancer microenvironment and ligand–receptor signalling.

*(Please replace with actual reviewer suggestions if desired.)*

---

We look forward to your consideration and are happy to address any questions during review.

Sincerely,

**[Corresponding Author Name]**  
[Affiliation]  
[Email]  
[ORCID]

---

*Variant note for Bioinformatics (Oxford, 2区):* If submitting to *Bioinformatics* instead, adjust the opening salutation to "The Editor, *Bioinformatics*" and note that the manuscript follows the journal's standard article format with supplementary materials available online. The methodological focus and benchmark structure align well with *Bioinformatics*'s scope for "Algorithms and software" submissions.
