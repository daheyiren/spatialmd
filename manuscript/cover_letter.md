# Cover Letter

**To:** The Editor-in-Chief, *Bioinformatics* (Oxford University Press)
**Manuscript type:** Original Paper
**Title:** A composition-aware specificity ladder controls spatial confounding in ligand–receptor axis inference — Re-evaluating the MDK–SDC4 colorectal-cancer niche axis

Dear Editor,

We submit our Original Paper introducing a **composition-aware specificity ladder**, a reproducible control for ligand–receptor (LR) axis inference from spatial transcriptomics, and applying it to re-evaluate a highly cited colorectal-cancer (CRC) niche claim.

**Biological value.** Spatial transcriptomics has made LR inference routine, yet it is routinely confounded by cell-type composition: any gene whose expression tracks a compartment will *appear* colocalised with the neighbouring compartment without a within-panel control. We show that the influential MDK→SDC4 (Treg) immunosuppressive niche axis reported by Hashimoto et al. (EBioMedicine 2024) **does not survive a within-panel specificity control** — it is not specific in any of three independent CRC cohorts (GeoMx DSP GSE281413, 110 ROIs; bulk TCGA COAD/READ, 408 tumours; external cBioPortal coad_silu_2022, 348 tumours) and carries no age- and stage-adjusted overall-survival signal in TCGA (HR 0.88 [0.67–1.16], p = 0.37). Mechanistically, MDK binds promiscuously to the heparan-sulfate proteoglycan family, so no single receptor should cleanly separate from the others — exactly what the data show (0/9 documented MDK receptors specific).

**Methodological contribution.** Our ladder ranks a candidate's association slope against detection-rate-matched control genes and applies a per-group calibration floor from a label-permutation null. In a head-to-head simulation, both our method and a faithful composition-unaware (DeepCOLOR/Hashimoto-style) baseline detect the true axis (sensitivity 1.00), but under composition confounding the baseline calls a false axis in **100%** of replicates versus **0%** for ours. The ladder is discriminative (it correctly recovers three genuine CRC axes on real data) and robust to floor parameters (39 configurations, 0 flips). This directly answers the journal's call for methods that *seriously validate and change the biological conclusion*.

**Data and code.** All results use real biological data and regenerate from a seeded command-line interface; 12 unit tests pass. The software (**spatialmd**) is freely available (MIT), with a Zenodo-archived versioned snapshot, demo data, and documentation.

We believe this work fits *Bioinformatics*'s scope — a new computational method, validated on real data, that corrects a published finding and provides the community with a minimum control for LR inference. We declare no competing interests.

Sincerely,
[Author names, affiliations, correspondence]
