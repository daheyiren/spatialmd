# C module — methodology benchmark design (manuscript-facing)

**Goal (per journal strategy).** Publish in *Briefings in Bioinformatics*
(1-zone sprint) / *Bioinformatics* (2-zone floor). The C module is the
**methodological benchmark** that earns entry: a packaged, reproducible tool
(`spatialmd`) that shows *why* composition-unaware spatial colocalisation
pipelines (DeepCOLOR / Hashimoto 2024) produce false-positive ligand–receptor
axes, and *how* a specificity-ladder + detection-rate-matched null corrects
them.

**Positioning.** Not a wet-lab mechanism paper; a *method* paper. The tool is
the contribution; the benchmark is the evidence; B (TCGA) and A (GSE281413)
are independent applications that demonstrate it on real data.

---

## 1. The problem statement

Spatial transcriptomics papers increasingly infer ligand–receptor axes from
"colocalisation" of ligand-expressing sender cells and receptor-expressing
receiver cells. This is prey to **spatial confounding**: because cell-type
composition varies smoothly across tissue, any marker that tracks a
compartment will *appear* to colocalise with the neighbouring compartment.
Without a within-panel specificity control, a generic epithelial marker is
indistinguishable from a specific ligand.

## 2. The two methods compared

- **Baseline (composition-unaware)** — `methods/hashimoto.py`, a faithful
  re-implementation of the DeepCOLOR colocalisation step: identify MDK-high
  epithelial locations, measure their Treg colocalisation, assess with a
  naive value permutation. (See `docs/hashimoto2024_method.md`.)
- **Ours (composition-aware)** — `methods/ours.py`: specificity ladder
  (candidate slope vs composition ranked against detection-matched controls)
  + per-target label-permutation null + calibration floor from control genes.
  Verdict = candidate must sit in the tail of the control distribution.

## 3. Simulation design (`sim/benchmark.py`)

Shared tissue geometry: a smooth epithelial→stromal gradient with a
Treg-rich interface (a 60×60 field; `epi_frac = 1−g`, `immune_frac = g`,
`treg_density = clip(g + 0.5·bump, 0, 1)`, `bump = exp(−((g−0.5)/0.12)²)`).

- **S1 — true specific ligand axis.** Only MDK carries an extra interface
  bump: MDK-high epithelium is *specifically* the subset apposed to Tregs.
  Generic epithelial / proliferation markers (KRT8, EPCAM, MKI67, TOP2A,
  CDH1) do **not** carry the bump.
- **S2 — confounded composition gradient.** MDK **and** the generic markers
  all carry the same bump (MDK is expressed in a proliferative epithelial
  zone that merely *borders* a Treg-rich stroma). No specific
  ligand–receptor recruitment — the apparent "MDK-high epithelium ↔ Treg"
  colocalisation is shared by every epithelial marker.

Candidate niche targets: (i) MDK-high epithelium apposed to Tregs
(`treg_density`), (ii) apposed to stroma (`immune_frac`).

## 4. Metrics

Over `n` replicates of S1 and S2:
- **sensitivity** = P(correctly flag | S1)
- **false-positive rate** = P(call "specific axis" | S2)

A useful method needs high sensitivity **and** low false-positive rate.

## 5. Results (executable; see `benchmark_metrics.json`)

| Metric | Ours | Hashimoto baseline |
|--------|------|--------------------|
| Sensitivity (S1) | **1.00** | **1.00** |
| False-positive (S2) | **0.00** | **1.00** |

Both detect the true axis. Under confounding the baseline false-positives on
**every** replicate; ours flags **none** as specific. This is the headline
result of the C module.

## 6. Real-data applications (B + A)

- **A — GSE281413 deep dive (spatial demo).** `validate` on the real GeoMx
  export (110 ROIs × 14,364 genes; MDK in panel): our method reports the
  MDK–niche association is **not specific** (all three targets below the
  calibration floor). This is the cautionary counterexample to Hashimoto's
  positive claim and demonstrates the tool on independent data. Output:
  `results/roi_assoc_spatialmd.tsv`.
- **B — TCGA-COAD/READ (independent validation).** Apply the *same* ladder to
  bulk TCGA expression, treating each primary tumour as a "location" with
  estimated compartment-composition proxies (epi/immune/stromal_frac from
  marker panels) — the identical data shape consumed by `ours.run_ours`.
  - *Cohort.* TCGA COAD+READ primary tumours, n=408 (EO<50: 49; AO>=50: 357).
  - *Specificity-ladder verdict.* **False** (MDK niche not specific) on the
    full primary cohort, and **False** in both the EO(<50) and AO(>=50)
    subgroups — MDK tracks generic epithelial composition, with no
    compartment-specific signal.
  - *EO vs AO contrast.* Permuting only the EO/AO label (MDK-high fixed):
    perm_p = 0.80 (immune/Treg target) and 0.69 (stroma target) →
    non-significant; no onset-age-specific MDK niche. Consistent with the
    GSE281413 (A) negative result.
  - *Survival.* MDK-high / SDC4-high vs low, overall survival (log-rank +
    age-adjusted Cox; `results/tcga_bmodule.json`):

    | Group | n_high | n_low | log-rank p | Cox HR (95% CI) | Cox p |
    |-------|--------|-------|-----------|-----------------|-------|
    | MDK   | 91 | 181 | 0.54 | 0.91 (0.70-1.18) | 0.48 |
    | SDC4  | 91 | 181 | 0.22 | 0.82 (0.63-1.07) | 0.15 |
    | MDK&SDC4 | 32 | 240 | 0.18 | 0.75 (0.51-1.11) | 0.15 |

    Every Cox CI crosses 1.0 → **no significant OS difference**, directly
    contradicting Hashimoto (2024)'s "MDK/SDC4 -> poor OS" assertion.
  - *External replication (cBioPortal `coad_silu_2022`, Nat Med 2023, n=348).*
    Re-running the **same** ladder on an independent bulk CRC cohort fetched
    from cBioPortal yields **verdict = False** for both niche targets
    (immune/Treg calib_floor 0.057; stroma 0.082) — the "MDK not specific"
    conclusion reproduces *outside* TCGA. NOTE: this cBioPortal instance blocks
    patient-level clinical (age / OS) via every API route, so the EO/AO split
    and survival replication are deferred to a user-machine run (or UCSC Xena).
    Output: `results/silu_bmodule.json`.
  - *Takeaway.* On real bulk TCGA, the composition-aware ladder reproduces the
    A-module conclusion (MDK/SDC4 = generic epithelial / confounded, not a
    specific niche axis) and **additionally disconfirms the survival claim**,
    strengthening the method paper's external evidence that composition-unaware
    LR-axis inference over-calls. Output: `results/tcga_bmodule.json`
    (full_assoc / verdict / contrast / survival).

## 7. Manuscript outline (C module)

1. Introduction — spatial confounding in LR-axis inference.
2. Methods — both pipelines; the specificity ladder + calibration floor.
3. Simulation — S1/S2 design + metrics (head-to-head table / ROC-style panel).
4. Real data — A (GSE281413, not specific) and B (TCGA, not specific; no OS signal).
5. Discussion — when to trust a colocalisation axis; the control-panel
   requirement; limitations (needs a marker panel spanning compartments).

## 8. Reproducibility

All seeded (`numpy.random.default_rng`). `python -m spatialmd.cli
selftest|demo|benchmark|validate` regenerate every number. 12 unit tests in
`tests/` pass.
