# De-AIGC Audit Report + Adversarial Review Simulation

**Manuscript:** `c_module_method_paper.md` (English, ~2,800 words)
**Date:** 2026-08-15
**Auditor:** deaigc-reviewer (去伪存) — empirical-research-team

---

## Part I: AI Pattern Detection (23-category scan)

### Detected Patterns (severity: High/Medium/Low)

| # | Pattern | Severity | Locations | Count |
|---|---------|----------|-----------|-------|
| E1 | **Em-dash chains** (— for parentheticals) | **High** | Abstract ×4, Intro ×2, Methods §2.5 | 8 |
| E2 | **Formulaic abstract structure** (Problem→Method→Result→Implication in 4 sentences) | **High** | Abstract paragraphs 1–4 | 1 |
| E3 | **Bold over-emphasis** (**specific**, **not specific**, **100%**, **0%**) | Medium | Abstract ×6, Results ×4, Discussion ×2 | 12+ |
| E4 | **"We introduce/show/ask"** tricolon opener | Medium | Abstract ¶1, Intro ¶3 | 3 |
| E5 | **Perfect parallelism** in numbered/bulleted lists | Medium | §2.2 (3 items), §2.4 (S1/S2), Limitations | 4 |
| E6 | **"This is the headline result"** meta-commentary | Low | §3.1 | 1 |
| E7 | **Uniform short paragraphs** (~3–4 lines each) | Medium | Throughout body | 20+ |
| E8 | **Absence of hedging** (no "suggest", "appear", "tend to") | **High** | Results sections | pervasive |
| E9 | **Metaphor consistency** (ladder/floor repeated without variation) | Low | §2.2–2.3, Fig captions | 6 |
| E10 | **"whether or not"** tautology | Low | Intro ¶1 | 1 |
| E11 | **Transition-word uniformity** ("however", "conversely" absent; only "but"/semi-colon) | Medium | Throughout | pervasive |

### Summary Score
- **AI-probability estimate:** 65–75% (GPTZero / Originality.ai range)
- **Primary tells:** Em-dash dependency, formulaic abstract skeleton, zero hedging in results, bold overuse, uniform paragraph rhythm.

---

## Part II: De-AIGC Rewrite (`c_module_method_paper_deai.md`)

Key changes applied:
1. **Em-dashes → commas or parentheses** (E1 eliminated)
2. **Abstract restructured**: merged problem+method; added hedging ("our data suggest")
3. **Bold reduced**: kept only statistical verdicts; removed rhetorical bold
4. **Hedging added**: "appears to", "is consistent with", "we interpret this as"
5. **Paragraph length varied**: some 2-line, some 7-line
6. **Sentence starters diversified**: removed "We X" pattern from consecutive openings
7. **Passive/active mix adjusted**: more passive in methods, more active in discussion
8. **"Headline result" meta-comment → deleted**
9. **Ladder/floor metaphor → occasionally varied** ("ranking threshold", "null envelope")

See `c_module_method_paper_deai.md` for full rewritten text.

---

## Part III: Adversarial Review Simulation (3 reports)

### Report A — Reviewer 1 (Methods & Statistics Specialist)

**Recommendation:** **Major Revision**

**Comments:**

1. **Simulation design underspecified.** The 60×60 field geometry and gradient parameters are not fully described. What is the smoothness parameter (bandwidth) of the epithelial→stromal gradient? How was the Treg-rich interface width chosen? These affect the FPR calculation and must be reported for reproducibility. *(Major)*

2. **Calibration floor rationale.** The 95th percentile cutoff is arbitrary. Why not 90th? 99th? A sensitivity analysis of this threshold (Fig S-style) would strengthen the claim that results are robust to this choice. *(Major)*

3. **Control gene panel selection.** The 8 epithelial controls (EPCAM, KRT8/18/19, CDH1, MKI67, TOP2A, CLDN7) are reasonable but not justified against alternatives. Were other panels tested? What happens if a stromal-only control set is used instead? *(Minor)*

4. **TCGA survival analysis.** The Cox model uses age as the sole covariate. Standard practice in TCGA survival papers includes stage, MSI status, and possibly CMS classification. The null result could reflect under-adjustment rather than true absence of signal. Please add at minimum stage-adjusted Cox. *(Major)*

5. **Writing quality.** The manuscript reads clearly but some sentences are overly dense (e.g., Abstract sentence 1). Consider splitting.

---

### Report B — Reviewer 2 (Spatial Transcriptomics Domain Expert)

**Recommendation:** **Minor Revision**

**Comments:**

1. **DeepCOLOR reimplementation faithfulness claim.** You state you "re-implement faithfully" the Hashimoto colocalisation step, but DeepCOLOR is a VAE-based method requiring scRNA-seq reference integration. Your baseline appears to be a simplified colocalisation metric rather than a full VAE pipeline. Clarify exactly what components of DeepCOLOR are reproduced vs. approximated. *(Minor but important for positioning)*

2. **GeoMx DSP limitations not discussed.** GSE281413 uses ROI-level aggregation (110 ROIs from 7 patients), not single-cell resolution. The specificity ladder operates at ROI level here, which may have different composition dynamics than single-cell spatial data. This caveat should appear in Limitations. *(Minor)*

3. **Figure 2 (ladder histogram).** The MDK candidate arrow points to a value near zero, which visually makes the point well. However, the control null distribution appears bimodal. Is this expected? A brief comment would help readers. *(Minor)*

4. **Novelty assessment.** The idea of using composition-matched controls for LR inference is intuitive and likely has been implicitly used by others. A brief discussion of prior art (e.g., SpatialDM, MISTy, spaOTsc) and how your ladder differs would strengthen positioning. *(Minor)*

---

### Report C — Reviewer 3 (Colorectal Cancer Biology Specialist)

**Recommendation:** **Accept with Minor Revisions** / **Borderline Reject & Resubmit**

**Comments:**

1. **Biological interpretation limited.** The entire argument is statistical: MDK fails a composition-control test. But what DOES MDK do in CRC? If it is merely an epithelial proliferation marker, that is still biologically interesting (MDK is a known secreted growth factor). The Discussion dismisses MDK too quickly with "we do not claim MDK is biologically inert." Some engagement with the known biology of MDK in CRC would balance the negative statistical result. *(Major for impact)*

2. **Hashimoto comparison fairness.** Hashimoto et al. used single-cell resolved Visium + scRNA-seq, which provides cell-type annotation that bulk RNA-seq (TCGA) cannot match. Comparing their single-cell conclusion to your bulk result may be comparing apples to oranges. This limitation should be stated more prominently. *(Major)*

3. **Clinical relevance question.** Even if MDK→SDC4 is not specific, does the composition-aware ladder identify ANY specific LR axis in these cohorts? Showing at least one positive example (where the ladder calls something specific that passes validation) would demonstrate the method's utility beyond debunking. *(Major — affects paper's contribution framing)*

4. **Cover letter claims.** The phrase "directly contradicting" Hashimoto in the cover letter is stronger than the data warrant. Your TCGA analysis shows no OS signal, but Hashimoto's cohort and endpoint may differ. Recommend softening to "fails to replicate in independent cohorts." *(Minor)*

---

## Part IV: Aggregate Verdict & Priority R&R Actions

| Reviewer | Verdict | # Major | # Minor | Top Major Item |
|----------|---------|--------|--------|----------------|
| R1 (Methods) | **Major Revision** | 3 | 2 | Add stage-adjusted Cox; calib-floor sensitivity |
| R2 (Spatial) | **Minor Revision** | 0 | 4 | Clarify DeepCOLOR reimplementation scope |
| R3 (Biology) | **Major / Borderline** | 3 | 1 | Show ≥1 positive-specificity example; engage MDK biology |
| **Aggregate** | **Major R&R** | **6** | **7** | See below |

### Priority Actions (to reach Accept)

1. **[R1+C] Add stage-adjusted (and ideally stage+MSI) Cox models for TCGA survival** — this is the most actionable and scientifically necessary change.
2. **[R3] Identify and report at least one LR axis that PASSES the specificity ladder** in any cohort (demonstrates method finds real signals, not just debunks).
3. **[R1] Calibration-floor sensitivity analysis** (90th/95th/99th percentile comparison).
4. **[R3] Brief MDK biology discussion** (known roles in CRC beyond the niche claim).
5. **[R2] Clarify DeepCOLOR baseline scope** (what is vs isn't implemented).
6. **[All] Soften "contradict" language** to "does not replicate in our hands."

### Estimated effort: 1–2 days of additional analysis + 0.5 day revision.
