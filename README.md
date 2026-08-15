# spatialmd — specificity-aware spatial validation of ligand–receptor axes

A reproducible Python toolkit that tests whether a proposed spatial
cell–cell communication axis (e.g. **MDK → SDC4** between epithelial cells
and Tregs in colorectal carcinogenesis) is *specific* to a ligand–receptor
mechanism, or merely an artifact of **compartment-composition gradients**
(spatial confounding).

It ships two analysis philosophies and runs them **head-to-head**:

| Method | Module | Composition control? | Behaviour under confounding |
|--------|--------|----------------------|----------------------------|
| **Ours** | `spatialmd.methods.ours` | ✅ specificity ladder + detection-rate-matched null + label permutation | correctly flags the axis as *confounded* |
| **Hashimoto/DeepCOLOR baseline** | `spatialmd.methods.hashimoto` | ❌ naive value permutation only | false-positives on every confounded case |

This package is the methodological benchmark underpinning the
*MDK→SDC4* spatial-validation study (target: *Briefings in Bioinformatics* /
*Bioinformatics*).

---

## Install

```bash
cd spatialmd
pip install -e .          # or: pip install numpy scipy pandas
python -m spatialmd.cli selftest
```

(No `pytest` needed — tests use the standard-library `unittest`.)

## Quick start

```bash
# 1. Sanity check: S1 (specific) should be flagged, S2 (confounded) not
python -m spatialmd.cli selftest

# 2. Generate data + run both methods on one S1 / S2 scenario
python -m spatialmd.cli demo

# 3. Full head-to-head simulation (n replicates per scenario)
python -m spatialmd.cli benchmark --n 60 --n-perm 500 --json benchmark_metrics.json

# 4. Run on real GeoMx DSP data (GSE281413-style)
python -m spatialmd.cli validate \
    --counts data/geo281413/GSE281413_processed_data.txt.gz \
    --meta  data/geo281413/GSE281413_family.soft.gz
```

## The benchmark result

With `n=60` replicates (metrics in `benchmark_metrics.json`):

| Metric | Ours | Hashimoto baseline |
|--------|------|--------------------|
| Sensitivity (S1 true axis detected) | **1.00** | **1.00** |
| False-positive rate (S2 confounded called "axis") | **0.00** | **1.00** |

Both methods catch the *true* ligand axis. The difference is the confounded
case: the composition-**un**aware DeepCOLOR-style pipeline reports a strong
MDK→Treg axis whenever MDK is spatially patterned (100% false positives),
whereas the specificity ladder shows MDK is *not* distinct from generic
epithelial markers and correctly withholds the claim.

## How it works

### Our method (`methods/ours.py`)
1. **Specificity ladder** — rank the candidate marker's Spearman slope vs each
   compartment fraction against *detection-rate-matched* control genes. A
   generic epithelial marker sits in the middle of the ladder; a *specific*
   ligand sits in the tail.
2. **Per-target association** — for each hypothesised niche target (Treg
   apposition, stromal apposition, …) compute the mean-composition-difference
   statistic and a **label-permutation null** `z`.
3. **Calibration floor** — run the same statistic on every control gene; the
   candidate must exceed the control ceiling (95th pct / max) to be called
   *specific*. This is what catches spatial confounding.

### Hashimoto baseline (`methods/hashimoto.py`)
Faithful re-implementation of the DeepCOLOR colocalisation / ligand–receptor
inference (Hashimoto *et al.*, *EBioMedicine* 2024): identify MDK-high
epithelial locations, infer axis strength as their colocalisation with Tregs,
assess with a **naive value permutation** that shuffles MDK expression across
all locations. It does **not** compare MDK to other epithelial markers and
does **not** regress out composition — hence the false positives.

### Simulation (`sim/benchmark.py`)
Two scenarios share one tissue geometry (a smooth epithelial→stromal
gradient with a Treg-rich interface):
- **S1 (true specific axis)** — only MDK carries an extra "interface bump".
- **S2 (confounded gradient)** — MDK *and* generic epithelial / proliferation
  markers (KRT8, EPCAM, MKI67, TOP2A, CDH1) all carry the same bump (MDK is
  expressed in a proliferative epithelial zone that merely *borders* a
  Treg-rich stroma). No specific ligand–receptor recruitment.

## Package layout

```
spatialmd/
├── spatialmd/
│   ├── core/         # platform-agnostic primitives, ladder, calibration
│   ├── methods/      # ours.py  +  hashimoto.py
│   ├── sim/          # benchmark.py  (S1/S2 generator + head-to-head)
│   ├── loaders/      # geomx.py  (GeoMx DSP ROI loader)
│   └── cli.py        # selftest / demo / benchmark / validate
└── tests/            # unittest suite (12 tests, all passing)
```

## Reproducibility

All randomness is seeded (`numpy.random.default_rng`). `selftest` and
`benchmark` are deterministic for a given `--seed`. Real-data runs are
reproducible given the same GEO export.
