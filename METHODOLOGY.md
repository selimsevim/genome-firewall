# Methodology

## 1. Problem framing

Given a reconstructed *Escherichia coli* genome assembly, predict the likely
laboratory **response** (resistant vs. susceptible) to three antibiotics —
ampicillin, ciprofloxacin, tetracycline — from the antimicrobial-resistance
(AMR) markers present in the genome. The system reports one of three outcomes
per antibiotic:

- **Likely to fail** — predicted resistant (P(resistant) ≥ 0.80).
- **Likely to work** — predicted susceptible (P(resistant) ≤ 0.20).
- **No-call** — evidence insufficient or out-of-distribution.

## 2. Labels

- **Laboratory phenotypes** (resistant / susceptible) come from NCBI Pathogen
  Detection antimicrobial susceptibility testing (AST) records
  (`ncbi-pathogen-detect.pdbrowser.ast`), joined to isolate metadata
  (`…isolates`).
- These are **phenotypic laboratory measurements**, the reference standard the
  model is trained against — but they carry their own laboratory and reporting
  variability (see `LIMITATIONS.md`).

## 3. Features

- Training features are the pipe-delimited **AMRFinderPlus element symbols**
  precomputed in NCBI MicroBIGG-E (`…microbigge`): acquired AMR genes
  (e.g. `blaTEM-1`, `tet(A)`) and resistance-associated point mutations
  (e.g. `gyrA_S83L`, `parC_S80I`).
- Virulence and stress-response-only elements are **excluded**.
- Features are encoded as a **binary presence/absence** vector with a
  `DictVectorizer` fit on the **training fold only** (393 features).
- At inference time, AMRFinderPlus output is parsed, the **Element symbol**
  column (`Gene symbol` in AMRFinderPlus ≤ 3.x) is normalized and matched
  against this vocabulary. Markers not in the vocabulary are surfaced as
  *unknown* and reported, never silently dropped.

## 4. Data split (grouped, fixed)

- A single **global split grouped by `genetic_group`**: 70% train / 15%
  calibration / 15% test, produced with `GroupShuffleSplit`.
- Grouping guarantees no genetic group (and therefore no closely related genome)
  appears in more than one fold, and prevents leakage across the per-antibiotic
  models.
- The split is **frozen** in `outputs/dataset_with_splits.csv`. `train.py`
  *reuses* it and never regenerates or optimizes it after inspecting test
  metrics.

## 5. Model

- **One regularized logistic-regression model per antibiotic**
  (`C=1.0`, `liblinear`, L2), fit on the training fold only.
- **Calibration:** Platt scaling — a second logistic regression on the base
  model's decision scores, fit on the **separate calibration fold only**.
- **Metrics** are computed exclusively on the **held-out test fold**.

## 6. Decision + no-call policy

The calibrated P(resistant) is mapped through a conservative band, then
additional no-call guards apply (in order):

| Condition | Outcome |
|---|---|
| Bundle missing / inconsistent | No-call `MODEL_ERROR` |
| Species not confirmed as E. coli | No-call `SPECIES_NOT_CONFIRMED` |
| FASTA QC failed | No-call `FASTA_QC_FAILED` |
| AMRFinderPlus failed | No-call `AMRFINDER_FAILED` |
| Markers detected but coverage < 0.50 | No-call `OUT_OF_DISTRIBUTION_MARKERS` |
| Zero recognized markers and 0.05 < P < 0.95 | No-call `NO_RECOGNIZED_FEATURES` |
| 0.20 < P < 0.80 | No-call `LOW_MODEL_CONFIDENCE` |
| P ≥ 0.80 | Likely to fail |
| P ≤ 0.20 | Likely to work |

Zero-marker genomes are **not** automatically called susceptible — a call
requires an extremely strong calibrated probability (≥ 0.95 or ≤ 0.05).

## 7. Evidence reporting

For each antibiotic the report lists the strongest **present** features pushing
toward resistance and toward susceptibility, taken from the model coefficients
(a present binary feature contributes ≈ its coefficient to the decision score).
These are labelled **statistical model associations**, not proven biological
mechanisms. There is no curated drug-specific causal marker map. Evidence
categories: *Detected AMR marker and model association* · *Statistical
association only* · *No recognized resistance marker* · *Conflicting or
insufficient evidence*.

## 8. Species-level compatibility gate

Supported species: **E. coli**; supported antibiotics: ampicillin,
ciprofloxacin, tetracycline. The user must confirm the FASTA is reconstructed
E. coli; otherwise every result is a no-call. This is a **species-level gate** —
the prototype performs **no sample-level molecular-target verification** and no
species identification.

## 9. End-to-end validation

`src/run_demo_e2e.py` runs the full real pipeline (validate → AMRFinderPlus →
extract → predict) on held-out test genomes downloaded from NCBI, and compares
each prediction with the held-out lab phenotype (never fed into inference).
Locally generated AMRFinderPlus features may differ from the precomputed
MicroBIGG-E training features (different tool/database versions); such
differences are recorded in `outputs/demo_evaluation.csv`, not hidden.
