# Model Card — Genome Firewall

## Model summary

Three independent binary classifiers — **one regularized logistic-regression
model per antibiotic** (ampicillin, ciprofloxacin, tetracycline) — that predict
the probability an *E. coli* genome is resistant, from a binary
presence/absence encoding of AMRFinderPlus AMR markers. Each model's scores are
probability-calibrated and passed through a conservative no-call band.

## Feature representation

- Binary presence/absence of **AMRFinderPlus element symbols** (acquired AMR
  genes + resistance point mutations), 393 features.
- Vocabulary (`DictVectorizer`) fit on the **training fold only**.
- Inference-time markers are normalized and matched to this vocabulary; unknown
  markers are reported separately and cannot influence the score.

## Training data & split

- 3,000 rows (1,000 per antibiotic), 500 resistant / 500 susceptible each. See
  `DATASET_CARD.md`.
- **Grouped split by `genetic_group`:** 70% train / 15% calibration / 15% test,
  frozen and reused (never regenerated after inspecting test metrics). No
  genetic group appears in more than one fold.

## Calibration

- **Platt scaling** — a logistic regression fit on the base model's decision
  scores using the **separate calibration fold only**.
- Reliability plots per antibiotic: `outputs/reliability_<antibiotic>.png`.

## Thresholds / decision policy

- P(resistant) ≥ **0.80** → *Likely to fail*; ≤ **0.20** → *Likely to work*;
  otherwise *No-call*.
- Additional no-call reasons: `MODEL_ERROR`, `SPECIES_NOT_CONFIRMED`,
  `FASTA_QC_FAILED`, `AMRFINDER_FAILED`, `OUT_OF_DISTRIBUTION_MARKERS`
  (marker coverage < 0.50), `NO_RECOGNIZED_FEATURES` (zero recognized markers
  without an extreme probability), `LOW_MODEL_CONFIDENCE`.
- Thresholds are fixed policy and are **not** tuned to inflate reported metrics.

## Metrics (held-out test split)

| Antibiotic | Test N | Bal. acc. | Resistant recall | Susceptible recall | F1 (R) | AUROC | PR-AUC | Brier | No-call rate | Called acc. |
|---|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| ampicillin | 159 | 0.935 | 0.905 | 0.965 | 0.931 | 0.942 | 0.950 | 0.060 | 9.4% | 0.958 |
| ciprofloxacin | 149 | 0.967 | 0.962 | 0.971 | 0.968 | 0.993 | 0.995 | 0.022 | 6.7% | 0.993 |
| tetracycline | 141 | 0.986 | 0.986 | 0.985 | 0.986 | 0.977 | 0.974 | 0.015 | 0.7% | 0.986 |

Source: `outputs/metrics.csv`. Preliminary research results, not clinical
validation.

## Intended use

- **Research and educational exploration** of genotype→phenotype AMR
  associations for E. coli and three antibiotics.
- Generating hypotheses and evidence summaries that a microbiologist then
  confirms with standard phenotypic laboratory testing.

## Prohibited / out-of-scope use

- Any **clinical, diagnostic, or treatment/dosage** decision.
- Autonomous decision-making without laboratory confirmation.
- Species identification (the tool does not identify species).
- Species/antibiotics outside the supported set.
- Any use that designs, strengthens, or engineers an organism.

## Failure modes

- **Distribution shift:** local AMRFinderPlus/database versions differ from the
  training features → out-of-distribution markers → no-calls or errors.
- **Novel/undetected mechanisms:** resistance not captured by AMR markers is
  invisible to the model.
- **Label noise:** phenotypic training labels carry laboratory variability.
- **Correlation ≠ causation:** coefficients reflect statistical association in
  this dataset, confounded by co-occurrence and genetic background.

## No-call behavior

The model is designed to **abstain** rather than guess. No-calls are expected on
low-confidence, out-of-distribution, unrecognized-feature, and unconfirmed-input
cases, and are reported with an explicit machine-readable reason code.
