# Limitations & Safety

## Mandatory statement

> **Research prototype. Confirm every prediction with standard phenotypic
> laboratory testing. This system must not make treatment decisions
> autonomously.**

## Scope limits

- **Species:** *Escherichia coli* only. The tool **does not identify species**;
  it relies on the user confirming the input is reconstructed, quality-checked
  E. coli. If unconfirmed, every result is a no-call.
- **Antibiotics:** ampicillin, ciprofloxacin, tetracycline only.
- **Input:** quality-checked reconstructed E. coli FASTA assemblies
  (`.fa`/`.fasta`/`.fna`). FASTA QC is **syntactic** and does not prove the
  genome is E. coli.

## What it is NOT

- **Not clinically validated / not approved.** No clinical validity is claimed.
- **Not a treatment or dosage advisor.** It never recommends therapy or dosing.
- **Not a sample-level molecular-target verifier.** The species gate is a
  species-level compatibility check only.
- **Not a biological-mechanism oracle.** Model coefficients are **statistical
  associations**, not proven causation, and there is no curated drug-specific
  causal marker map. A positive coefficient does not establish that a marker
  causes resistance to a given antibiotic.
- **Not an organism-design tool.** It never suggests modifying, designing,
  strengthening, or engineering an organism.

## Technical limitations

- **Feature drift:** locally generated AMRFinderPlus features may differ from
  the precomputed MicroBIGG-E training features (different tool/database
  versions), producing out-of-distribution markers and no-calls.
- **Undetected mechanisms:** resistance not represented by AMR markers
  (expression changes, novel determinants, structural variation) is invisible.
- **Label noise & sampling bias:** phenotypic AST labels vary by lab and
  breakpoint standard; the dataset is not epidemiologically representative.
- **Small held-out set:** ~140–160 test samples per antibiotic; metrics are
  preliminary, from a single fixed genetically-grouped split.
- **Association ≠ portability:** coefficients are specific to this dataset and
  may not transfer to other populations or lineages.

## Conservative-by-design behavior

The system abstains (no-call) rather than guess on: unconfirmed species, failed
QC, failed AMRFinderPlus, zero recognized markers (without extreme probability),
out-of-distribution markers, and mid-band probabilities. Each no-call carries an
explicit reason code.

## Privacy

Uploaded genomes are processed in a temporary directory, deleted immediately
after analysis, and never stored or used for model training. Exports never
include the raw genome sequence. The training dataset contains no patient data.

## Responsible use

Use only for authorized research and educational purposes. Every prediction —
including confident ones — must be confirmed by standard phenotypic laboratory
testing before informing any real-world decision.
