# 🧬 Genome Firewall

**A research prototype that predicts antibiotic response for reconstructed
*Escherichia coli* genomes.** Upload a quality-checked E. coli FASTA; the system
runs AMRFinderPlus, extracts AMR markers, and returns a calibrated
*likely to fail / likely to work / no-call* prediction per antibiotic with an
evidence report.

> **Research prototype. Confirm every prediction with standard phenotypic
> laboratory testing. This system must not make treatment decisions
> autonomously.**

It does **not** identify species, does **not** claim clinical validity, does
**not** give treatment or dosage advice, and never suggests modifying or
engineering an organism.

---

## 1. What it does

- Predicts response to **ampicillin**, **ciprofloxacin**, and **tetracycline**
  for **E. coli** only.
- Uses **one calibrated logistic-regression model per antibiotic**, trained on
  3,000 NCBI-derived genome–antibiotic rows with a split grouped by genetic
  similarity.
- Applies a **conservative no-call policy** — it withholds low-confidence,
  out-of-distribution, or unrecognized-feature predictions instead of guessing.
- Produces a structured **evidence report** distinguishing detected AMR markers,
  statistical model associations, and "no recognized marker".

## 2. Architecture

```mermaid
flowchart TD
    A[Uploaded FASTA] --> B[Syntactic FASTA validation + QC]
    B -->|invalid| Z[No-call: FASTA_QC_FAILED]
    B -->|valid| C{E. coli confirmed?}
    C -->|no| Y[No-call: SPECIES_NOT_CONFIRMED]
    C -->|yes| D[AMRFinderPlus<br/>local / Docker]
    D -->|failed| X[No-call: AMRFINDER_FAILED]
    D -->|ok| E[AMR marker extraction]
    E --> F[Normalize against training vocabulary]
    F --> G[Calibrated logistic regression<br/>one model per antibiotic]
    G --> H{Decision band + no-call checks}
    H -->|"P >= 0.80"| I[Likely to fail]
    H -->|"P <= 0.20"| J[Likely to work]
    H -->|"else / OOD / no features"| K[No-call]
    I --> L[Evidence report]
    J --> L
    K --> L
    L --> M[Mandatory lab-confirmation warning]
```

## 3. Setup

```bash
cd genome_firewall_starter
python3.12 -m venv .venv          # Python 3.11 or 3.12 recommended
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

## 4. Train (reuses the existing split)

```bash
python src/train.py
```

Regenerates the model bundle, metrics, coefficients, and reliability plots. The
grouped split in `outputs/dataset_with_splits.csv` is **reused, never
regenerated** (preserved byte-for-byte). Generated artifacts:

```
models/genome_firewall_bundle.joblib
outputs/{dataset_with_splits,split_counts,metrics,model_coefficients}.csv
outputs/reliability_{ampicillin,ciprofloxacin,tetracycline}.png
```

## 5. Run the app

```bash
streamlit run app.py
```

Tabs: **Analyze Genome**, **Example Genomes**, **Model Performance**,
**Methodology & Limitations**.

## 6. AMRFinderPlus setup

The pipeline tries backends in this order: **local binary → Docker → clear
failure** (never mock data on a real FASTA).

Option A — local install (Bioconda):

```bash
conda create -n amrfinder -c conda-forge -c bioconda ncbi-amrfinderplus
conda activate amrfinder
amrfinder -u        # download the reference database once
```

Option B — Docker (recommended on Apple Silicon):

```bash
bash docker/setup_amrfinder.sh
```

This pulls the verified StaPH-B AMRFinderPlus image and tags it as
`genome-firewall/amrfinderplus:local`. If the pull fails it builds the
reproducible Bioconda image from `docker/Dockerfile.amrfinder`.

## 7. Docker (from source, reproducible)

```bash
bash docker/build_amrfinder.sh            # builds from docker/Dockerfile.amrfinder
# or:
docker build --platform linux/amd64 -t genome-firewall/amrfinderplus:local \
    -f docker/Dockerfile.amrfinder docker/
```

### Reproducibility — pinned AMRFinderPlus image

The end-to-end pipeline was validated against this exact, content-addressed
image:

- **AMRFinderPlus:** 4.2.7
- **Database:** 2026-03-24.1
- **Backend:** Docker (`linux/amd64` under emulation on Apple Silicon)
- **Image digest:**
  `staphb/ncbi-amrfinderplus@sha256:461d6fa4b0fc338e7f03ce6387c16f740a3bea8b7d771b22cdadbef88d466f0d`
- **Local tag:** `genome-firewall/amrfinderplus:local`

Verify the digest on your machine:

```bash
docker image inspect genome-firewall/amrfinderplus:local \
  --format='{{index .RepoDigests 0}}'
```

Pin the exact image (bypassing the `:latest` tag) for a fully reproducible run:

```bash
docker pull --platform linux/amd64 \
  staphb/ncbi-amrfinderplus@sha256:461d6fa4b0fc338e7f03ce6387c16f740a3bea8b7d771b22cdadbef88d466f0d
docker tag \
  staphb/ncbi-amrfinderplus@sha256:461d6fa4b0fc338e7f03ce6387c16f740a3bea8b7d771b22cdadbef88d466f0d \
  genome-firewall/amrfinderplus:local
```

AMRFinderPlus version and database version are also recorded in every JSON
report (`amrfinder.amrfinder_version`, `amrfinder.database_version`).

## 8. NCBI demo-genome download (held-out only)

```bash
python src/select_demo_genomes.py         # picks held-out test genomes
bash scripts/download_demo_genomes.sh      # downloads ONLY those accessions
python src/run_demo_e2e.py                 # runs the real end-to-end pipeline
```

The download requires the NCBI `datasets` CLI (the script prints install
instructions if missing) and fetches **only** the selected held-out assemblies —
never the full dataset. Results land in `outputs/demo_reports/` and
`outputs/demo_evaluation.csv`.

## 9. Testing

```bash
pytest -q            # 53 tests, fully offline (no network / Docker / AMRFinderPlus)
```

## 10. CLI prediction

```bash
# From pre-computed markers:
python src/predict.py --features "blaTEM-1|tet(A)|gyrA_S83L"

# From a FASTA (runs validate -> AMRFinderPlus -> predict):
python src/predict.py --fasta path/to/genome.fna --confirm-ecoli --json-out report.json
```

## 11. Dataset provenance

3,000 E. coli genome–antibiotic rows derived from NCBI Pathogen Detection:
`ast` (laboratory phenotypes), `isolates`, and `microbigge`
(AMRFinderPlus-derived markers). 2,631 unique assemblies, 2,250 genetic groups,
500 resistant + 500 susceptible per antibiotic. See
[`DATASET_CARD.md`](DATASET_CARD.md).

## 12. Metrics (held-out test split)

| Antibiotic     | Test N | Balanced acc. | Resistant recall | Susceptible recall | AUROC | PR-AUC | Brier | No-call rate | Called acc. |
|----------------|:-----:|:-------------:|:----------------:|:------------------:|:-----:|:------:|:-----:|:------------:|:-----------:|
| ampicillin     | 159   | 0.935 | 0.905 | 0.965 | 0.942 | 0.950 | 0.060 | 9.4%  | 0.958 |
| ciprofloxacin  | 149   | 0.967 | 0.962 | 0.971 | 0.993 | 0.995 | 0.022 | 6.7%  | 0.993 |
| tetracycline   | 141   | 0.986 | 0.986 | 0.985 | 0.977 | 0.974 | 0.015 | 0.7%  | 0.986 |

*Preliminary research results from a fixed genetically-grouped split — not
clinical validation.*

**End-to-end demo (6 held-out FASTAs, real AMRFinderPlus 4.2.7 / DB 2026-03-24.1):**
5/6 called, **100% agreement** with the held-out lab phenotype; 1 conservative
no-call (`LOW_MODEL_CONFIDENCE`). See `outputs/demo_evaluation.csv`.

## 13. Safety statement

This is a research prototype. It requires confirmation with standard phenotypic
laboratory testing, must not make treatment decisions autonomously, does not
identify species, does not claim clinical validity, and never suggests
modifying, designing, or engineering an organism. Model coefficients are
statistical associations, not proven biological causation. See
[`LIMITATIONS.md`](LIMITATIONS.md).

## 14. Demo instructions

1. `python src/train.py` → confirms the model and metrics.
2. `bash docker/setup_amrfinder.sh` → makes AMRFinderPlus available.
3. `python src/select_demo_genomes.py && bash scripts/download_demo_genomes.sh`.
4. `streamlit run app.py` → **Example Genomes** tab → pick a genome → *Run
   pipeline now* (or *Show precomputed report*).
5. Or **Analyze Genome** tab → upload a FASTA → tick the E. coli confirmation →
   *Run Analysis* → download the JSON report.

## 15. Troubleshooting (Apple Silicon)

- **AMRFinderPlus/Docker:** images run under `linux/amd64` emulation. The helper
  scripts already pass `--platform linux/amd64`. First run is slow while the DB
  loads; subsequent runs are faster.
- **Building from the Dockerfile is flaky under QEMU** (mamba package extraction
  can fail). Prefer `docker/setup_amrfinder.sh`, which pulls the prebuilt
  StaPH-B image.
- **`datasets` CLI not found:** install the universal macOS binary from
  <https://ftp.ncbi.nlm.nih.gov/pub/datasets/command-line/v2/mac/datasets>
  (`chmod +x` and put it on your `PATH`), or `conda install -c conda-forge
  ncbi-datasets-cli`.
- **scikit-learn / numpy wheels:** use Python 3.11 or 3.12 (Python 3.14 may lack
  prebuilt wheels).
- **`InconsistentVersionWarning` when loading the bundle:** re-run
  `python src/train.py` to rebuild it with your installed scikit-learn.

---

Further reading: [`METHODOLOGY.md`](METHODOLOGY.md) ·
[`DATASET_CARD.md`](DATASET_CARD.md) · [`MODEL_CARD.md`](MODEL_CARD.md) ·
[`LIMITATIONS.md`](LIMITATIONS.md).
