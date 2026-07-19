#!/usr/bin/env bash
# Download the selected held-out demo genomes from NCBI (Phase 10).
#
# Downloads ONLY the assembly accessions in demo_accessions.txt (produced by
# src/select_demo_genomes.py) - never the full dataset. Requires the NCBI
# `datasets` CLI. Builds outputs/demo_manifest.csv mapping each assembly to its
# local FASTA path and its expected (held-out) laboratory phenotype.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ACCESSIONS_FILE="${REPO_ROOT}/demo_accessions.txt"
CANDIDATES_CSV="${REPO_ROOT}/outputs/demo_candidates.csv"
DEST_DIR="${REPO_ROOT}/demo_genomes"
MANIFEST="${REPO_ROOT}/outputs/demo_manifest.csv"
PYTHON="${REPO_ROOT}/.venv/bin/python"
[ -x "${PYTHON}" ] || PYTHON="python3"

# 1. Check for the NCBI datasets CLI.
if ! command -v datasets >/dev/null 2>&1; then
    cat <<'EOF'
ERROR: The NCBI 'datasets' CLI was not found.

Install it, then re-run this script:

  # macOS (Homebrew):
  brew install ncbi-datasets-cli

  # Conda:
  conda install -c conda-forge ncbi-datasets-cli

  # Or download the static binary:
  https://www.ncbi.nlm.nih.gov/datasets/docs/v2/download-and-install/
EOF
    exit 1
fi

if [ ! -f "${ACCESSIONS_FILE}" ]; then
    echo "ERROR: ${ACCESSIONS_FILE} not found. Run: python src/select_demo_genomes.py"
    exit 1
fi

NUM_ACC="$(grep -c . "${ACCESSIONS_FILE}" || true)"
echo "Downloading ${NUM_ACC} held-out demo genome(s) only (never the full dataset)."

mkdir -p "${DEST_DIR}"
ZIP_PATH="${DEST_DIR}/demo_genomes.zip"

# 2/3/4. Download genomic FASTA + assembly metadata for the listed accessions.
datasets download genome accession \
    --inputfile "${ACCESSIONS_FILE}" \
    --include genome,seq-report \
    --filename "${ZIP_PATH}"

# 5. Extract under demo_genomes/.
rm -rf "${DEST_DIR}/ncbi_dataset"
unzip -o "${ZIP_PATH}" -d "${DEST_DIR}" >/dev/null
echo "Extracted to ${DEST_DIR}/ncbi_dataset"

# 6. Build the manifest joining local FASTA paths with expected phenotypes.
"${PYTHON}" - "$CANDIDATES_CSV" "$DEST_DIR" "$MANIFEST" <<'PY'
import csv, sys
from pathlib import Path

candidates_csv, dest_dir, manifest_path = sys.argv[1:4]
data_root = Path(dest_dir) / "ncbi_dataset" / "data"

def find_fasta(acc: str) -> str:
    acc_dir = data_root / acc
    if not acc_dir.is_dir():
        return ""
    hits = sorted(acc_dir.glob("*.fna")) or sorted(acc_dir.glob("*.fa")) \
        or sorted(acc_dir.glob("*.fasta"))
    return str(hits[0]) if hits else ""

rows = list(csv.DictReader(open(candidates_csv)))
out_fields = ["asm_acc", "fasta_path", "antibiotic", "lab_phenotype",
              "genetic_group", "split", "downloaded"]
with open(manifest_path, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=out_fields)
    writer.writeheader()
    found = 0
    for row in rows:
        fasta = find_fasta(row["asm_acc"])
        found += bool(fasta)
        writer.writerow({
            "asm_acc": row["asm_acc"],
            "fasta_path": fasta,
            "antibiotic": row["antibiotic"],
            "lab_phenotype": row["phenotype"],
            "genetic_group": row["genetic_group"],
            "split": row["split"],
            "downloaded": "yes" if fasta else "no",
        })
print(f"Manifest written to {manifest_path} ({found}/{len(rows)} FASTA files located).")
PY

echo "Done. Next: python src/run_demo_e2e.py"
