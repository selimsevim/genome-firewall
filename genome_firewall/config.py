"""Central configuration for the Genome Firewall prototype.

All tunable constants live here so that the training script, the deterministic
inference pipeline, the Streamlit app, and the test-suite share a single source
of truth. Nothing in this module performs I/O; it only declares paths and
values.

The Genome Firewall is a *research prototype*. It never provides treatment or
dosage advice, never claims clinical validity, and never identifies species.
"""

from __future__ import annotations

import os
from pathlib import Path

# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
# config.py lives in <repo>/genome_firewall/, so the repo root is one level up.
ROOT: Path = Path(__file__).resolve().parents[1]

DATA_DIR: Path = ROOT / "data"
OUTPUT_DIR: Path = ROOT / "outputs"
MODEL_DIR: Path = ROOT / "models"
DEMO_GENOME_DIR: Path = ROOT / "demo_genomes"
DEMO_REPORT_DIR: Path = OUTPUT_DIR / "demo_reports"

DATASET_PATH: Path = DATA_DIR / "genome_firewall_dataset.csv"
SPLIT_PATH: Path = OUTPUT_DIR / "dataset_with_splits.csv"
BUNDLE_PATH: Path = MODEL_DIR / "genome_firewall_bundle.joblib"

# --------------------------------------------------------------------------- #
# Modelling scope
# --------------------------------------------------------------------------- #
SUPPORTED_SPECIES: str = "Escherichia coli"
SUPPORTED_DRUGS: tuple[str, ...] = ("ampicillin", "ciprofloxacin", "tetracycline")

RANDOM_SEED: int = 0

# Conservative decision band on the calibrated P(resistant).
#   P >= NO_CALL_THRESHOLD          -> likely to fail
#   P <= 1 - NO_CALL_THRESHOLD      -> likely to work
#   otherwise                       -> no-call
NO_CALL_THRESHOLD: float = 0.80

# --------------------------------------------------------------------------- #
# FASTA validation
# --------------------------------------------------------------------------- #
ALLOWED_FASTA_EXTENSIONS: frozenset[str] = frozenset({".fa", ".fasta", ".fna"})

# E. coli assemblies are ~5 Mbp. The default ceiling leaves generous headroom
# for draft assemblies while rejecting obviously oversized uploads. Override via
# the GENOME_FIREWALL_MAX_FASTA_MB environment variable.
_DEFAULT_MAX_FASTA_MB: int = 50
MAX_FASTA_BYTES: int = (
    int(os.environ.get("GENOME_FIREWALL_MAX_FASTA_MB", _DEFAULT_MAX_FASTA_MB))
    * 1024
    * 1024
)

# Standard nucleotide letters plus IUPAC ambiguity codes (upper-case).
DNA_LETTERS: frozenset[str] = frozenset("ACGT")
IUPAC_AMBIGUITY: frozenset[str] = frozenset("RYSWKMBDHVN")
VALID_NUCLEOTIDES: frozenset[str] = DNA_LETTERS | IUPAC_AMBIGUITY

# Reject a file if more than this fraction of sequence characters are invalid.
MAX_INVALID_CHAR_FRACTION: float = 0.10
# Require at least this many total base pairs to attempt any prediction.
MIN_TOTAL_BASES: int = 1_000

# --------------------------------------------------------------------------- #
# AMRFinderPlus integration
# --------------------------------------------------------------------------- #
# The organism flag enables E. coli specific point-mutation detection.
AMRFINDER_ORGANISM: str = "Escherichia"
# Local Docker image built from docker/Dockerfile.amrfinder (see README).
AMRFINDER_DOCKER_IMAGE: str = os.environ.get(
    "GENOME_FIREWALL_AMRFINDER_IMAGE", "genome-firewall/amrfinderplus:local"
)
# Seconds before an AMRFinderPlus run is aborted.
AMRFINDER_TIMEOUT_SECONDS: int = int(
    os.environ.get("GENOME_FIREWALL_AMRFINDER_TIMEOUT", "1800")
)
# Explicit override of the executable path (else resolved from PATH).
AMRFINDER_BINARY: str | None = os.environ.get("GENOME_FIREWALL_AMRFINDER_BIN")

# --------------------------------------------------------------------------- #
# Feature extraction
# --------------------------------------------------------------------------- #
# AMRFinderPlus "Element type" values we keep. We deliberately exclude
# VIRULENCE and STRESS elements: only acquired AMR genes and resistance point
# mutations feed the models.
AMR_ELEMENT_TYPES: frozenset[str] = frozenset({"AMR"})

# Candidate header names for the marker-symbol column, in priority order.
# AMRFinderPlus >=4.0 uses "Element symbol"; <=3.x uses "Gene symbol".
MARKER_SYMBOL_COLUMNS: tuple[str, ...] = ("Element symbol", "Gene symbol")
# Candidate header names for the element-type column.
ELEMENT_TYPE_COLUMNS: tuple[str, ...] = ("Element type", "Type")
ELEMENT_SUBTYPE_COLUMNS: tuple[str, ...] = ("Element subtype", "Subtype")

# --------------------------------------------------------------------------- #
# Inference / no-call policy
# --------------------------------------------------------------------------- #
# If zero recognized markers are present, only a very strong calibrated
# probability is allowed to produce a call; otherwise we emit NO_RECOGNIZED_FEATURES.
ZERO_MARKER_STRONG_PROB: float = 0.95
# Marker coverage below this fraction (with at least one detected marker) is
# treated as out-of-distribution.
MIN_MARKER_COVERAGE: float = 0.50
# Number of top present associations to report per direction.
TOP_ASSOCIATIONS: int = 5


class NoCallReason:
    """Explicit, machine-readable no-call reason codes."""

    LOW_MODEL_CONFIDENCE = "LOW_MODEL_CONFIDENCE"
    OUT_OF_DISTRIBUTION_MARKERS = "OUT_OF_DISTRIBUTION_MARKERS"
    NO_RECOGNIZED_FEATURES = "NO_RECOGNIZED_FEATURES"
    FASTA_QC_FAILED = "FASTA_QC_FAILED"
    AMRFINDER_FAILED = "AMRFINDER_FAILED"
    UNSUPPORTED_INPUT = "UNSUPPORTED_INPUT"
    SPECIES_NOT_CONFIRMED = "SPECIES_NOT_CONFIRMED"
    MODEL_ERROR = "MODEL_ERROR"


class EvidenceCategory:
    """Human-readable evidence categories for a single antibiotic result."""

    MARKER_AND_ASSOCIATION = "Detected AMR marker and model association"
    ASSOCIATION_ONLY = "Statistical association only"
    NO_MARKER = "No recognized resistance marker"
    CONFLICTING = "Conflicting or insufficient evidence"


# --------------------------------------------------------------------------- #
# Response labels (challenge wording)
# --------------------------------------------------------------------------- #
RESPONSE_FAIL: str = "Likely to fail"
RESPONSE_WORK: str = "Likely to work"
RESPONSE_NO_CALL: str = "No-call"

# --------------------------------------------------------------------------- #
# Mandatory user-facing statements
# --------------------------------------------------------------------------- #
LAB_CONFIRMATION_WARNING: str = (
    "Research prototype. Confirm every prediction with standard phenotypic "
    "laboratory testing."
)
LAB_CONFIRMATION_WARNING_FULL: str = (
    "Research prototype. Confirm every prediction with standard phenotypic "
    "laboratory testing. This system must not make treatment decisions "
    "autonomously."
)
SPECIES_CONFIRMATION_PROMPT: str = (
    "I confirm this is a reconstructed, quality-checked Escherichia coli genome."
)
SPECIES_GATE_NOTE: str = (
    "Species-level compatibility gate. This prototype does not perform "
    "sample-level molecular-target verification."
)
