"""Structured, JSON-serializable result objects for the Genome Firewall.

These dataclasses form the contract between the deterministic pipeline stages
(FASTA validation -> AMRFinderPlus -> feature extraction -> inference ->
evidence) and every consumer (CLI, Streamlit app, JSON export, tests).

Every object exposes ``to_dict`` returning only JSON-native types so reports can
be serialized without a custom encoder. The genome sequence itself is never
stored in any of these objects.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field


@dataclass
class QCReport:
    """Result of syntactic FASTA validation and basic assembly QC.

    ``valid`` is the single authoritative gate: prediction must not run when it
    is ``False``. The QC metrics are descriptive only and do NOT prove the
    genome is Escherichia coli.
    """

    valid: bool
    filename: str
    checksum_sha256: str
    file_bytes: int
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    num_records: int = 0
    total_bases: int = 0
    gc_percent: float = 0.0
    n_percent: float = 0.0
    shortest_contig: int = 0
    longest_contig: int = 0
    n50: int = 0

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class AMRFinderResult:
    """Outcome of an AMRFinderPlus execution attempt."""

    success: bool
    backend: str  # "local", "docker", or "none"
    tsv_text: str = ""
    stdout: str = ""
    stderr: str = ""
    error: str | None = None
    amrfinder_version: str | None = None
    database_version: str | None = None
    input_checksum: str | None = None
    timestamp: str | None = None

    def metadata(self) -> dict:
        """Tool metadata suitable for embedding in a report (no raw TSV)."""
        return {
            "backend": self.backend,
            "amrfinder_version": self.amrfinder_version,
            "database_version": self.database_version,
            "input_checksum": self.input_checksum,
            "timestamp": self.timestamp,
            "success": self.success,
            "error": self.error,
        }

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class MarkerExtraction:
    """Normalized AMR markers extracted from AMRFinderPlus output.

    marker_coverage = |known_model_markers| / |detected_markers|
    (0.0 when nothing was detected).
    """

    detected_markers: list[str] = field(default_factory=list)
    known_model_markers: list[str] = field(default_factory=list)
    unknown_markers: list[str] = field(default_factory=list)
    marker_coverage: float = 0.0
    dropped_non_amr: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class AntibioticPrediction:
    """Deterministic prediction for a single antibiotic."""

    antibiotic: str
    predicted_response: str
    resistant_probability: float | None
    confidence: float | None
    no_call: bool
    no_call_reason: str | None
    evidence_category: str
    detected_known_markers: list[str] = field(default_factory=list)
    detected_unknown_markers: list[str] = field(default_factory=list)
    top_positive_associations: list[dict] = field(default_factory=list)
    top_negative_associations: list[dict] = field(default_factory=list)
    model_limitations: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class GenomeReport:
    """Top-level structured report for one analyzed genome.

    Never contains the raw genome sequence.
    """

    species_confirmed: bool
    supported_species: str
    qc: dict | None
    amrfinder: dict | None
    markers: dict | None
    predictions: list[dict] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)
    lab_confirmation_statement: str = ""
    species_gate_note: str = ""
    timestamp: str | None = None

    def to_dict(self) -> dict:
        return asdict(self)
