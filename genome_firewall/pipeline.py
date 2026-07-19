"""End-to-end orchestration: FASTA -> AMRFinderPlus -> markers -> prediction.

A single entry point (:func:`analyze_fasta`) chains the deterministic stages and
returns a :class:`~genome_firewall.schemas.GenomeReport`. An optional
``on_stage`` callback reports progress ("validating", "amrfinder", "extracting",
"predicting") so UIs can show granular status without duplicating the flow.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from pathlib import Path

from . import amrfinder as amrfinder_mod
from .fasta_validation import validate_fasta
from .features import extract_markers
from .inference import load_bundle, predict_from_markers
from .schemas import GenomeReport

logger = logging.getLogger(__name__)

StageCallback = Callable[[str], None]

STAGES = ("validating", "amrfinder", "extracting", "predicting")


def analyze_fasta(
    path: str | Path,
    *,
    original_name: str | None = None,
    species_confirmed: bool = True,
    on_stage: StageCallback | None = None,
    bundle: dict | None = None,
) -> GenomeReport:
    """Run the full deterministic pipeline on a FASTA file.

    Args:
        path: Path to the FASTA file on disk.
        original_name: Display name (e.g. the uploaded filename).
        species_confirmed: Whether the user confirmed reconstructed E. coli.
        on_stage: Optional progress callback invoked with each stage name.
        bundle: Optional pre-loaded model bundle.

    Returns:
        A :class:`GenomeReport`. Never contains the raw genome sequence. Upstream
        failures (invalid FASTA, AMRFinderPlus unavailable) surface as no-calls
        rather than mock predictions.
    """

    def _stage(name: str) -> None:
        logger.info("stage: %s", name)
        if on_stage is not None:
            on_stage(name)

    bundle = bundle if bundle is not None else load_bundle()

    _stage("validating")
    qc = validate_fasta(path, original_name=original_name)

    amr_result = None
    extraction = None

    if qc.valid:
        _stage("amrfinder")
        amr_result = amrfinder_mod.run_amrfinder(path)
        if amr_result.success:
            _stage("extracting")
            vocab = list(bundle["vectorizer"].feature_names_)
            extraction = extract_markers(amr_result.tsv_text, vocab)

    _stage("predicting")
    return predict_from_markers(
        markers=extraction.detected_markers if extraction else [],
        species_confirmed=species_confirmed,
        qc_report=qc,
        amrfinder_result=amr_result,
        marker_extraction=extraction,
        bundle=bundle,
    )
