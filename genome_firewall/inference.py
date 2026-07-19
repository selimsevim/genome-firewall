"""Deterministic inference and no-call logic (Phases 6 and 8).

Predictions are fully deterministic and independent of any LLM. The model
bundle is loaded once and cached. Given a set of AMR markers (and optional
upstream stage results), the pipeline returns a structured
:class:`~genome_firewall.schemas.GenomeReport`.

The species gate is honest and limited: this prototype supports reconstructed
Escherichia coli only, requires explicit user confirmation, and performs no
sample-level molecular-target verification.
"""

from __future__ import annotations

import datetime
import logging
from functools import lru_cache

import joblib

from . import config, evidence
from .features import classify_markers, markers_to_feature_dict
from .schemas import (
    AMRFinderResult,
    AntibioticPrediction,
    GenomeReport,
    MarkerExtraction,
    QCReport,
)

logger = logging.getLogger(__name__)

# Documented, honest species/antibiotic compatibility matrix (Phase 8).
SPECIES_COMPATIBILITY: dict[str, tuple[str, ...]] = {
    config.SUPPORTED_SPECIES: config.SUPPORTED_DRUGS,
}


class ModelBundleError(RuntimeError):
    """Raised when the model bundle is missing or structurally inconsistent."""


@lru_cache(maxsize=1)
def load_bundle(path: str | None = None):
    """Load and cache the model bundle from disk.

    Raises:
        ModelBundleError: if the file is missing.
    """
    bundle_path = path or str(config.BUNDLE_PATH)
    try:
        bundle = joblib.load(bundle_path)
    except FileNotFoundError as exc:  # pragma: no cover - trivial
        raise ModelBundleError(
            f"Model bundle not found at {bundle_path}. Run: python src/train.py"
        ) from exc
    return bundle


def _bundle_is_consistent(bundle: dict) -> bool:
    """Return True if the bundle has every structure inference relies on."""
    required = {"vectorizer", "models", "calibrators", "no_call_thresholds", "supported_drugs"}
    if not required.issubset(bundle):
        return False
    vectorizer = bundle["vectorizer"]
    if not hasattr(vectorizer, "feature_names_"):
        return False
    for drug in bundle["supported_drugs"]:
        if drug not in bundle["models"] or drug not in bundle["calibrators"]:
            return False
    return True


def _now_iso() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def _calibrated_probability(bundle: dict, drug: str, matrix) -> float:
    """Return the calibrated P(resistant) for one drug and feature matrix."""
    model = bundle["models"][drug]
    calibrator = bundle["calibrators"][drug]
    score = model.decision_function(matrix).reshape(-1, 1)
    return float(calibrator.predict_proba(score)[0, 1])


def _global_no_call_reason(
    species_confirmed: bool,
    qc_report: QCReport | None,
    amrfinder_result: AMRFinderResult | None,
    bundle_ok: bool,
) -> str | None:
    """Return an input-level no-call reason that overrides all antibiotics."""
    if not bundle_ok:
        return config.NoCallReason.MODEL_ERROR
    if not species_confirmed:
        return config.NoCallReason.SPECIES_NOT_CONFIRMED
    if qc_report is not None and not qc_report.valid:
        return config.NoCallReason.FASTA_QC_FAILED
    if amrfinder_result is not None and not amrfinder_result.success:
        return config.NoCallReason.AMRFINDER_FAILED
    return None


def _predict_single(
    bundle: dict,
    drug: str,
    extraction: MarkerExtraction,
    global_reason: str | None,
) -> AntibioticPrediction:
    """Produce a deterministic prediction for one antibiotic."""
    # A broken/missing bundle cannot be introspected for evidence.
    if global_reason == config.NoCallReason.MODEL_ERROR:
        return AntibioticPrediction(
            antibiotic=drug,
            predicted_response=config.RESPONSE_NO_CALL,
            resistant_probability=None,
            confidence=None,
            no_call=True,
            no_call_reason=global_reason,
            evidence_category=config.EvidenceCategory.CONFLICTING,
            detected_known_markers=extraction.known_model_markers,
            detected_unknown_markers=extraction.unknown_markers,
            model_limitations=["Model bundle is missing or inconsistent."],
        )

    vectorizer = bundle["vectorizer"]
    feature_names = list(vectorizer.feature_names_)
    threshold = bundle["no_call_thresholds"][drug]

    known = extraction.known_model_markers
    unknown = extraction.unknown_markers
    detected = extraction.detected_markers

    coefficients = evidence.coefficient_map(bundle["models"][drug], feature_names)
    positive, negative = evidence.present_associations(coefficients, known)

    limitations = [
        evidence.ASSOCIATION_DISCLAIMER,
        f"Model trained only on E. coli and {', '.join(config.SUPPORTED_DRUGS)}.",
    ]
    if unknown:
        limitations.append(
            f"{len(unknown)} detected marker(s) were not in the training "
            "vocabulary and could not inform the model."
        )

    # Input-level override: no probability is computed.
    if global_reason is not None:
        return AntibioticPrediction(
            antibiotic=drug,
            predicted_response=config.RESPONSE_NO_CALL,
            resistant_probability=None,
            confidence=None,
            no_call=True,
            no_call_reason=global_reason,
            evidence_category=config.EvidenceCategory.CONFLICTING,
            detected_known_markers=known,
            detected_unknown_markers=unknown,
            top_positive_associations=positive,
            top_negative_associations=negative,
            model_limitations=limitations,
        )

    matrix = vectorizer.transform([markers_to_feature_dict(detected)])
    probability = _calibrated_probability(bundle, drug, matrix)

    # Provisional decision from the calibrated probability band.
    if probability >= threshold:
        response = config.RESPONSE_FAIL
    elif probability <= 1.0 - threshold:
        response = config.RESPONSE_WORK
    else:
        response = config.RESPONSE_NO_CALL

    no_call_reason: str | None = None

    # Conservative marker-based overrides (order matters).
    if detected and extraction.marker_coverage < config.MIN_MARKER_COVERAGE:
        response = config.RESPONSE_NO_CALL
        no_call_reason = config.NoCallReason.OUT_OF_DISTRIBUTION_MARKERS
    elif not known:
        # Zero recognized markers: only an extremely strong probability calls.
        strong = config.ZERO_MARKER_STRONG_PROB
        if probability >= strong:
            response = config.RESPONSE_FAIL
        elif probability <= 1.0 - strong:
            response = config.RESPONSE_WORK
        else:
            response = config.RESPONSE_NO_CALL
            no_call_reason = config.NoCallReason.NO_RECOGNIZED_FEATURES
    elif response == config.RESPONSE_NO_CALL:
        no_call_reason = config.NoCallReason.LOW_MODEL_CONFIDENCE

    no_call = response == config.RESPONSE_NO_CALL
    if no_call and no_call_reason is None:
        no_call_reason = config.NoCallReason.LOW_MODEL_CONFIDENCE

    if response == config.RESPONSE_FAIL:
        confidence = probability
    elif response == config.RESPONSE_WORK:
        confidence = 1.0 - probability
    else:
        confidence = max(probability, 1.0 - probability)

    category = evidence.categorize_evidence(known, positive, negative, no_call, response)

    return AntibioticPrediction(
        antibiotic=drug,
        predicted_response=response,
        resistant_probability=round(probability, 4),
        confidence=round(confidence, 4),
        no_call=no_call,
        no_call_reason=no_call_reason,
        evidence_category=category,
        detected_known_markers=known,
        detected_unknown_markers=unknown,
        top_positive_associations=positive,
        top_negative_associations=negative,
        model_limitations=limitations,
    )


def predict_from_markers(
    markers: list[str],
    *,
    species_confirmed: bool = True,
    qc_report: QCReport | None = None,
    amrfinder_result: AMRFinderResult | None = None,
    marker_extraction: MarkerExtraction | None = None,
    bundle: dict | None = None,
) -> GenomeReport:
    """Run deterministic inference for all supported antibiotics.

    Args:
        markers: Detected AMR marker symbols. Ignored if ``marker_extraction``
            is supplied.
        species_confirmed: Whether the user confirmed the input is reconstructed
            E. coli. If ``False`` every antibiotic is a no-call.
        qc_report: Optional FASTA QC result; an invalid report forces no-call.
        amrfinder_result: Optional AMRFinderPlus result; a failed run forces
            no-call.
        marker_extraction: Optional pre-computed extraction (from real TSV).
        bundle: Optional pre-loaded bundle (mainly for tests).

    Returns:
        A :class:`GenomeReport`. Never contains the raw genome sequence.
    """
    bundle = bundle if bundle is not None else load_bundle()
    bundle_ok = _bundle_is_consistent(bundle)

    if bundle_ok:
        vocabulary = list(bundle["vectorizer"].feature_names_)
        extraction = (
            marker_extraction
            if marker_extraction is not None
            else classify_markers(markers, vocabulary)
        )
    else:
        extraction = marker_extraction or MarkerExtraction(detected_markers=sorted(set(markers)))

    global_reason = _global_no_call_reason(
        species_confirmed, qc_report, amrfinder_result, bundle_ok
    )

    predictions: list[AntibioticPrediction] = []
    drugs = bundle["supported_drugs"] if bundle_ok else config.SUPPORTED_DRUGS
    for drug in drugs:
        predictions.append(_predict_single(bundle, drug, extraction, global_reason))

    limitations = [
        config.SPECIES_GATE_NOTE,
        "Locally generated AMRFinderPlus features may differ from the "
        "precomputed MicroBIGG-E training features.",
        "No species identification is performed; species is user-asserted.",
        evidence.ASSOCIATION_DISCLAIMER,
    ]

    return GenomeReport(
        species_confirmed=species_confirmed,
        supported_species=config.SUPPORTED_SPECIES,
        qc=qc_report.to_dict() if qc_report is not None else None,
        amrfinder=amrfinder_result.metadata() if amrfinder_result is not None else None,
        markers=extraction.to_dict(),
        predictions=[p.to_dict() for p in predictions],
        limitations=limitations,
        lab_confirmation_statement=config.LAB_CONFIRMATION_WARNING_FULL,
        species_gate_note=config.SPECIES_GATE_NOTE,
        timestamp=_now_iso(),
    )
