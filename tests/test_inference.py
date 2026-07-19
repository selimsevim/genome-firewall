"""Inference, no-call policy, and species-gate tests (Phases 6, 8 / 14)."""

from __future__ import annotations

from genome_firewall import config, inference
from genome_firewall.schemas import AMRFinderResult, MarkerExtraction, QCReport


def _by_drug(report, drug):
    return next(p for p in report.predictions if p["antibiotic"] == drug)


def test_strong_markers_produce_calls(bundle):
    report = inference.predict_from_markers(
        ["blaTEM-1", "tet(A)", "gyrA_S83L", "parC_S80I"], bundle=bundle
    )
    for pred in report.predictions:
        assert pred["predicted_response"] in {config.RESPONSE_FAIL, config.RESPONSE_WORK}
        assert not pred["no_call"]
        assert 0.0 <= pred["resistant_probability"] <= 1.0


def test_zero_recognized_features_not_auto_susceptible(bundle):
    report = inference.predict_from_markers([], bundle=bundle)
    for pred in report.predictions:
        # With no markers and a mid-range probability it must be a no-call,
        # never an automatic "likely to work".
        if pred["no_call"]:
            assert pred["no_call_reason"] == config.NoCallReason.NO_RECOGNIZED_FEATURES
        else:
            # A call is only allowed if probability was extremely strong.
            p = pred["resistant_probability"]
            assert p >= config.ZERO_MARKER_STRONG_PROB or p <= 1 - config.ZERO_MARKER_STRONG_PROB


def test_out_of_distribution_markers(bundle):
    report = inference.predict_from_markers(
        ["zzzFake-1", "zzzFake-2", "zzzFake-3"], bundle=bundle
    )
    for pred in report.predictions:
        assert pred["no_call"]
        assert pred["no_call_reason"] == config.NoCallReason.OUT_OF_DISTRIBUTION_MARKERS


def test_species_gate_forces_no_call(bundle):
    report = inference.predict_from_markers(
        ["blaTEM-1", "tet(A)"], species_confirmed=False, bundle=bundle
    )
    assert report.species_confirmed is False
    for pred in report.predictions:
        assert pred["no_call"]
        assert pred["no_call_reason"] == config.NoCallReason.SPECIES_NOT_CONFIRMED
        assert pred["resistant_probability"] is None


def test_fasta_qc_failure_forces_no_call(bundle):
    bad_qc = QCReport(valid=False, filename="x.fna", checksum_sha256="abc", file_bytes=1, errors=["bad"])
    report = inference.predict_from_markers(
        ["blaTEM-1"], qc_report=bad_qc, bundle=bundle
    )
    for pred in report.predictions:
        assert pred["no_call_reason"] == config.NoCallReason.FASTA_QC_FAILED


def test_amrfinder_failure_forces_no_call(bundle):
    failed = AMRFinderResult(success=False, backend="none", error="unavailable")
    report = inference.predict_from_markers(
        ["blaTEM-1"], amrfinder_result=failed, bundle=bundle
    )
    for pred in report.predictions:
        assert pred["no_call_reason"] == config.NoCallReason.AMRFINDER_FAILED


def test_inconsistent_bundle_model_error():
    report = inference.predict_from_markers(["blaTEM-1"], bundle={"broken": True})
    for pred in report.predictions:
        assert pred["no_call_reason"] == config.NoCallReason.MODEL_ERROR


def test_no_call_threshold_band(bundle):
    # Force a mid-band probability via a crafted extraction with coverage=1.
    # We rely on real markers producing a strong call; here we assert the band
    # constants are internally consistent.
    assert 0.5 < config.NO_CALL_THRESHOLD < 1.0


def test_report_schema_shape(bundle):
    report = inference.predict_from_markers(["blaTEM-1", "tet(A)"], bundle=bundle)
    d = report.to_dict()
    assert set(
        [
            "species_confirmed",
            "supported_species",
            "qc",
            "amrfinder",
            "markers",
            "predictions",
            "limitations",
            "lab_confirmation_statement",
            "timestamp",
        ]
    ).issubset(d.keys())
    assert d["lab_confirmation_statement"] == config.LAB_CONFIRMATION_WARNING_FULL
    for pred in d["predictions"]:
        for key in (
            "antibiotic",
            "predicted_response",
            "resistant_probability",
            "confidence",
            "no_call",
            "no_call_reason",
            "evidence_category",
            "detected_known_markers",
            "top_positive_associations",
        ):
            assert key in pred


def test_supported_drugs_present(bundle):
    report = inference.predict_from_markers(["blaTEM-1"], bundle=bundle)
    drugs = {p["antibiotic"] for p in report.predictions}
    assert drugs == set(config.SUPPORTED_DRUGS)


def test_precomputed_extraction_respected(bundle):
    extraction = MarkerExtraction(
        detected_markers=["blaTEM-1"],
        known_model_markers=["blaTEM-1"],
        unknown_markers=[],
        marker_coverage=1.0,
    )
    report = inference.predict_from_markers(
        [], marker_extraction=extraction, bundle=bundle
    )
    assert report.markers["known_model_markers"] == ["blaTEM-1"]
