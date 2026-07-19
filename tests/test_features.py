"""AMR marker parsing, normalization, and feature-vector tests (Phase 5 / 14)."""

from __future__ import annotations

from genome_firewall import features
from tests.conftest import make_amrfinder_tsv


def test_parse_pipe_delimited():
    assert features.parse_pipe_delimited("blaTEM-1|tet(A)|nan||gyrA_S83L") == [
        "blaTEM-1",
        "tet(A)",
        "gyrA_S83L",
    ]


def test_markers_to_feature_dict_dedup():
    d = features.markers_to_feature_dict(["blaTEM-1", "blaTEM-1", "tet(A)"])
    assert d == {"blaTEM-1": 1, "tet(A)": 1}


def test_parse_amrfinder_filters_non_amr(synthetic_tsv):
    symbols = features.parse_amrfinder_tsv(synthetic_tsv)
    # VIRULENCE (stx2) and STRESS (golS) rows dropped; duplicate blaTEM-1 kept here.
    assert "stx2" not in symbols
    assert "golS" not in symbols
    assert symbols.count("blaTEM-1") == 2
    assert "gyrA_S83L" in symbols


def test_extract_markers_classifies(synthetic_tsv, vocabulary):
    result = features.extract_markers(synthetic_tsv, vocabulary)
    assert "blaTEM-1" in result.known_model_markers
    assert "tet(A)" in result.known_model_markers
    assert "gyrA_S83L" in result.known_model_markers
    assert "zzzFakeGene-1" in result.unknown_markers
    # coverage = known / detected
    assert 0.0 < result.marker_coverage < 1.0
    # duplicates collapsed
    assert result.detected_markers.count("blaTEM-1") == 1


def test_unknown_markers_not_hidden(synthetic_tsv, vocabulary):
    result = features.extract_markers(synthetic_tsv, vocabulary)
    assert result.unknown_markers, "unknown markers must be surfaced, not hidden"


def test_normalization_whitespace(vocabulary):
    # Leading/trailing whitespace should still match a vocabulary token.
    result = features.classify_markers(["  blaTEM-1  ", "tet(A)"], vocabulary)
    assert "blaTEM-1" in result.known_model_markers
    assert "tet(A)" in result.known_model_markers


def test_empty_extraction():
    result = features.classify_markers([], ["blaTEM-1"])
    assert result.detected_markers == []
    assert result.marker_coverage == 0.0


def test_missing_symbol_column_raises():
    bad_tsv = "colA\tcolB\nx\ty\n"
    try:
        features.parse_amrfinder_tsv(bad_tsv)
    except ValueError as exc:
        assert "symbol column" in str(exc)
    else:
        raise AssertionError("expected ValueError for missing symbol column")


def test_gene_symbol_legacy_header(vocabulary):
    # AMRFinderPlus <= 3.x uses "Gene symbol" instead of "Element symbol".
    tsv = "Gene symbol\tType\nblaTEM-1\tAMR\ntet(A)\tAMR\n"
    result = features.extract_markers(tsv, vocabulary)
    assert "blaTEM-1" in result.known_model_markers
    assert "tet(A)" in result.known_model_markers
