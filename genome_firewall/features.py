"""AMR marker parsing, normalization, and feature-vector construction (Phase 5).

The training features are the pipe-delimited AMRFinderPlus *element symbols*
(genes such as ``tet(A)`` and resistance point mutations such as ``gyrA_S83L``).
The model vectorizer vocabulary was inspected and confirmed to contain exactly
these element-symbol tokens, so the mapping column from AMRFinderPlus TSV output
is the **Element symbol** column (``Gene symbol`` in AMRFinderPlus <= 3.x).

Only ``Element type == AMR`` rows are kept; VIRULENCE and STRESS-response
elements are deliberately excluded.
"""

from __future__ import annotations

import csv
import io
import logging
import re

from . import config
from .schemas import MarkerExtraction

logger = logging.getLogger(__name__)


# --------------------------------------------------------------------------- #
# Shared marker <-> feature helpers (used by training and inference)
# --------------------------------------------------------------------------- #
def parse_pipe_delimited(value: str) -> list[str]:
    """Split a pipe-delimited AMR-marker string into clean tokens.

    Empty tokens and literal ``nan`` (from missing CSV cells) are dropped.
    """
    tokens: list[str] = []
    for marker in str(value).split("|"):
        marker = marker.strip()
        if marker and marker.lower() != "nan":
            tokens.append(marker)
    return tokens


def markers_to_feature_dict(markers: list[str]) -> dict[str, int]:
    """Convert a list of marker tokens into a binary feature dictionary.

    Duplicate markers collapse to a single ``1`` (presence/absence encoding),
    matching how the training vectorizer was fit.
    """
    return {marker: 1 for marker in markers if marker}


def feature_dict(value: str) -> dict[str, int]:
    """Backwards-compatible helper: pipe-delimited string -> feature dict."""
    return markers_to_feature_dict(parse_pipe_delimited(value))


# --------------------------------------------------------------------------- #
# Normalization
# --------------------------------------------------------------------------- #
def normalize_symbol(symbol: str) -> str:
    """Normalize a marker symbol for exact matching (whitespace only)."""
    return re.sub(r"\s+", "", str(symbol).strip())


def _loose_key(symbol: str) -> str:
    """Aggressive key for tolerant matching (case/format differences)."""
    return re.sub(r"[^a-z0-9]", "", str(symbol).lower())


def build_vocabulary_index(vocabulary: list[str]) -> tuple[dict[str, str], dict[str, str]]:
    """Return (exact-index, loose-index) mapping normalized tokens to canonical.

    The loose index only keeps keys that map unambiguously to a single canonical
    token to avoid spurious matches.
    """
    exact: dict[str, str] = {}
    loose_counts: dict[str, set[str]] = {}
    for token in vocabulary:
        exact[normalize_symbol(token)] = token
        loose_counts.setdefault(_loose_key(token), set()).add(token)
    loose = {
        key: next(iter(values))
        for key, values in loose_counts.items()
        if len(values) == 1
    }
    return exact, loose


# --------------------------------------------------------------------------- #
# AMRFinderPlus TSV parsing
# --------------------------------------------------------------------------- #
def _pick_column(fieldnames: list[str], candidates: tuple[str, ...]) -> str | None:
    """Return the first candidate header present (case-insensitive)."""
    lowered = {name.lower(): name for name in fieldnames}
    for candidate in candidates:
        if candidate.lower() in lowered:
            return lowered[candidate.lower()]
    return None


def parse_amrfinder_tsv(tsv_text: str) -> list[str]:
    """Parse AMRFinderPlus TSV text into a list of AMR element symbols.

    Rows whose element type is not ``AMR`` (e.g. VIRULENCE, STRESS) are skipped.
    Duplicate symbols are preserved here; deduplication happens in
    :func:`extract_markers`.

    Raises:
        ValueError: if no usable symbol column can be located.
    """
    handle = io.StringIO(tsv_text)
    reader = csv.DictReader(handle, delimiter="\t")
    if not reader.fieldnames:
        return []

    symbol_col = _pick_column(list(reader.fieldnames), config.MARKER_SYMBOL_COLUMNS)
    if symbol_col is None:
        raise ValueError(
            "AMRFinderPlus output has no recognizable symbol column "
            f"(looked for {config.MARKER_SYMBOL_COLUMNS}); "
            f"got headers: {reader.fieldnames}"
        )
    type_col = _pick_column(list(reader.fieldnames), config.ELEMENT_TYPE_COLUMNS)

    symbols: list[str] = []
    for row in reader:
        symbol = (row.get(symbol_col) or "").strip()
        if not symbol or symbol.upper() == "NA":
            continue
        if type_col is not None:
            element_type = (row.get(type_col) or "").strip().upper()
            # Keep only AMR elements when a type column is present.
            if element_type and element_type not in config.AMR_ELEMENT_TYPES:
                continue
        symbols.append(symbol)
    return symbols


def extract_markers(tsv_text: str, vocabulary: list[str]) -> MarkerExtraction:
    """Extract, normalize, and classify AMR markers against the model vocabulary.

    Args:
        tsv_text: Raw AMRFinderPlus TSV output.
        vocabulary: The model vectorizer feature names.

    Returns:
        A :class:`MarkerExtraction` with detected / known / unknown markers and
        the marker-coverage fraction. Unknown markers are never hidden.
    """
    raw_symbols = parse_amrfinder_tsv(tsv_text)
    return classify_markers(raw_symbols, vocabulary)


def classify_markers(raw_symbols: list[str], vocabulary: list[str]) -> MarkerExtraction:
    """Classify already-extracted AMR symbols against the model vocabulary."""
    exact_index, loose_index = build_vocabulary_index(vocabulary)

    detected: list[str] = []
    known: list[str] = []
    unknown: list[str] = []
    seen: set[str] = set()

    for symbol in raw_symbols:
        norm = normalize_symbol(symbol)
        if not norm:
            continue

        canonical = exact_index.get(norm)
        if canonical is None:
            canonical = loose_index.get(_loose_key(symbol))

        display = canonical if canonical is not None else symbol
        if display in seen:
            continue
        seen.add(display)

        detected.append(display)
        if canonical is not None:
            known.append(canonical)
        else:
            unknown.append(display)

    coverage = (len(known) / len(detected)) if detected else 0.0
    result = MarkerExtraction(
        detected_markers=sorted(detected),
        known_model_markers=sorted(known),
        unknown_markers=sorted(unknown),
        marker_coverage=round(coverage, 4),
    )
    logger.info(
        "Extracted %d markers (%d known, %d unknown, coverage %.2f)",
        len(detected),
        len(known),
        len(unknown),
        coverage,
    )
    return result
