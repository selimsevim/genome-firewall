"""Report serialization for export (Phase 13).

Produces a JSON report (full structured result) and a compact per-antibiotic CSV.
Neither ever includes the raw genome sequence.
"""

from __future__ import annotations

import csv
import io
import json

from .schemas import GenomeReport


def _ensure_dict(report: GenomeReport | dict) -> dict:
    return report.to_dict() if isinstance(report, GenomeReport) else report


def report_json(report: GenomeReport | dict, *, indent: int = 2) -> str:
    """Serialize a report to a JSON string (no raw sequence included)."""
    return json.dumps(_ensure_dict(report), indent=indent, sort_keys=False)


def report_csv(report: GenomeReport | dict) -> str:
    """Serialize the per-antibiotic predictions to a compact CSV string."""
    data = _ensure_dict(report)
    qc = data.get("qc") or {}
    amr = data.get("amrfinder") or {}
    markers = data.get("markers") or {}

    fields = [
        "checksum_sha256",
        "species_confirmed",
        "antibiotic",
        "predicted_response",
        "resistant_probability",
        "confidence",
        "no_call",
        "no_call_reason",
        "evidence_category",
        "recognized_marker_count",
        "unknown_marker_count",
        "marker_coverage",
        "amrfinder_version",
        "database_version",
        "timestamp",
    ]
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=fields)
    writer.writeheader()
    for pred in data.get("predictions", []):
        writer.writerow(
            {
                "checksum_sha256": qc.get("checksum_sha256", ""),
                "species_confirmed": data.get("species_confirmed"),
                "antibiotic": pred.get("antibiotic"),
                "predicted_response": pred.get("predicted_response"),
                "resistant_probability": pred.get("resistant_probability"),
                "confidence": pred.get("confidence"),
                "no_call": pred.get("no_call"),
                "no_call_reason": pred.get("no_call_reason"),
                "evidence_category": pred.get("evidence_category"),
                "recognized_marker_count": len(markers.get("known_model_markers", [])),
                "unknown_marker_count": len(markers.get("unknown_markers", [])),
                "marker_coverage": markers.get("marker_coverage"),
                "amrfinder_version": amr.get("amrfinder_version"),
                "database_version": amr.get("database_version"),
                "timestamp": data.get("timestamp"),
            }
        )
    return buffer.getvalue()
