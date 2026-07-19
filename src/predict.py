"""Deterministic CLI prediction from AMR markers or a FASTA file.

Two modes:

  # From pre-computed pipe-delimited markers (no AMRFinderPlus needed):
  python src/predict.py --features "blaTEM-1|tet(A)|gyrA_S83L"

  # From a FASTA file (runs the full validate -> AMRFinderPlus -> predict chain):
  python src/predict.py --fasta path/to/genome.fna --confirm-ecoli

The prediction is fully deterministic and independent of any LLM.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from genome_firewall import amrfinder, config, inference  # noqa: E402
from genome_firewall.fasta_validation import validate_fasta  # noqa: E402
from genome_firewall.features import extract_markers, parse_pipe_delimited  # noqa: E402


def _print_report(report) -> None:
    for pred in report.predictions:
        prob = pred["resistant_probability"]
        conf = pred["confidence"]
        prob_s = f"{prob:.3f}" if prob is not None else "  n/a"
        conf_s = f"{conf:.3f}" if conf is not None else "  n/a"
        reason = f" [{pred['no_call_reason']}]" if pred["no_call_reason"] else ""
        print(
            f"{pred['antibiotic']:14} {pred['predicted_response']:15} "
            f"P(resistant)={prob_s} confidence={conf_s}{reason}"
        )
    print("\n" + config.LAB_CONFIRMATION_WARNING_FULL)


def _from_features(features: str) -> None:
    markers = parse_pipe_delimited(features)
    report = inference.predict_from_markers(markers)
    _print_report(report)
    _maybe_dump(report)


def _from_fasta(fasta: str, confirm: bool, dump: bool) -> None:
    qc = validate_fasta(fasta)
    if not qc.valid:
        print("FASTA validation FAILED:")
        for err in qc.errors:
            print(f"  - {err}")

    amr_result = None
    extraction = None
    if qc.valid:
        amr_result = amrfinder.run_amrfinder(fasta)
        if amr_result.success:
            bundle = inference.load_bundle()
            vocab = list(bundle["vectorizer"].feature_names_)
            extraction = extract_markers(amr_result.tsv_text, vocab)
        else:
            print(f"AMRFinderPlus FAILED ({amr_result.backend}): {amr_result.error}")

    report = inference.predict_from_markers(
        markers=extraction.detected_markers if extraction else [],
        species_confirmed=confirm,
        qc_report=qc,
        amrfinder_result=amr_result,
        marker_extraction=extraction,
    )
    _print_report(report)
    _maybe_dump(report, force=dump)


_dump_path: str | None = None


def _maybe_dump(report, force: bool = False) -> None:
    if _dump_path:
        Path(_dump_path).write_text(json.dumps(report.to_dict(), indent=2), encoding="utf-8")
        print(f"\nWrote JSON report to {_dump_path}")


def main() -> None:
    global _dump_path
    parser = argparse.ArgumentParser(description="Genome Firewall deterministic prediction.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--features", help="Pipe-delimited markers, e.g. blaTEM-1|tet(A)|gyrA_S83L")
    group.add_argument("--fasta", help="Path to a reconstructed E. coli FASTA file")
    parser.add_argument(
        "--confirm-ecoli",
        action="store_true",
        help="Confirm the FASTA is reconstructed, quality-checked E. coli (required for --fasta).",
    )
    parser.add_argument("--json-out", help="Optional path to write the full JSON report.")
    args = parser.parse_args()
    _dump_path = args.json_out

    if args.features is not None:
        _from_features(args.features)
    else:
        if not args.confirm_ecoli:
            print(
                "Note: --confirm-ecoli not set; all antibiotics will be a "
                "SPECIES_NOT_CONFIRMED no-call.\n"
            )
        _from_fasta(args.fasta, args.confirm_ecoli, dump=bool(args.json_out))


if __name__ == "__main__":
    main()
