"""End-to-end validation on held-out demo genomes (Phase 11).

For each downloaded demo FASTA this runs the full real pipeline:

    validate FASTA -> AMRFinderPlus -> extract markers -> predict (all 3 drugs)

It saves one structured JSON report per genome under ``outputs/demo_reports/``
and an aggregate ``outputs/demo_evaluation.csv`` that compares each prediction
with the held-out laboratory phenotype.

The expected phenotype is used ONLY for post-hoc comparison; it is never passed
into the inference function. End-to-end AMRFinderPlus features may differ from
the precomputed MicroBIGG-E training features - such mismatches are recorded,
not hidden.
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from genome_firewall import amrfinder, config, inference, pipeline  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger("run_demo_e2e")

MANIFEST_PATH = config.OUTPUT_DIR / "demo_manifest.csv"
EVALUATION_PATH = config.OUTPUT_DIR / "demo_evaluation.csv"

_EXPECTED_RESPONSE = {
    "resistant": config.RESPONSE_FAIL,
    "susceptible": config.RESPONSE_WORK,
}


def _prediction_for(report_dict: dict, antibiotic: str) -> dict | None:
    for pred in report_dict["predictions"]:
        if pred["antibiotic"] == antibiotic:
            return pred
    return None


def analyze_one(fasta_path: str, bundle: dict) -> dict:
    """Run the full shared pipeline on one FASTA and return the report dict.

    Demo genomes are curated E. coli assemblies, so species is confirmed. The
    held-out lab phenotype is never passed to the pipeline.
    """
    report = pipeline.analyze_fasta(
        fasta_path,
        original_name=Path(fasta_path).name,
        species_confirmed=True,
        bundle=bundle,
    )
    return report.to_dict()


def main() -> None:
    if not MANIFEST_PATH.exists():
        raise SystemExit(
            f"Missing {MANIFEST_PATH}. Run scripts/download_demo_genomes.sh first."
        )

    manifest = pd.read_csv(MANIFEST_PATH)
    downloaded = manifest[manifest["downloaded"] == "yes"]
    if downloaded.empty:
        raise SystemExit("No downloaded demo genomes found in the manifest.")

    config.DEMO_REPORT_DIR.mkdir(parents=True, exist_ok=True)
    bundle = inference.load_bundle()

    backend = amrfinder.detect_backend()
    logger.info("AMRFinderPlus backend: %s", backend)
    if backend == "none":
        logger.warning(
            "No AMRFinderPlus backend available; every prediction will be an "
            "AMRFINDER_FAILED no-call. Build the Docker image to run for real."
        )

    eval_rows: list[dict] = []
    reports_cache: dict[str, dict] = {}

    for _, row in downloaded.iterrows():
        asm = row["asm_acc"]
        antibiotic = row["antibiotic"]
        lab = row["lab_phenotype"]
        fasta = row["fasta_path"]

        if asm not in reports_cache:
            logger.info("Analyzing %s ...", asm)
            report = analyze_one(fasta, bundle)
            reports_cache[asm] = report
            (config.DEMO_REPORT_DIR / f"{asm}.json").write_text(
                json.dumps(report, indent=2), encoding="utf-8"
            )
        report = reports_cache[asm]

        pred = _prediction_for(report, antibiotic) or {}
        markers = report.get("markers") or {}
        amr_meta = report.get("amrfinder") or {}
        expected = _EXPECTED_RESPONSE.get(lab)
        predicted = pred.get("predicted_response")
        no_call = bool(pred.get("no_call"))
        agreement = (
            "n/a (no-call)"
            if no_call
            else ("match" if predicted == expected else "mismatch")
        )

        eval_rows.append(
            {
                "asm_acc": asm,
                "antibiotic": antibiotic,
                "lab_phenotype": lab,
                "predicted_response": predicted,
                "resistant_probability": pred.get("resistant_probability"),
                "confidence": pred.get("confidence"),
                "no_call": no_call,
                "no_call_reason": pred.get("no_call_reason"),
                "recognized_marker_count": len(markers.get("known_model_markers", [])),
                "unknown_marker_count": len(markers.get("unknown_markers", [])),
                "marker_coverage": markers.get("marker_coverage"),
                "amrfinder_version": amr_meta.get("amrfinder_version"),
                "agreement": agreement,
            }
        )

    eval_df = pd.DataFrame(eval_rows)
    eval_df.to_csv(EVALUATION_PATH, index=False)

    print(eval_df.to_string(index=False))
    print(f"\nReports: {config.DEMO_REPORT_DIR}")
    print(f"Evaluation: {EVALUATION_PATH}")

    called = eval_df[~eval_df["no_call"]]
    if not called.empty:
        acc = (called["agreement"] == "match").mean()
        print(f"\nCalled predictions: {len(called)}/{len(eval_df)}; agreement={acc:.2%}")
    else:
        print("\nNo called predictions (all no-call).")


if __name__ == "__main__":
    main()
