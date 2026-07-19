"""Optional plain-language explanation layer (Phase 16).

The deterministic pipeline is the source of truth. This module only *rewrites*
an already-generated structured report into plain language.

* It never sees or sends the genome sequence - only the structured report.
* It must not change predictions, probabilities, confidence, no-call state, or
  evidence, and must not give treatment, dosage, or organism-modification advice.
* A static deterministic explanation is always available; the OpenAI path is
  strictly optional and the app is fully functional without it.
"""

from __future__ import annotations

import json
import logging
import os

from . import config

logger = logging.getLogger(__name__)

OPENAI_MODEL = os.environ.get("GENOME_FIREWALL_OPENAI_MODEL", "gpt-4o-mini")

_SYSTEM_PROMPT = (
    "You are a careful scientific writing assistant for a research prototype "
    "that predicts antibiotic response for reconstructed Escherichia coli "
    "genomes. You will be given a STRUCTURED JSON report that was already "
    "produced by a deterministic model. Rewrite it into clear plain language "
    "for a technical but non-specialist reader. Strict rules: do NOT change any "
    "prediction, probability, confidence value, no-call state, or evidence; do "
    "NOT invent markers or numbers; do NOT give treatment, dosage, prescribing, "
    "or organism-modification advice; do NOT claim clinical validity or species "
    "identification. Always end by reminding the reader this is a research "
    "prototype whose predictions must be confirmed with standard phenotypic "
    "laboratory testing."
)


def openai_available() -> bool:
    """True only if an API key is set and the openai SDK is importable."""
    if not os.environ.get("OPENAI_API_KEY"):
        return False
    try:
        import openai  # noqa: F401
    except ImportError:
        return False
    return True


def _sanitize(report: dict) -> dict:
    """Return a copy of the report safe to send (defensive; no sequence exists)."""
    safe = dict(report)
    # QC never contains sequence, but drop nothing sensitive is needed; keep as-is.
    return safe


def static_explanation(report: dict) -> str:
    """Deterministic plain-language summary built without any LLM."""
    lines: list[str] = []
    if not report.get("species_confirmed", False):
        lines.append(
            "The E. coli species assumption was not confirmed, so every "
            "antibiotic result is a no-call."
        )

    qc = report.get("qc") or {}
    if qc:
        status = "passed" if qc.get("valid") else "failed"
        lines.append(
            f"FASTA quality check {status}: {qc.get('num_records', 0)} contigs, "
            f"{qc.get('total_bases', 0):,} bp, GC {qc.get('gc_percent', 0)}%."
        )

    markers = report.get("markers") or {}
    if markers:
        lines.append(
            f"AMR markers detected: {len(markers.get('detected_markers', []))} "
            f"({len(markers.get('known_model_markers', []))} recognized by the "
            f"model, {len(markers.get('unknown_markers', []))} not in the "
            f"training vocabulary)."
        )

    for pred in report.get("predictions", []):
        drug = pred.get("antibiotic")
        response = pred.get("predicted_response")
        if pred.get("no_call"):
            lines.append(
                f"- {drug}: no-call ({pred.get('no_call_reason')}). "
                f"Evidence: {pred.get('evidence_category')}."
            )
        else:
            prob = pred.get("resistant_probability")
            lines.append(
                f"- {drug}: {response} (calibrated P(resistant) = {prob}). "
                f"Evidence: {pred.get('evidence_category')}."
            )

    lines.append("")
    lines.append(config.LAB_CONFIRMATION_WARNING_FULL)
    return "\n".join(lines)


def llm_explanation(report: dict) -> str:
    """Plain-language explanation via OpenAI, or the static fallback.

    Never raises: any error falls back to :func:`static_explanation`.
    """
    if not openai_available():
        return static_explanation(report)

    try:
        from openai import OpenAI

        client = OpenAI()
        payload = json.dumps(_sanitize(report), indent=2)
        response = client.chat.completions.create(
            model=OPENAI_MODEL,
            temperature=0,
            messages=[
                {"role": "system", "content": _SYSTEM_PROMPT},
                {
                    "role": "user",
                    "content": (
                        "Rewrite this structured report into plain language, "
                        "obeying every rule:\n\n" + payload
                    ),
                },
            ],
        )
        text = response.choices[0].message.content or ""
        text = text.strip()
        if config.LAB_CONFIRMATION_WARNING not in text and "laboratory" not in text.lower():
            text += "\n\n" + config.LAB_CONFIRMATION_WARNING_FULL
        return text
    except Exception as exc:  # noqa: BLE001 - optional path must never break the app
        logger.warning("OpenAI explanation failed; using static fallback: %s", exc)
        return static_explanation(report)
