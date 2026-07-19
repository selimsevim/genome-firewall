"""Genome Firewall - Streamlit research prototype (Phases 12, 13, 16).

Four tabs: Analyze Genome, Example Genomes, Model Performance, and
Methodology & Limitations. Predictions are produced by the deterministic
pipeline in the ``genome_firewall`` package; the optional OpenAI layer only
rewrites an already-generated report into plain language.

This is a research prototype. It never provides treatment or dosage advice,
never claims clinical validity, and never identifies species.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from genome_firewall import amrfinder, config, explain, pipeline, report  # noqa: E402
from genome_firewall.inference import ModelBundleError, load_bundle  # noqa: E402
from genome_firewall.schemas import GenomeReport  # noqa: E402

st.set_page_config(page_title="Genome Firewall", page_icon="🧬", layout="wide")

_STAGE_LABELS = {
    "validating": "Validating FASTA…",
    "amrfinder": "Running AMRFinderPlus…",
    "extracting": "Extracting AMR markers…",
    "predicting": "Generating predictions…",
}


# --------------------------------------------------------------------------- #
# Shared rendering helpers
# --------------------------------------------------------------------------- #
def mandatory_warning() -> None:
    st.warning(
        "**Research prototype.** Confirm every prediction with standard "
        "phenotypic laboratory testing. This system must not make treatment "
        "decisions autonomously."
    )


def privacy_note() -> None:
    st.caption(
        "Privacy: uploaded files are processed in a temporary directory, "
        "deleted immediately after analysis, and are never stored or used for "
        "model training. The raw genome sequence is never included in exports."
    )


def render_qc(qc: dict | None) -> None:
    st.subheader("A. Genome QC summary")
    if not qc:
        st.info("No QC report available.")
        return
    status = "✅ valid" if qc.get("valid") else "❌ invalid"
    cols = st.columns(4)
    cols[0].metric("Contigs", f"{qc.get('num_records', 0):,}")
    cols[1].metric("Total length (bp)", f"{qc.get('total_bases', 0):,}")
    cols[2].metric("GC %", qc.get("gc_percent", 0))
    cols[3].metric("N %", qc.get("n_percent", 0))
    st.write(
        f"**File:** {qc.get('filename', '?')} &nbsp;|&nbsp; "
        f"**Validation:** {status} &nbsp;|&nbsp; "
        f"**N50:** {qc.get('n50', 0):,} bp"
    )
    st.caption(f"SHA-256: `{qc.get('checksum_sha256', '')}`")
    for err in qc.get("errors", []):
        st.error(err)
    for warn in qc.get("warnings", []):
        st.info(warn)
    st.caption(
        "QC statistics are descriptive only and do not prove the genome is "
        "Escherichia coli."
    )


def render_response_table(report_dict: dict) -> None:
    st.subheader("B. Antibiotic response")
    rows = []
    for pred in report_dict.get("predictions", []):
        prob = pred.get("resistant_probability")
        conf = pred.get("confidence")
        rows.append(
            {
                "Antibiotic": pred.get("antibiotic"),
                "Prediction": pred.get("predicted_response"),
                "Confidence": "—" if conf is None else f"{conf:.3f}",
                "P(resistant)": "—" if prob is None else f"{prob:.3f}",
                "Evidence category": pred.get("evidence_category"),
                "No-call reason": pred.get("no_call_reason") or "—",
            }
        )
    st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)
    st.caption(
        "Wording: **Likely to fail** = predicted resistant; "
        "**Likely to work** = predicted susceptible; **No-call** = withheld."
    )


def render_evidence(report_dict: dict) -> None:
    st.subheader("C. Evidence per antibiotic")
    st.caption("Feature weights below are statistical model associations, not proven biological mechanisms.")
    for pred in report_dict.get("predictions", []):
        drug = pred.get("antibiotic")
        with st.expander(f"{drug} — {pred.get('predicted_response')}"):
            known = pred.get("detected_known_markers", [])
            unknown = pred.get("detected_unknown_markers", [])
            st.markdown(
                f"**Detected recognized markers ({len(known)}):** "
                + (", ".join(f"`{m}`" for m in known) or "_none_")
            )
            pos = pred.get("top_positive_associations", [])
            neg = pred.get("top_negative_associations", [])
            colp, coln = st.columns(2)
            with colp:
                st.markdown("**Present features → resistance** (model association)")
                if pos:
                    st.dataframe(
                        pd.DataFrame(pos)[["marker", "coefficient"]],
                        hide_index=True,
                        use_container_width=True,
                    )
                else:
                    st.write("_none_")
            with coln:
                st.markdown("**Present features → susceptibility** (model association)")
                if neg:
                    st.dataframe(
                        pd.DataFrame(neg)[["marker", "coefficient"]],
                        hide_index=True,
                        use_container_width=True,
                    )
                else:
                    st.write("_none_")
            if unknown:
                st.markdown(
                    f"**Unknown markers ({len(unknown)}):** "
                    + ", ".join(f"`{m}`" for m in unknown)
                )
                st.caption(
                    "Detected by AMRFinderPlus but not present in the training "
                    "vocabulary."
                )
            st.caption(f"Marker coverage: {(report_dict.get('markers') or {}).get('marker_coverage', 0)}")
            for lim in pred.get("model_limitations", []):
                st.caption(f"• {lim}")


def render_explanation(report_dict: dict) -> None:
    with st.expander("Plain-language explanation (optional)"):
        if explain.openai_available():
            if st.button("Generate with OpenAI", key=f"llm_{report_dict.get('timestamp')}"):
                with st.spinner("Rewriting the structured report…"):
                    st.write(explain.llm_explanation(report_dict))
            st.caption(
                "OpenAI only rewrites the structured report; it cannot change "
                "predictions, probabilities, confidence, no-call state, or evidence."
            )
        else:
            st.write(explain.static_explanation(report_dict))
            st.caption(
                "Deterministic static explanation (no OPENAI_API_KEY set). Set "
                "OPENAI_API_KEY and `pip install openai` to enable the optional "
                "plain-language rewrite."
            )


def render_exports(report_dict: dict, stem: str) -> None:
    st.subheader("Export report")
    col1, col2 = st.columns(2)
    col1.download_button(
        "Download JSON report",
        data=report.report_json(report_dict),
        file_name=f"{stem}_genome_firewall.json",
        mime="application/json",
    )
    col2.download_button(
        "Download CSV summary",
        data=report.report_csv(report_dict),
        file_name=f"{stem}_genome_firewall.csv",
        mime="text/csv",
    )
    st.caption("Exports never include the raw genome sequence.")


def render_full_report(report_dict: dict, stem: str) -> None:
    render_qc(report_dict.get("qc"))
    render_response_table(report_dict)
    render_evidence(report_dict)
    st.subheader("D. Mandatory warning")
    mandatory_warning()
    render_explanation(report_dict)
    render_exports(report_dict, stem)


# --------------------------------------------------------------------------- #
# Header
# --------------------------------------------------------------------------- #
st.title("🧬 Genome Firewall")
st.caption(
    "Research prototype: antibiotic-response prediction for reconstructed "
    "Escherichia coli genomes. Not a clinical tool."
)
mandatory_warning()

try:
    load_bundle()
    _bundle_ok = True
except ModelBundleError as exc:
    _bundle_ok = False
    st.error(f"{exc}")

_backend = amrfinder.detect_backend()

tab_analyze, tab_examples, tab_perf, tab_method = st.tabs(
    ["Analyze Genome", "Example Genomes", "Model Performance", "Methodology & Limitations"]
)


# --------------------------------------------------------------------------- #
# Tab 1: Analyze Genome
# --------------------------------------------------------------------------- #
with tab_analyze:
    st.header("Analyze a genome")
    if _backend == "none":
        st.info(
            "**Hosted demo mode.** This deployment cannot run AMRFinderPlus "
            "live, because AMRFinderPlus needs Docker and Docker is not "
            "available on this host. Live FASTA analysis is therefore disabled "
            "here (an uploaded FASTA would return conservative "
            "`AMRFINDER_FAILED` no-calls).\n\n"
            "**To see full end-to-end results now:** open the **Example "
            "Genomes** tab and click **Show precomputed report** — those reports "
            "were generated by the real pipeline (AMRFinderPlus 4.2.7) on "
            "held-out genomes.\n\n"
            "**To run live analysis on your own FASTA:** run the app locally "
            "with Docker (see the repository README)."
        )
        with st.expander("Local AMRFinderPlus setup instructions"):
            st.code(amrfinder.SETUP_INSTRUCTIONS)
    else:
        st.success(f"AMRFinderPlus backend: **{_backend}**")

    uploaded = st.file_uploader(
        "Upload a reconstructed E. coli genome (.fa, .fasta, .fna)",
        type=["fa", "fasta", "fna"],
    )
    species_confirmed = st.checkbox(config.SPECIES_CONFIRMATION_PROMPT, value=False)
    privacy_note()
    st.caption(config.SPECIES_GATE_NOTE)

    run = st.button("Run Analysis", type="primary", disabled=uploaded is None)
    if run and uploaded is not None:
        if not species_confirmed:
            st.error(
                "You must confirm this is a reconstructed, quality-checked "
                "E. coli genome before analysis can run."
            )
        else:
            suffix = Path(uploaded.name).suffix or ".fna"
            with tempfile.TemporaryDirectory(prefix="gf_upload_") as tmp:
                tmp_path = Path(tmp) / f"upload{suffix}"
                tmp_path.write_bytes(uploaded.getvalue())
                status = st.status("Analyzing…", expanded=True)

                def _on_stage(name: str) -> None:
                    status.update(label=_STAGE_LABELS.get(name, name))
                    status.write(_STAGE_LABELS.get(name, name))

                try:
                    report_obj: GenomeReport = pipeline.analyze_fasta(
                        tmp_path,
                        original_name=uploaded.name,
                        species_confirmed=species_confirmed,
                        on_stage=_on_stage,
                    )
                    status.update(label="Analysis complete", state="complete")
                    report_dict = report_obj.to_dict()
                    amr_meta = report_dict.get("amrfinder")
                    if amr_meta and not amr_meta.get("success"):
                        st.error(f"AMRFinderPlus failed: {amr_meta.get('error')}")
                    render_full_report(report_dict, stem=Path(uploaded.name).stem)
                except Exception as exc:  # noqa: BLE001
                    status.update(label="Analysis failed", state="error")
                    st.exception(exc)
            # temp dir (and uploaded genome) deleted here.


# --------------------------------------------------------------------------- #
# Tab 2: Example Genomes
# --------------------------------------------------------------------------- #
with tab_examples:
    st.header("Held-out demo genomes")
    st.caption(
        "These assemblies come from the fixed **test** split. Their laboratory "
        "phenotype is ground truth used only for evaluation — it is never passed "
        "into the prediction function."
    )
    manifest_path = config.OUTPUT_DIR / "demo_manifest.csv"
    candidates_path = config.OUTPUT_DIR / "demo_candidates.csv"

    if manifest_path.exists():
        demo_df = pd.read_csv(manifest_path)
    elif candidates_path.exists():
        demo_df = pd.read_csv(candidates_path).rename(columns={"phenotype": "lab_phenotype"})
        demo_df["fasta_path"] = ""
        demo_df["downloaded"] = "no"
    else:
        demo_df = pd.DataFrame()

    if demo_df.empty:
        st.info("Run `python src/select_demo_genomes.py` to list demo genomes.")
    else:
        show_cols = [c for c in ["asm_acc", "antibiotic", "lab_phenotype", "genetic_group", "split", "downloaded"] if c in demo_df.columns]
        st.dataframe(demo_df[show_cols], use_container_width=True, hide_index=True)

        labels = [
            f"{row.asm_acc} — {row.antibiotic} ({row.lab_phenotype})"
            for row in demo_df.itertuples()
        ]
        choice = st.selectbox("Select a demo genome", options=list(range(len(labels))), format_func=lambda i: labels[i])
        selected = demo_df.iloc[choice]
        cached = config.DEMO_REPORT_DIR / f"{selected['asm_acc']}.json"

        fasta_available = (
            str(selected.get("fasta_path", "")) != ""
            and Path(str(selected.get("fasta_path", ""))).exists()
        )
        col_a, col_b = st.columns(2)
        show_cached = col_a.button("Show precomputed report", disabled=not cached.exists())
        run_fresh = col_b.button("Run pipeline now", disabled=not fasta_available)
        if not fasta_available:
            st.caption(
                "Live **Run pipeline now** needs the local FASTA files and "
                "Docker (available when you run the app locally). On this hosted "
                "demo, use **Show precomputed report** for full end-to-end results."
            )

        report_dict = None
        if show_cached and cached.exists():
            import json

            report_dict = json.loads(cached.read_text())
            st.caption("Loaded a precomputed end-to-end report.")
        elif run_fresh:
            status = st.status("Analyzing…", expanded=True)

            def _on_stage2(name: str) -> None:
                status.update(label=_STAGE_LABELS.get(name, name))

            report_obj = pipeline.analyze_fasta(
                selected["fasta_path"],
                original_name=Path(selected["fasta_path"]).name,
                species_confirmed=True,  # curated E. coli demo assemblies
                on_stage=_on_stage2,
            )
            status.update(label="Analysis complete", state="complete")
            report_dict = report_obj.to_dict()

        if report_dict is not None:
            st.info(
                f"Ground-truth lab phenotype for **{selected['antibiotic']}**: "
                f"**{selected['lab_phenotype']}** (for evaluation only)."
            )
            render_full_report(report_dict, stem=str(selected["asm_acc"]))


# --------------------------------------------------------------------------- #
# Tab 3: Model Performance
# --------------------------------------------------------------------------- #
with tab_perf:
    st.header("Model performance (held-out test split)")
    metrics_path = config.OUTPUT_DIR / "metrics.csv"
    counts_path = config.OUTPUT_DIR / "split_counts.csv"

    if metrics_path.exists():
        metrics = pd.read_csv(metrics_path)
        display = metrics.rename(
            columns={
                "antibiotic": "Antibiotic",
                "test_samples": "Test N",
                "balanced_accuracy": "Balanced acc.",
                "resistant_recall": "Resistant recall",
                "susceptible_recall": "Susceptible recall",
                "f1_resistant": "F1 (resistant)",
                "auroc": "AUROC",
                "pr_auc": "PR-AUC",
                "brier_score": "Brier",
                "no_call_rate": "No-call rate",
                "called_accuracy": "Called acc.",
            }
        )
        numeric = display.select_dtypes("number").columns
        st.dataframe(
            display.style.format({c: "{:.3f}" for c in numeric if c != "Test N"}),
            use_container_width=True,
            hide_index=True,
        )
    else:
        st.info("Run `python src/train.py` to generate metrics.")

    if counts_path.exists():
        with st.expander("Split counts (rows per split / antibiotic / phenotype)"):
            st.dataframe(pd.read_csv(counts_path), use_container_width=True, hide_index=True)

    st.subheader("Reliability plots")
    plot_cols = st.columns(3)
    for i, drug in enumerate(config.SUPPORTED_DRUGS):
        png = config.OUTPUT_DIR / f"reliability_{drug}.png"
        if png.exists():
            plot_cols[i].image(str(png), caption=drug, use_container_width=True)

    st.info(
        "These results are from a fixed held-out split grouped by genetic "
        "similarity. They are preliminary research results, not clinical "
        "validation."
    )


# --------------------------------------------------------------------------- #
# Tab 4: Methodology & Limitations
# --------------------------------------------------------------------------- #
with tab_method:
    st.header("Methodology & limitations")
    st.markdown(
        """
### Data and labels
- **Laboratory phenotypes** (resistant / susceptible) come from NCBI Pathogen
  Detection antimicrobial susceptibility testing (AST) records.
- **Training features** are AMRFinderPlus element symbols precomputed in NCBI
  MicroBIGG-E (acquired AMR genes and resistance point mutations).

### Modelling
- One **regularized logistic-regression** model per antibiotic.
- Features are a binary presence/absence encoding of AMR element symbols.
- A **grouped split by genetic similarity** (`genetic_group`) prevents closely
  related genomes leaking across train / calibration / test.
- Probabilities are **calibrated (Platt scaling)** on a separate calibration
  fold.
- An **explicit no-call policy** withholds low-confidence, out-of-distribution,
  or unrecognized-feature predictions instead of guessing.

### Species-level compatibility gate
- Supported species: **Escherichia coli** only. Supported antibiotics:
  ampicillin, ciprofloxacin, tetracycline.
- The user must **confirm** the input is reconstructed E. coli; otherwise every
  result is a no-call.
- This is a species-level gate. **No sample-level molecular-target
  verification** is performed.

### Known limitations
- Locally generated AMRFinderPlus features may differ from the precomputed
  MicroBIGG-E training features (different tool/database versions).
- **No species identification** is performed; species is user-asserted.
- **No clinical approval or validity.** Results are research-only.
- The tool never suggests modifying, designing, or engineering an organism.
- Model coefficients are **statistical associations**, not proven biological
  causation, and there is no curated drug-specific causal marker map.
"""
    )
    mandatory_warning()
