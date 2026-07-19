"""Report serialization, model loading, and split-integrity tests (Phase 14)."""

from __future__ import annotations

import json

import pandas as pd

from genome_firewall import config, inference, report
from genome_firewall.inference import load_bundle


# --------------------------------------------------------------------------- #
# Model loading
# --------------------------------------------------------------------------- #
def test_bundle_loads_and_is_consistent():
    bundle = load_bundle()
    assert inference._bundle_is_consistent(bundle)
    assert set(bundle["supported_drugs"]) == set(config.SUPPORTED_DRUGS)
    assert bundle["supported_species"] == config.SUPPORTED_SPECIES
    assert len(bundle["vectorizer"].feature_names_) > 0


# --------------------------------------------------------------------------- #
# Report serialization
# --------------------------------------------------------------------------- #
def test_report_json_roundtrip(bundle):
    rep = inference.predict_from_markers(["blaTEM-1", "tet(A)"], bundle=bundle)
    text = report.report_json(rep)
    parsed = json.loads(text)
    assert parsed["supported_species"] == config.SUPPORTED_SPECIES
    assert len(parsed["predictions"]) == 3
    # No raw sequence anywhere in the export.
    assert "sequence" not in text.lower() or "reference sequence" in text.lower()


def test_report_csv_has_rows(bundle):
    rep = inference.predict_from_markers(["blaTEM-1"], bundle=bundle)
    csv_text = report.report_csv(rep)
    lines = [line for line in csv_text.strip().splitlines() if line]
    assert len(lines) == 1 + len(config.SUPPORTED_DRUGS)  # header + drugs
    assert "antibiotic" in lines[0]


# --------------------------------------------------------------------------- #
# Split integrity / leakage (Phase 1.6)
# --------------------------------------------------------------------------- #
def test_dataset_has_3000_rows_balanced():
    df = pd.read_csv(config.DATASET_PATH)
    assert len(df) == 3000
    for drug in config.SUPPORTED_DRUGS:
        counts = df[df["antibiotic"] == drug]["phenotype"].str.lower().value_counts()
        assert counts["resistant"] == 500
        assert counts["susceptible"] == 500


def test_no_duplicate_target_antibiotic():
    df = pd.read_csv(config.DATASET_PATH)
    assert not df.duplicated(["target_acc", "antibiotic"]).any()


def test_no_genetic_group_leakage():
    split = pd.read_csv(config.SPLIT_PATH)
    groups = split.groupby("split")["genetic_group"].apply(set)
    assert groups["train"].isdisjoint(groups["calibration"])
    assert groups["train"].isdisjoint(groups["test"])
    assert groups["calibration"].isdisjoint(groups["test"])


def test_all_splits_have_both_classes():
    split = pd.read_csv(config.SPLIT_PATH)
    for name in ("train", "calibration", "test"):
        for drug in config.SUPPORTED_DRUGS:
            classes = set(
                split[(split["split"] == name) & (split["antibiotic"] == drug)]["phenotype"]
            )
            assert classes == {"resistant", "susceptible"}, f"{name}/{drug}: {classes}"
