"""Train one calibrated logistic-regression model per antibiotic.

Design guarantees (see project CORE RULES):

* The genetic-group split is *reused* from ``outputs/dataset_with_splits.csv``
  when it exists, and is never regenerated after test metrics are inspected.
* No genetic group appears in more than one of train / calibration / test.
* The model is fit on the training fold only; Platt calibration uses only the
  calibration fold; metrics are computed only on the held-out test fold.

Running this script refreshes the model bundle and the derived output tables but
preserves the existing split file byte-for-byte.
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import joblib
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.calibration import calibration_curve  # noqa: E402
from sklearn.feature_extraction import DictVectorizer  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import (  # noqa: E402
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    f1_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit  # noqa: E402

# Make the genome_firewall package importable when run as `python src/train.py`.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from genome_firewall import config  # noqa: E402
from genome_firewall.features import feature_dict  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
logger = logging.getLogger("train")

REQUIRED_COLUMNS = {
    "target_acc",
    "biosample_acc",
    "asm_acc",
    "genetic_group",
    "antibiotic",
    "phenotype",
    "amr_features",
}


# --------------------------------------------------------------------------- #
# Splitting (only used if no split file exists yet)
# --------------------------------------------------------------------------- #
def make_group_splits(df: pd.DataFrame) -> pd.DataFrame:
    """Create a fresh 70/15/15 split grouped by ``genetic_group``.

    Only invoked when ``outputs/dataset_with_splits.csv`` is absent. The global
    grouping guarantees a genetic group cannot leak across folds or across the
    per-antibiotic models.
    """
    first = GroupShuffleSplit(n_splits=1, test_size=0.30, random_state=config.RANDOM_SEED)
    train_idx, temp_idx = next(first.split(df, groups=df["genetic_group"]))
    train = df.iloc[train_idx].copy()
    temp = df.iloc[temp_idx].copy()

    second = GroupShuffleSplit(n_splits=1, test_size=0.50, random_state=config.RANDOM_SEED + 1)
    cal_idx, test_idx = next(second.split(temp, groups=temp["genetic_group"]))
    calibration = temp.iloc[cal_idx].copy()
    test = temp.iloc[test_idx].copy()

    train["split"] = "train"
    calibration["split"] = "calibration"
    test["split"] = "test"
    return pd.concat([train, calibration, test], ignore_index=True)


def load_or_reuse_split(df: pd.DataFrame) -> tuple[pd.DataFrame, bool]:
    """Return ``df`` with a ``split`` column, reusing the split file if present.

    Returns (dataframe_with_split, reused_flag).
    """
    if config.SPLIT_PATH.exists():
        logger.info("Reusing existing split: %s", config.SPLIT_PATH)
        split_df = pd.read_csv(config.SPLIT_PATH)
        assignments = split_df[["target_acc", "antibiotic", "split"]]
        merged = df.merge(assignments, on=["target_acc", "antibiotic"], how="left")
        missing = int(merged["split"].isna().sum())
        if missing:
            raise ValueError(
                f"{missing} dataset rows have no split assignment in "
                f"{config.SPLIT_PATH}. Refusing to guess."
            )
        return merged, True

    logger.info("No split file found; generating a fresh grouped split.")
    fresh = make_group_splits(df)
    fresh.to_csv(config.SPLIT_PATH, index=False)
    return fresh, False


# --------------------------------------------------------------------------- #
# Assertions (Phase 1.6)
# --------------------------------------------------------------------------- #
def run_assertions(df: pd.DataFrame, split_df: pd.DataFrame) -> None:
    """Fail loudly on any data-integrity or leakage violation."""
    assert len(df) == 3000, f"Expected 3000 rows, found {len(df)}."

    for drug in config.SUPPORTED_DRUGS:
        sub = df[df["antibiotic"] == drug]
        counts = sub["phenotype"].value_counts().to_dict()
        assert counts.get("resistant") == 500, f"{drug}: resistant={counts.get('resistant')}"
        assert counts.get("susceptible") == 500, f"{drug}: susceptible={counts.get('susceptible')}"

    assert not df.duplicated(["target_acc", "antibiotic"]).any(), (
        "Duplicate target_acc + antibiotic records found."
    )

    groups = split_df.groupby("split")["genetic_group"].apply(set)
    train_g, cal_g, test_g = groups["train"], groups["calibration"], groups["test"]
    assert train_g.isdisjoint(cal_g), "genetic_group overlap: train vs calibration"
    assert train_g.isdisjoint(test_g), "genetic_group overlap: train vs test"
    assert cal_g.isdisjoint(test_g), "genetic_group overlap: calibration vs test"

    for split in ("train", "calibration", "test"):
        for drug in config.SUPPORTED_DRUGS:
            classes = set(
                split_df[(split_df["split"] == split) & (split_df["antibiotic"] == drug)][
                    "phenotype"
                ]
            )
            assert classes == {"resistant", "susceptible"}, (
                f"{split}/{drug} missing a class: {classes}"
            )
    logger.info("All data-integrity and leakage assertions passed.")


def label_array(frame: pd.DataFrame) -> np.ndarray:
    return (frame["phenotype"] == "resistant").astype(int).to_numpy()


def evaluate(y_true: np.ndarray, prob: np.ndarray, threshold: float) -> dict:
    hard = (prob >= 0.50).astype(int)
    called = (prob >= threshold) | (prob <= 1.0 - threshold)
    metrics = {
        "test_samples": int(len(y_true)),
        "balanced_accuracy": balanced_accuracy_score(y_true, hard),
        "resistant_recall": recall_score(y_true, hard, pos_label=1),
        "susceptible_recall": recall_score(y_true, hard, pos_label=0),
        "f1_resistant": f1_score(y_true, hard, pos_label=1),
        "auroc": roc_auc_score(y_true, prob),
        "pr_auc": average_precision_score(y_true, prob),
        "brier_score": brier_score_loss(y_true, prob),
        "no_call_rate": float(1.0 - called.mean()),
        "called_samples": int(called.sum()),
    }
    metrics["called_accuracy"] = (
        accuracy_score(y_true[called], hard[called]) if called.any() else float("nan")
    )
    return metrics


def save_reliability_plot(drug: str, y_true: np.ndarray, prob: np.ndarray) -> None:
    observed, predicted = calibration_curve(y_true, prob, n_bins=8, strategy="quantile")
    fig, ax = plt.subplots(figsize=(5.5, 5.0))
    ax.plot([0, 1], [0, 1], linestyle="--", label="Perfect calibration")
    ax.plot(predicted, observed, marker="o", label=drug)
    ax.set(
        xlabel="Mean predicted resistance probability",
        ylabel="Observed resistant fraction",
        title=f"Reliability plot: {drug}",
        xlim=(0, 1),
        ylim=(0, 1),
    )
    ax.legend()
    fig.tight_layout()
    fig.savefig(config.OUTPUT_DIR / f"reliability_{drug}.png", dpi=160)
    plt.close(fig)


def main() -> None:
    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    config.MODEL_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(config.DATASET_PATH)
    missing = sorted(REQUIRED_COLUMNS - set(df.columns))
    if missing:
        raise ValueError(f"Dataset is missing required columns: {missing}")

    df = df[df["antibiotic"].isin(config.SUPPORTED_DRUGS)].copy()
    df["phenotype"] = df["phenotype"].str.lower()

    split_df, reused = load_or_reuse_split(df)
    run_assertions(df, split_df)

    train = split_df[split_df["split"] == "train"].copy()
    calibration = split_df[split_df["split"] == "calibration"].copy()
    test = split_df[split_df["split"] == "test"].copy()

    # Structural leakage guard at the record level, not just the group level.
    train_keys = set(zip(train["target_acc"], train["antibiotic"]))
    cal_keys = set(zip(calibration["target_acc"], calibration["antibiotic"]))
    test_keys = set(zip(test["target_acc"], test["antibiotic"]))
    assert train_keys.isdisjoint(cal_keys) and train_keys.isdisjoint(test_keys)
    assert cal_keys.isdisjoint(test_keys)

    split_counts = (
        split_df.groupby(["split", "antibiotic", "phenotype"]).size().rename("row_count").reset_index()
    )
    split_counts.to_csv(config.OUTPUT_DIR / "split_counts.csv", index=False)

    # Vocabulary is learned from TRAINING data only.
    vectorizer = DictVectorizer(sparse=True)
    train_matrix = vectorizer.fit_transform(train["amr_features"].map(feature_dict))
    calibration_matrix = vectorizer.transform(calibration["amr_features"].map(feature_dict))
    test_matrix = vectorizer.transform(test["amr_features"].map(feature_dict))

    models: dict[str, LogisticRegression] = {}
    calibrators: dict[str, LogisticRegression] = {}
    metrics_rows: list[dict] = []
    coefficient_rows: list[dict] = []

    for drug in config.SUPPORTED_DRUGS:
        train_mask = (train["antibiotic"] == drug).to_numpy()
        cal_mask = (calibration["antibiotic"] == drug).to_numpy()
        test_mask = (test["antibiotic"] == drug).to_numpy()

        y_train = label_array(train[train["antibiotic"] == drug])
        y_cal = label_array(calibration[calibration["antibiotic"] == drug])
        y_test = label_array(test[test["antibiotic"] == drug])

        # --- fit on TRAIN fold only ---
        base_model = LogisticRegression(
            C=1.0, solver="liblinear", max_iter=3000, random_state=config.RANDOM_SEED
        )
        base_model.fit(train_matrix[train_mask], y_train)

        # --- Platt scaling on the CALIBRATION fold only ---
        cal_scores = base_model.decision_function(calibration_matrix[cal_mask]).reshape(-1, 1)
        calibrator = LogisticRegression(solver="lbfgs", max_iter=1000, random_state=config.RANDOM_SEED)
        calibrator.fit(cal_scores, y_cal)

        # --- metrics on the held-out TEST fold only ---
        test_scores = base_model.decision_function(test_matrix[test_mask]).reshape(-1, 1)
        test_prob = calibrator.predict_proba(test_scores)[:, 1]

        metrics = evaluate(y_test, test_prob, config.NO_CALL_THRESHOLD)
        metrics_rows.append({"antibiotic": drug, "no_call_threshold": config.NO_CALL_THRESHOLD, **metrics})
        save_reliability_plot(drug, y_test, test_prob)

        for name, coef in zip(vectorizer.feature_names_, base_model.coef_[0]):
            coefficient_rows.append(
                {
                    "antibiotic": drug,
                    "amr_feature": name,
                    "coefficient": float(coef),
                    "direction": "toward_resistant" if coef >= 0 else "toward_susceptible",
                }
            )

        models[drug] = base_model
        calibrators[drug] = calibrator

    pd.DataFrame(metrics_rows).to_csv(config.OUTPUT_DIR / "metrics.csv", index=False)
    pd.DataFrame(coefficient_rows).to_csv(config.OUTPUT_DIR / "model_coefficients.csv", index=False)

    bundle = {
        "vectorizer": vectorizer,
        "models": models,
        "calibrators": calibrators,
        "no_call_thresholds": {drug: config.NO_CALL_THRESHOLD for drug in config.SUPPORTED_DRUGS},
        "supported_drugs": list(config.SUPPORTED_DRUGS),
        "supported_species": config.SUPPORTED_SPECIES,
        "feature_source": "NCBI MicroBIGG-E / AMRFinderPlus markers (element symbols)",
        "random_seed": config.RANDOM_SEED,
    }
    joblib.dump(bundle, config.BUNDLE_PATH)

    summary = {
        "rows": int(len(df)),
        "unique_assemblies": int(df["asm_acc"].nunique()),
        "unique_genetic_groups": int(df["genetic_group"].nunique()),
        "training_feature_count": int(len(vectorizer.feature_names_)),
        "no_call_threshold": config.NO_CALL_THRESHOLD,
        "split_reused": reused,
    }
    (config.OUTPUT_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\nSplit counts:")
    print(split_counts.to_string(index=False))
    print("\nHeld-out metrics:")
    print(pd.DataFrame(metrics_rows).round(4).to_string(index=False))
    print(f"\nSplit reused from existing file: {reused}")
    print(f"Saved model bundle to: {config.BUNDLE_PATH}")


if __name__ == "__main__":
    main()
