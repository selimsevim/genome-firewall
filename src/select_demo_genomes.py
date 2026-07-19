"""Select held-out demo genomes for the end-to-end pipeline (Phase 9).

Selects examples strictly from the ``test`` split of
``outputs/dataset_with_splits.csv`` so the demo never touches training or
calibration data. At least one resistant and one susceptible example is chosen
per antibiotic, preferring distinct assembly accessions.

This script NEVER modifies the dataset split; it only reads it.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from genome_firewall import config  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger("select_demo_genomes")

CANDIDATES_PATH = config.OUTPUT_DIR / "demo_candidates.csv"
ACCESSIONS_PATH = ROOT / "demo_accessions.txt"


def select_demo(split_df: pd.DataFrame, per_class: int) -> pd.DataFrame:
    """Return demo candidate rows from the test split.

    For each (antibiotic, phenotype) pair, up to ``per_class`` rows are chosen,
    preferring assembly accessions not already selected so the download covers
    as many distinct genomes as possible. Selection is deterministic (sorted).
    """
    test = split_df[split_df["split"] == "test"].copy()
    if test.empty:
        raise ValueError("No rows with split == 'test' found.")

    chosen: list[pd.Series] = []
    used_assemblies: set[str] = set()

    for drug in config.SUPPORTED_DRUGS:
        for phenotype in ("resistant", "susceptible"):
            pool = test[(test["antibiotic"] == drug) & (test["phenotype"] == phenotype)]
            pool = pool.sort_values(["asm_acc", "target_acc"])
            if pool.empty:
                raise ValueError(f"No test {phenotype} example for {drug}.")

            # Prefer rows whose assembly has not been picked yet.
            fresh = pool[~pool["asm_acc"].isin(used_assemblies)]
            ordered = pd.concat([fresh, pool]).drop_duplicates(subset=["target_acc"])
            picks = ordered.head(per_class)
            for _, row in picks.iterrows():
                chosen.append(row)
                used_assemblies.add(row["asm_acc"])

    columns = [
        "asm_acc",
        "target_acc",
        "biosample_acc",
        "antibiotic",
        "phenotype",
        "genetic_group",
        "split",
        "amr_features",
    ]
    result = pd.DataFrame(chosen)[columns].reset_index(drop=True)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description="Select held-out demo genomes.")
    parser.add_argument(
        "--per-class",
        type=int,
        default=1,
        help="How many examples to pick per (antibiotic, phenotype). Default 1.",
    )
    args = parser.parse_args()

    if not config.SPLIT_PATH.exists():
        raise SystemExit(f"Missing {config.SPLIT_PATH}. Run: python src/train.py")

    split_df = pd.read_csv(config.SPLIT_PATH)
    candidates = select_demo(split_df, args.per_class)

    config.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    candidates.to_csv(CANDIDATES_PATH, index=False)

    unique_accessions = sorted(candidates["asm_acc"].unique())
    ACCESSIONS_PATH.write_text("\n".join(unique_accessions) + "\n", encoding="utf-8")

    logger.info("Selected %d candidate rows (%d unique assemblies).", len(candidates), len(unique_accessions))
    logger.info("Wrote %s", CANDIDATES_PATH)
    logger.info("Wrote %s", ACCESSIONS_PATH)
    print(candidates.to_string(index=False))


if __name__ == "__main__":
    main()
