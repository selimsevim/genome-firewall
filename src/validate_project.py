"""Project self-check: data integrity, split leakage, artifacts, and wiring.

Run this before training or demos to confirm the repository is in a consistent,
runnable state. Exits non-zero if any check fails.

    python src/validate_project.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from genome_firewall import amrfinder, config, inference  # noqa: E402

REQUIRED_OUTPUTS = [
    config.BUNDLE_PATH,
    config.SPLIT_PATH,
    config.OUTPUT_DIR / "split_counts.csv",
    config.OUTPUT_DIR / "metrics.csv",
    config.OUTPUT_DIR / "model_coefficients.csv",
    config.OUTPUT_DIR / "reliability_ampicillin.png",
    config.OUTPUT_DIR / "reliability_ciprofloxacin.png",
    config.OUTPUT_DIR / "reliability_tetracycline.png",
]


class Checker:
    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, name: str, condition: bool, detail: str = "") -> None:
        mark = "✓" if condition else "✗"
        print(f"  [{mark}] {name}" + (f" — {detail}" if detail else ""))
        if condition:
            self.passed += 1
        else:
            self.failed += 1


def main() -> int:
    checker = Checker()

    print("Artifacts:")
    for path in REQUIRED_OUTPUTS:
        checker.check(path.name, path.exists(), "" if path.exists() else "MISSING")

    print("\nDataset integrity:")
    df = pd.read_csv(config.DATASET_PATH)
    checker.check("3000 rows", len(df) == 3000, f"found {len(df)}")
    balanced = True
    for drug in config.SUPPORTED_DRUGS:
        counts = df[df["antibiotic"] == drug]["phenotype"].str.lower().value_counts()
        if counts.get("resistant") != 500 or counts.get("susceptible") != 500:
            balanced = False
    checker.check("500 resistant + 500 susceptible per antibiotic", balanced)
    checker.check(
        "no duplicate target_acc + antibiotic",
        not df.duplicated(["target_acc", "antibiotic"]).any(),
    )

    print("\nSplit integrity:")
    if config.SPLIT_PATH.exists():
        split = pd.read_csv(config.SPLIT_PATH)
        groups = split.groupby("split")["genetic_group"].apply(set)
        no_leak = (
            groups["train"].isdisjoint(groups["calibration"])
            and groups["train"].isdisjoint(groups["test"])
            and groups["calibration"].isdisjoint(groups["test"])
        )
        checker.check("no genetic_group leakage across folds", no_leak)
        both = all(
            set(split[(split["split"] == s) & (split["antibiotic"] == d)]["phenotype"])
            == {"resistant", "susceptible"}
            for s in ("train", "calibration", "test")
            for d in config.SUPPORTED_DRUGS
        )
        checker.check("both classes present in every split/antibiotic", both)
    else:
        checker.check("split file present", False, "MISSING")

    print("\nModel + inference:")
    try:
        bundle = inference.load_bundle()
        checker.check("bundle loads", True)
        checker.check("bundle consistent", inference._bundle_is_consistent(bundle))
        report = inference.predict_from_markers(
            ["blaTEM-1", "tet(A)", "gyrA_S83L"], bundle=bundle
        )
        checker.check(
            "inference returns 3 antibiotic predictions",
            len(report.predictions) == len(config.SUPPORTED_DRUGS),
        )
        checker.check(
            "mandatory lab-confirmation statement present",
            report.lab_confirmation_statement == config.LAB_CONFIRMATION_WARNING_FULL,
        )
    except Exception as exc:  # noqa: BLE001
        checker.check("bundle loads", False, str(exc))

    print("\nAMRFinderPlus backend (informational):")
    status = amrfinder.backend_status()
    print(f"  selected backend: {status['selected']}")
    print(f"  local binary: {status['local_binary']}")
    print(f"  docker image present: {status['docker_image_present']}")

    print(f"\nSummary: {checker.passed} passed, {checker.failed} failed.")
    if checker.failed:
        print("Project validation FAILED. Run: python src/train.py")
        return 1
    print("Project validation PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
