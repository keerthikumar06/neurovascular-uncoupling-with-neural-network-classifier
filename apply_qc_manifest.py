"""Apply reviewed registration QC decisions to the cohort feature table."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "features_csv", type=Path,
        nargs="?", default=Path("results/roi_features_all_pending_qc.csv"),
    )
    parser.add_argument(
        "manifest_csv", type=Path,
        nargs="?", default=Path("results/qc_review_manifest.csv"),
    )
    parser.add_argument(
        "--out", type=Path, default=Path("results/roi_features_all.csv")
    )
    args = parser.parse_args()

    features = pd.read_csv(args.features_csv, dtype={"subject_id": str, "run_id": str})
    manifest = pd.read_csv(args.manifest_csv, dtype={"subject_id": str, "run_id": str})
    keys = ["subject_id", "run_id"]
    required_features = set(keys + ["roi", "label"])
    required_manifest = set(keys + ["registration_qc"])
    if missing := required_features.difference(features.columns):
        raise SystemExit(f"Feature table missing columns: {sorted(missing)}")
    if missing := required_manifest.difference(manifest.columns):
        raise SystemExit(f"QC manifest missing columns: {sorted(missing)}")
    if manifest.duplicated(keys).any():
        raise SystemExit("QC manifest has duplicate subject/run rows")

    manifest["registration_qc"] = manifest.registration_qc.astype(str).str.strip().str.lower()
    unresolved = ~manifest.registration_qc.isin({"pass", "fail"})
    if unresolved.any():
        runs = manifest.loc[unresolved, keys + ["registration_qc"]]
        raise SystemExit(
            "Set every run's registration_qc to pass or fail before proceeding:\n"
            + runs.to_string(index=False)
        )

    merged = features.drop(columns=["registration_qc"], errors="ignore").merge(
        manifest[keys + ["registration_qc"]], on=keys, how="left",
        validate="many_to_one", indicator=True,
    )
    unmatched = merged._merge != "both"
    if unmatched.any():
        raise SystemExit("Some feature rows have no matching QC manifest entry")
    merged = merged.drop(columns="_merge")
    passed = merged[merged.registration_qc == "pass"].copy()
    if passed.empty:
        raise SystemExit("No feature rows passed visual registration QC")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    passed.to_csv(args.out, index=False)
    print(f"Reviewed runs: {len(manifest)}")
    print(f"Passing feature rows: {len(passed)} / {len(merged)}")
    print(f"Saved: {args.out}")


if __name__ == "__main__":
    main()
