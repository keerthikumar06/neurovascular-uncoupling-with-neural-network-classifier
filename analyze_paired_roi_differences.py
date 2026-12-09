"""Paired tumor-side vs contralateral ROI feature analysis.

Repeated resting runs are averaged within participant, ROI, and side so each
participant contributes at most one paired difference to each analysis.
Outputs are descriptive/exploratory and do not establish neurovascular
uncoupling.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp, wilcoxon

ROIS = [
    "IFG_triangularis", "IFG_opercularis", "Precentral",
    "STG_posterior", "Postcentral", "Intracalcarine",
]
FEATURES = [
    "std_psc", "log_power_0.01_0.03", "log_power_0.03_0.1",
]


def bh_adjust(p_values: list[float]) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values, preserving input order."""
    p = np.asarray(p_values, dtype=float)
    valid = np.isfinite(p)
    result = np.full(p.shape, np.nan)
    if not valid.any():
        return result
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    m = len(ranked)
    adjusted = np.minimum.accumulate((ranked * m / np.arange(1, m + 1))[::-1])[::-1]
    restored = np.empty(m)
    restored[order] = np.minimum(adjusted, 1.0)
    result[valid] = restored
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features_csv", nargs="?", type=Path,
                        default=Path("results/roi_features_all.csv"))
    parser.add_argument("--out", type=Path,
                        default=Path("results/paired_roi_analysis"))
    parser.add_argument("--bootstrap", type=int, default=10000,
                        help="Participant-level bootstrap replicates (default: 10000)")
    args = parser.parse_args()

    df = pd.read_csv(args.features_csv, dtype={"subject_id": str, "run_id": str})
    required = {"subject_id", "run_id", "roi", "hemisphere", "tumor_side",
                "qc_status", *FEATURES}
    missing = required.difference(df.columns)
    if missing:
        raise SystemExit(f"Missing required columns: {', '.join(sorted(missing))}")
    if "registration_qc" in df.columns:
        df = df[df.registration_qc.astype(str).str.lower() == "pass"].copy()
    df = df[df.qc_status.astype(str).str.lower() == "ok"].copy()
    df = df[df.roi.isin(ROIS)].copy()
    df["hemisphere"] = df.hemisphere.astype(str).str.lower()
    df["tumor_side"] = df.tumor_side.astype(str).str.lower()
    df = df[df.tumor_side.isin(["left", "right"]) &
            df.hemisphere.isin(["left", "right"])].copy()
    df["relative_side"] = np.where(df.hemisphere == df.tumor_side,
                                   "tumor", "contralateral")
    for feature in FEATURES:
        df[feature] = pd.to_numeric(df[feature], errors="coerce")

    # Collapse repeated runs so the participant is the unit of analysis.
    collapsed = (df.groupby(["subject_id", "roi", "relative_side"], as_index=False)
                 .agg({**{f: "mean" for f in FEATURES},
                       "run_id": "nunique"}))
    collapsed = collapsed.rename(columns={"run_id": "n_runs"})
    tumor = collapsed[collapsed.relative_side == "tumor"].drop(
        columns="relative_side").set_index(["subject_id", "roi"])
    contra = collapsed[collapsed.relative_side == "contralateral"].drop(
        columns="relative_side").set_index(["subject_id", "roi"])
    paired = tumor[FEATURES].subtract(contra[FEATURES])
    paired.columns = [f"tumor_minus_contralateral_{f}" for f in FEATURES]
    paired["tumor_runs"] = tumor.n_runs
    paired["contralateral_runs"] = contra.n_runs
    paired = paired.dropna(subset=[f"tumor_minus_contralateral_{f}" for f in FEATURES],
                           how="all").reset_index()

    rng = np.random.default_rng(42)
    summaries: list[dict] = []
    for roi in ROIS:
        for feature in FEATURES:
            col = f"tumor_minus_contralateral_{feature}"
            values = paired.loc[paired.roi == roi, ["subject_id", col]].dropna()
            x = values[col].to_numpy(dtype=float)
            n = len(x)
            if n < 2:
                summaries.append({"roi": roi, "feature": feature, "n_participants": n})
                continue
            mean = float(np.mean(x))
            sd = float(np.std(x, ddof=1))
            sem = sd / np.sqrt(n)
            t_result = ttest_1samp(x, popmean=0.0)
            try:
                w_result = wilcoxon(x, alternative="two-sided", zero_method="wilcox")
                wilcoxon_p = float(w_result.pvalue)
                wilcoxon_stat = float(w_result.statistic)
            except ValueError:
                wilcoxon_p, wilcoxon_stat = np.nan, np.nan
            draws = rng.choice(x, size=(args.bootstrap, n), replace=True).mean(axis=1)
            ci_low, ci_high = np.quantile(draws, [0.025, 0.975])
            summaries.append({
                "roi": roi, "feature": feature, "n_participants": n,
                "mean_tumor_minus_contralateral": mean,
                "median_tumor_minus_contralateral": float(np.median(x)),
                "sd_of_paired_differences": sd,
                "mean_bootstrap_ci95_low": float(ci_low),
                "mean_bootstrap_ci95_high": float(ci_high),
                "paired_t_statistic": float(t_result.statistic),
                "paired_t_p": float(t_result.pvalue),
                "wilcoxon_statistic": wilcoxon_stat,
                "wilcoxon_p": wilcoxon_p,
                "cohens_dz": mean / sd if sd > 0 else np.nan,
            })
    summary = pd.DataFrame(summaries)
    if "paired_t_p" in summary:
        summary["paired_t_fdr_q"] = bh_adjust(summary.paired_t_p.tolist())
        summary["wilcoxon_fdr_q"] = bh_adjust(summary.wilcoxon_p.tolist())

    args.out.mkdir(parents=True, exist_ok=True)
    paired.to_csv(args.out / "participant_paired_differences.csv", index=False)
    summary.to_csv(args.out / "roi_difference_summary.csv", index=False)

    print(f"Input rows after QC filters: {len(df)}")
    print(f"Unique participants with usable laterality: {df.subject_id.nunique()}")
    print(f"Participant-ROI pairs analyzed: {len(paired)}")
    print("Tumor minus contralateral; positive means larger feature on tumor side.")
    cols = ["roi", "feature", "n_participants",
            "mean_tumor_minus_contralateral", "mean_bootstrap_ci95_low",
            "mean_bootstrap_ci95_high", "paired_t_p", "paired_t_fdr_q"]
    print(summary[[c for c in cols if c in summary]].to_string(index=False))
    print(f"Saved paired data and summaries in {args.out}")


if __name__ == "__main__":
    main()
