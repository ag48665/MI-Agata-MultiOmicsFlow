"""Quality control for real and synthetic RPPA datasets."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
GROUPS = ["Node-negative", "Node-positive"]

FEATURE_MISSING_MAX = 0.20
SAMPLE_MISSING_MAX = 0.10
ROBUST_Z_MAX = 3.5


def main():
    parser = argparse.ArgumentParser(
        description="RPPA quality control"
    )
    parser.add_argument(
        "--mode",
        choices=["real", "synthetic"],
        required=True
    )
    args = parser.parse_args()

    if args.mode == "real":
        folder = ROOT / "data/processed"
        matrix_path = folder / "proteomics_prepared_matrix.csv"
        metadata_path = folder / "protein_sample_metadata.csv"
        key = "matching_key"
    else:
        folder = ROOT / "data/synthetic"
        matrix_path = folder / "synthetic_proteomics_matrix.csv"
        metadata_path = folder / "synthetic_sample_metadata.csv"
        key = "sample_id"

    out = ROOT / "outputs" / "qc" / args.mode

    matrix = pd.read_csv(matrix_path, index_col=0)
    metadata = pd.read_csv(metadata_path, dtype={key: str})

    if matrix.index.has_duplicates:
        raise ValueError("Duplicate protein identifiers")

    if matrix.columns.has_duplicates:
        raise ValueError("Duplicate sample identifiers")

    if metadata[key].isna().any():
        raise ValueError("Missing metadata keys")

    if metadata[key].duplicated().any():
        raise ValueError("Duplicate metadata keys")

    matrix = matrix.apply(pd.to_numeric, errors="raise")

    if np.isinf(matrix.to_numpy()).any():
        raise ValueError("Infinite measurements detected")

    metadata = metadata.set_index(key, drop=False)

    if not set(matrix.columns).issubset(metadata.index):
        raise ValueError("Incomplete metadata alignment")

    metadata = metadata.loc[matrix.columns].copy()

    eligible = metadata["analysis_group"].isin(GROUPS)

    matrix = matrix.loc[:, eligible.to_numpy()]
    metadata = metadata.loc[eligible].copy()

    if metadata["patient_id"].isna().any():
        raise ValueError("Missing patient identifiers")

    if metadata["patient_id"].duplicated().any():
        raise ValueError("Repeated patient identifiers")

    initial_features, initial_samples = matrix.shape
    missing_before = float(matrix.isna().mean().mean())

    # Feature missingness filtering
    feature_missing = matrix.isna().mean(axis=1)
    matrix = matrix.loc[
        feature_missing <= FEATURE_MISSING_MAX
    ]

    # Sample missingness filtering
    sample_missing = matrix.isna().mean(axis=0)
    matrix = matrix.loc[
        :, sample_missing <= SAMPLE_MISSING_MAX
    ]

    # Remove constant or undefined-variance features
    variance = matrix.var(axis=1)
    matrix = matrix.loc[
        variance.notna() & (variance > 0)
    ]

    metadata = metadata.loc[matrix.columns].copy()

    if matrix.empty:
        raise ValueError("Empty matrix after QC")

    counts = metadata["analysis_group"].value_counts()

    if any(counts.get(group, 0) < 2 for group in GROUPS):
        raise ValueError("Insufficient samples per group")

    # Robust outlier screening; no automatic removal
    medians = matrix.median(axis=1)
    deviations = matrix.sub(medians, axis=0).abs()
    mad = deviations.median(axis=1)

    robust_z = deviations.div(
        mad.replace(0, np.nan), axis=0
    ) * 0.67448975

    extreme = robust_z > ROBUST_Z_MAX

    outlier_summary = pd.DataFrame({
        "sample_id": matrix.columns,
        "extreme_measurements": extreme.sum(axis=0).values
    })

    # Median imputation for exploratory PCA only
    pca_matrix = matrix.T.fillna(
        matrix.median(axis=1)
    ).T

    if pca_matrix.isna().any().any():
        raise ValueError("PCA imputation incomplete")

    # Preserve the supplied measurement scale.
    # No additional log transformation or batch correction.
    summary = {
        "mode": args.mode,
        "initial_features": initial_features,
        "initial_samples": initial_samples,
        "retained_features": matrix.shape[0],
        "retained_samples": matrix.shape[1],
        "removed_features": initial_features - matrix.shape[0],
        "removed_samples": initial_samples - matrix.shape[1],
        "missing_before_pct": round(missing_before * 100, 4),
        "missing_after_pct": round(
            float(matrix.isna().mean().mean()) * 100, 4
        ),
        "feature_missing_threshold_pct": 20,
        "sample_missing_threshold_pct": 10,
        "robust_z_threshold": ROBUST_Z_MAX,
        "extreme_measurements": int(extreme.sum().sum()),
        "samples_with_outliers": int(
            extreme.any(axis=0).sum()
        ),
        "features_with_zero_mad": int((mad == 0).sum()),
        "max_outliers_per_sample": int(
            extreme.sum(axis=0).max()
        ),
        "batch_count": int(metadata["batch"].nunique()),
        "group_counts": {
            str(k): int(v) for k, v in counts.items()
        },
        "additional_log_transform": False,
        "batch_correction": False,
        "outlier_removal": False,
        "pca_imputation": "feature_median",
        "differential_imputation": "none"
    }

    out.mkdir(parents=True, exist_ok=True)

    matrix.to_csv(out / "proteomics_qc_matrix.csv")
    pca_matrix.to_csv(out / "proteomics_pca_matrix.csv")
    metadata.to_csv(out / "proteomics_qc_metadata.csv", index=False)
    outlier_summary.to_csv(out / "outlier_summary.csv", index=False)

    with (out / "qc_summary.json").open("w") as handle:
        json.dump(summary, handle, indent=4)

    print("=== PROTEOMICS QUALITY CONTROL ===")
    print(json.dumps(summary, indent=4))
    print("Output directory:", out)
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
