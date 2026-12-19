"""Exploratory PCA of quality-controlled RPPA data."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode",
        choices=["real", "synthetic"],
        required=True
    )
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    source = root / "outputs" / "qc" / args.mode
    output = root / "outputs" / "pca" / args.mode

    matrix = pd.read_csv(
        source / "proteomics_pca_matrix.csv",
        index_col=0
    )

    meta = pd.read_csv(
        source / "proteomics_qc_metadata.csv"
    )

    if matrix.index.has_duplicates:
        raise ValueError("Duplicate protein features")

    if matrix.index.isna().any():
        raise ValueError("Missing protein identifiers")

    if matrix.columns.has_duplicates:
        raise ValueError("Duplicate sample columns")

    matrix = matrix.apply(
        pd.to_numeric, errors="raise"
    )

    if not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("Missing or infinite PCA values")

    if (matrix.var(axis=1) == 0).any():
        raise ValueError("Zero variance protein features")

    samples = matrix.columns.astype(str)
    valid_keys = []

    for key in ["sample_id", "matching_key"]:
        if key not in meta.columns:
            continue

        if meta[key].isna().any():
            continue

        ids = meta[key].astype(str)

        if ids.duplicated().any():
            continue

        if set(samples) == set(ids):
            valid_keys.append(key)

    if not valid_keys:
        raise ValueError("Sample alignment failed")

    key = valid_keys[0]
    meta[key] = meta[key].astype(str)

    meta = meta.set_index(key).loc[samples]

    groups = meta["analysis_group"]

    expected_groups = {
        "Node-positive",
        "Node-negative"
    }

    if groups.isna().any():
        raise ValueError("Missing analysis groups")

    if set(groups.unique()) != expected_groups:
        raise ValueError("Unexpected analysis groups")

    # Samples as rows, protein features as columns.
    X = matrix.T.to_numpy(dtype=float)

    # Feature-wise standardisation.
    X_scaled = StandardScaler().fit_transform(X)

    n_components = min(
        10, X_scaled.shape[0] - 1, X_scaled.shape[1]
    )

    if n_components < 2:
        raise ValueError("Insufficient PCA dimensions")

    pca = PCA(
        n_components=n_components,
        svd_solver="full"
    )

    coordinates = pca.fit_transform(X_scaled)
    explained = pca.explained_variance_ratio_ * 100

    pc_names = [
        f"PC{i + 1}" for i in range(n_components)
    ]

    scores = pd.DataFrame(
        coordinates,
        index=samples,
        columns=pc_names
    )

    scores.index.name = "matrix_sample_id"
    scores["analysis_group"] = groups.to_numpy()

    loadings = pd.DataFrame(
        pca.components_.T,
        index=matrix.index,
        columns=pc_names
    )

    loadings.index.name = "protein_id"

    variance = pd.DataFrame({
        "component": pc_names,
        "explained_variance_pct": explained,
        "cumulative_variance_pct": np.cumsum(explained)
    })

    output.mkdir(parents=True, exist_ok=True)

    scores.to_csv(output / "pca_scores.csv")
    loadings.to_csv(output / "pca_loadings.csv")
    variance.to_csv(
        output / "pca_explained_variance.csv",
        index=False
    )

    # PCA scatter plot.
    fig, ax = plt.subplots(figsize=(8, 6))

    styles = {
        "Node-negative": ("#0072B2", "o"),
        "Node-positive": ("#D55E00", "^")
    }

    for group, (colour, marker) in styles.items():
        subset = scores[
            scores["analysis_group"] == group
        ]

        ax.scatter(
            subset["PC1"],
            subset["PC2"],
            label=f"{group} (n={len(subset)})",
            color=colour,
            marker=marker,
            alpha=0.65,
            s=28,
            edgecolors="none"
        )

    ax.set_xlabel(f"PC1 ({explained[0]:.2f}%)")
    ax.set_ylabel(f"PC2 ({explained[1]:.2f}%)")
    ax.set_title(f"RPPA proteomics PCA - {args.mode}")
    ax.legend(frameon=False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    for extension in ["png", "pdf"]:
        fig.savefig(
            output / f"pca_scatter.{extension}",
            dpi=300,
            bbox_inches="tight"
        )

    plt.close(fig)

    # Scree plot.
    fig, ax = plt.subplots(figsize=(8, 5))

    ax.bar(pc_names, explained, color="#0072B2")
    ax.set_xlabel("Principal component")
    ax.set_ylabel("Explained variance (%)")
    ax.set_title(f"PCA scree plot - {args.mode}")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    for extension in ["png", "pdf"]:
        fig.savefig(
            output / f"pca_scree.{extension}",
            dpi=300,
            bbox_inches="tight"
        )

    plt.close(fig)

    summary = {
        "mode": args.mode,
        "samples": int(X.shape[0]),
        "protein_features": int(X.shape[1]),
        "alignment_key": key,
        "standardisation": "feature-wise z-score",
        "n_components": n_components,
        "pc1_variance_pct": float(explained[0]),
        "pc2_variance_pct": float(explained[1]),
        "pc1_pc2_variance_pct": float(
            explained[:2].sum()
        ),
        "group_counts": {
            str(k): int(v)
            for k, v in groups.value_counts().items()
        }
    }

    with open(output / "pca_summary.json", "w") as f:
        json.dump(summary, f, indent=4)

    print(json.dumps(summary, indent=4))
    print("Output directory:", output)
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
