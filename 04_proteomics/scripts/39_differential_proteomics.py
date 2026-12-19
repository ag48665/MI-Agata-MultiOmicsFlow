"""Differential proteomics analysis: node-positive vs node-negative."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from scipy.stats import ttest_ind


ROOT = Path(__file__).resolve().parents[1]

FDR_THRESHOLD = 0.05
MIN_GROUP_SIZE = 3

NEGATIVE = "Node-negative"
POSITIVE = "Node-positive"


def benjamini_hochberg(p_values):
    """Apply Benjamini-Hochberg multiple testing correction."""

    p_values = np.asarray(p_values, dtype=float)
    adjusted = np.full(p_values.shape, np.nan)

    valid = np.isfinite(p_values)
    p = p_values[valid]

    if len(p) == 0:
        return adjusted

    order = np.argsort(p)
    ranked = p[order]

    n = len(ranked)

    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)

    restored = np.empty(n)
    restored[order] = q

    adjusted[valid] = restored

    return adjusted


def load_data(mode):
    """Load QC matrix and matching sample metadata."""

    input_dir = ROOT / "outputs" / "qc" / mode

    matrix_path = input_dir / "proteomics_qc_matrix.csv"
    metadata_path = input_dir / "proteomics_qc_metadata.csv"

    for path in [matrix_path, metadata_path]:
        if not path.exists():
            raise FileNotFoundError(path)

    matrix = pd.read_csv(matrix_path, index_col=0)

    metadata = pd.read_csv(
        metadata_path,
        dtype={"sample_id": str}
    )

    matrix.columns = matrix.columns.astype(str)

    required = ["sample_id", "analysis_group"]

    for column in required:
        if column not in metadata.columns:
            raise ValueError(
                f"Missing metadata column: {column}"
            )

    if metadata["sample_id"].isna().any():
        raise ValueError("Missing sample IDs")

    if not matrix.index.is_unique:
        raise ValueError("Duplicate protein identifiers")

    if not matrix.columns.is_unique:
        raise ValueError("Duplicate matrix sample IDs")

    if metadata["sample_id"].duplicated().any():
        raise ValueError("Duplicate metadata sample IDs")

    metadata = metadata.set_index("sample_id")

    if set(matrix.columns) != set(metadata.index):
        raise ValueError(
            "Matrix and metadata sample IDs do not agree"
        )

    metadata = metadata.loc[matrix.columns]

    matrix = matrix.apply(
        pd.to_numeric,
        errors="raise"
    )

    if np.isinf(matrix.to_numpy()).any():
        raise ValueError("Infinite protein measurements")

    if not metadata["analysis_group"].isin(
        [NEGATIVE, POSITIVE]
    ).all():
        raise ValueError("Unexpected analysis groups")

    return matrix, metadata


def analyse_proteins(matrix, metadata):
    """Perform protein-wise Welch t-tests."""

    negative_ids = metadata.index[
        metadata["analysis_group"] == NEGATIVE
    ]

    positive_ids = metadata.index[
        metadata["analysis_group"] == POSITIVE
    ]

    if min(len(negative_ids), len(positive_ids)) < MIN_GROUP_SIZE:
        raise ValueError("Insufficient samples in analysis groups")

    results = []

    for protein_id, row in matrix.iterrows():

        negative = row.loc[negative_ids].dropna()
        positive = row.loc[positive_ids].dropna()

        n_negative = len(negative)
        n_positive = len(positive)

        mean_negative = (
            float(negative.mean())
            if n_negative else np.nan
        )

        mean_positive = (
            float(positive.mean())
            if n_positive else np.nan
        )

        mean_difference = mean_positive - mean_negative

        statistic = np.nan
        p_value = np.nan

        if (
            n_negative >= MIN_GROUP_SIZE
            and n_positive >= MIN_GROUP_SIZE
        ):

            test = ttest_ind(
                positive.to_numpy(),
                negative.to_numpy(),
                equal_var=False
            )

            statistic = float(test.statistic)
            p_value = float(test.pvalue)

            if not np.isfinite(statistic) or not np.isfinite(p_value):
                statistic = np.nan
                p_value = np.nan

        results.append({
            "protein_id": str(protein_id),
            "n_node_negative": n_negative,
            "n_node_positive": n_positive,
            "missing_node_negative": (
                len(negative_ids) - n_negative
            ),
            "missing_node_positive": (
                len(positive_ids) - n_positive
            ),
            "mean_node_negative": mean_negative,
            "mean_node_positive": mean_positive,
            "mean_difference": mean_difference,
            "welch_t_statistic": statistic,
            "p_value": p_value
        })

    results = pd.DataFrame(results)

    results["fdr"] = benjamini_hochberg(
        results["p_value"].to_numpy()
    )

    results["significant"] = (
        results["fdr"] < FDR_THRESHOLD
    )

    results["direction"] = "Not significant"

    results.loc[
        results["fdr"].isna(),
        "direction"
    ] = "Not tested"

    results.loc[
        results["significant"]
        & (results["mean_difference"] > 0),
        "direction"
    ] = "Higher in node-positive"

    results.loc[
        results["significant"]
        & (results["mean_difference"] < 0),
        "direction"
    ] = "Lower in node-positive"

    results = results.sort_values(
        ["fdr", "p_value"],
        na_position="last"
    ).reset_index(drop=True)

    return results


def create_volcano_plot(results, output_dir, mode):
    """Generate differential abundance volcano plot."""

    plot_data = results.dropna(
        subset=["mean_difference", "fdr"]
    ).copy()

    plot_data["minus_log10_fdr"] = -np.log10(
        plot_data["fdr"].clip(lower=1e-300)
    )

    colours = {
        "Not significant": "#999999",
        "Higher in node-positive": "#D55E00",
        "Lower in node-positive": "#0072B2"
    }

    fig, ax = plt.subplots(figsize=(10, 7))

    for direction, colour in colours.items():

        subset = plot_data[
            plot_data["direction"] == direction
        ]

        ax.scatter(
            subset["mean_difference"],
            subset["minus_log10_fdr"],
            c=colour,
            label=f"{direction} (n={len(subset)})",
            alpha=0.75,
            s=35
        )

    ax.axhline(
        -np.log10(FDR_THRESHOLD),
        color="black",
        linestyle="--",
        linewidth=1
    )

    ax.axvline(
        0,
        color="black",
        linestyle=":",
        linewidth=1
    )

    ax.set_xlabel(
        "Mean abundance difference "
        "(node-positive minus node-negative)"
    )

    ax.set_ylabel("-log10(FDR)")

    ax.set_title(
        f"Differential proteomics - {mode} data"
    )

    ax.legend(fontsize=9)

    fig.tight_layout()

    fig.savefig(
        output_dir / "volcano_plot.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        output_dir / "volcano_plot.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)


def create_pvalue_histogram(results, output_dir):
    """Generate histogram of valid raw p-values."""

    valid = results["p_value"].dropna()

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.hist(
        valid,
        bins=np.linspace(0, 1, 21),
        color="#0072B2",
        edgecolor="white"
    )

    ax.set_xlabel("Raw p-value")
    ax.set_ylabel("Number of proteins")
    ax.set_title("Distribution of differential analysis p-values")

    fig.tight_layout()

    fig.savefig(
        output_dir / "pvalue_histogram.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        output_dir / "pvalue_histogram.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)


def run_analysis(mode):
    """Run the differential proteomics workflow."""

    print("=== DIFFERENTIAL PROTEOMICS ===")
    print("Mode:", mode)

    matrix, metadata = load_data(mode)

    print("Matrix shape:", matrix.shape)
    print("Metadata rows:", len(metadata))

    group_counts = metadata[
        "analysis_group"
    ].value_counts()

    print("\nAnalysis groups:")
    print(group_counts.to_string())

    print(
        "\nMissing measurements:",
        int(matrix.isna().sum().sum())
    )

    output_dir = (
        ROOT / "outputs" / "differential" / mode
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    results = analyse_proteins(
        matrix,
        metadata
    )

    significant = results[
        results["significant"]
    ].copy()

    results.to_csv(
        output_dir / "differential_results.csv",
        index=False
    )

    significant.to_csv(
        output_dir / "significant_proteins.csv",
        index=False
    )

    results.dropna(
        subset=["p_value"]
    ).head(20).to_csv(
        output_dir / "top20_proteins.csv",
        index=False
    )

    create_volcano_plot(
        results,
        output_dir,
        mode
    )

    create_pvalue_histogram(
        results,
        output_dir
    )

    summary = {
        "mode": mode,
        "comparison": (
            "Node-positive vs Node-negative"
        ),
        "statistical_test": "Welch t-test",
        "multiple_testing_correction": (
            "Benjamini-Hochberg"
        ),
        "fdr_threshold": FDR_THRESHOLD,
        "minimum_group_size": MIN_GROUP_SIZE,
        "total_proteins": int(matrix.shape[0]),
        "total_samples": int(matrix.shape[1]),
        "node_negative_samples": int(
            group_counts.get(NEGATIVE, 0)
        ),
        "node_positive_samples": int(
            group_counts.get(POSITIVE, 0)
        ),
        "missing_measurements": int(
            matrix.isna().sum().sum()
        ),
        "proteins_tested": int(
            results["p_value"].notna().sum()
        ),
        "proteins_not_tested": int(
            results["p_value"].isna().sum()
        ),
        "significant_proteins": int(
            len(significant)
        ),
        "higher_in_node_positive": int(
            (
                significant["mean_difference"] > 0
            ).sum()
        ),
        "lower_in_node_positive": int(
            (
                significant["mean_difference"] < 0
            ).sum()
        ),
        "missing_value_strategy": (
            "Available observations per protein"
        ),
        "effect_size": (
            "Difference in mean QC abundance"
        ),
        "covariate_adjustment": False
    }

    with open(
        output_dir / "differential_summary.json",
        "w",
        encoding="utf-8"
    ) as handle:

        json.dump(
            summary,
            handle,
            indent=4
        )

    print("\n=== ANALYSIS SUMMARY ===")

    print(
        json.dumps(
            summary,
            indent=4
        )
    )

    print("\n=== TOP 10 PROTEINS ===")

    print(
        results[
            [
                "protein_id",
                "mean_difference",
                "p_value",
                "fdr",
                "direction"
            ]
        ].head(10).to_string(index=False)
    )

    print("\nOutput directory:", output_dir)

    print("=== ANALYSIS COMPLETED ===")


def main():

    parser = argparse.ArgumentParser(
        description="Differential proteomics analysis"
    )

    parser.add_argument(
        "--mode",
        choices=["real", "synthetic"],
        required=True
    )

    args = parser.parse_args()

    run_analysis(args.mode)


if __name__ == "__main__":
    main()
