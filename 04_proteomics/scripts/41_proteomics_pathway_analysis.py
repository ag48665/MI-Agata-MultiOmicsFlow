"""
MI-Agata-MultiOmicsFlow
Month 4 - Week 4
Script 41 - Proteomics Pathway Analysis

Exploratory pathway coverage and descriptive
directional analysis of targeted RPPA data.

Synthetic data are used exclusively for
technical validation.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt


# ============================================================
# 1. Configuration
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

INPUT_DIR = ROOT / "outputs" / "interpretation"
OUTPUT_DIR = ROOT / "outputs" / "pathways"

FDR_THRESHOLD = 0.05
MIN_DIRECTIONAL_GENES = 3

REAL_PATHWAYS = {
    "PI3K_AKT_mTOR": {
        "PIK3CA", "PIK3R1", "AKT1", "AKT2", "AKT3",
        "PTEN", "MTOR", "RPTOR", "RICTOR", "TSC1",
        "TSC2", "RPS6", "RPS6KB1", "EIF4EBP1",
        "PDK1", "PDPK1", "INPP4B"
    },
    "MAPK_signalling": {
        "KRAS", "NRAS", "HRAS", "BRAF", "RAF1",
        "MAP2K1", "MAP2K2", "MAPK1", "MAPK3",
        "MAPK8", "MAPK9", "MAPK14", "DUSP4",
        "DUSP6", "ELK1"
    },
    "ERBB_receptor_signalling": {
        "EGFR", "ERBB2", "ERBB3", "ERBB4",
        "GRB2", "SHC1", "SRC", "ERRFI1",
        "GAB1", "PTPN11"
    },
    "Cell_cycle": {
        "CCND1", "CCNE1", "CCNE2", "CCNB1",
        "CDK1", "CDK2", "CDK4", "CDK6",
        "CDKN1A", "CDKN1B", "CDKN2A",
        "RB1", "E2F1", "CHEK1", "CHEK2"
    },
    "Apoptosis": {
        "BCL2", "BCL2L1", "BAX", "BAK1",
        "BAD", "BID", "BCL2L11", "MCL1",
        "CASP3", "CASP7", "CASP8", "CASP9",
        "PARP1", "XIAP"
    },
    "DNA_damage_response": {
        "ATM", "ATR", "CHEK1", "CHEK2",
        "TP53", "TP53BP1", "BRCA1", "BRCA2",
        "RAD51", "H2AX", "PARP1", "MRE11"
    },
    "EMT_and_adhesion": {
        "CDH1", "CDH2", "VIM", "FN1",
        "SNAI1", "SNAI2", "TWIST1",
        "ZEB1", "ZEB2", "CTNNB1",
        "SRC", "PTK2", "ITGB1"
    },
    "Metabolic_stress": {
        "PRKAA1", "PRKAA2", "ACACA",
        "HIF1A", "NDRG1", "SLC2A1",
        "LDHA", "PKM", "HK2",
        "MTOR", "TSC2"
    }
}

SYNTHETIC_PATHWAYS = {
    "Synthetic_positive_control": {
        "SYNGENE001",
        "SYNGENE002",
        "SYNGENE003"
    },
    "Synthetic_negative_control": {
        "SYNGENE004",
        "SYNGENE005"
    },
    "Synthetic_null_control": {
        "SYNGENE006",
        "SYNGENE007",
        "SYNGENE008",
        "SYNGENE009",
        "SYNGENE010"
    },
    "Synthetic_mixed_control": {
        "SYNGENE001",
        "SYNGENE003",
        "SYNGENE004",
        "SYNGENE005"
    }
}


# ============================================================
# 2. Input validation
# ============================================================

def parse_boolean(series):
    values = (
        series.astype(str)
        .str.strip()
        .str.lower()
    )

    mapping = {
        "true": True,
        "false": False,
        "1": True,
        "0": False
    }

    if not values.isin(mapping).all():
        raise ValueError("Invalid boolean values detected.")

    return values.map(mapping).astype(bool)


def load_input(mode):
    path = INPUT_DIR / mode / "pathway_input.csv"

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path)

    required = [
        "gene_symbol",
        "representative_protein_id",
        "ranking_score",
        "representative_feature_fdr",
        "feature_count",
        "direction_conflict",
        "dataset_mode",
        "eligible_for_directional_analysis"
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Missing required columns: {missing}"
        )

    if df.empty:
        raise ValueError("Empty pathway input.")

    if df[required].isna().any().any():
        raise ValueError(
            "Missing values in required columns."
        )

    df["gene_symbol"] = (
        df["gene_symbol"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    if df["gene_symbol"].eq("").any():
        raise ValueError("Empty gene symbols.")

    if df["gene_symbol"].duplicated().any():
        raise ValueError("Duplicated gene symbols.")

    if not df["dataset_mode"].eq(mode).all():
        raise ValueError("Dataset mode mismatch.")

    for col in [
        "direction_conflict",
        "eligible_for_directional_analysis"
    ]:
        df[col] = parse_boolean(df[col])

    for col in [
        "ranking_score",
        "representative_feature_fdr"
    ]:
        df[col] = pd.to_numeric(
            df[col],
            errors="raise"
        )

        if not np.isfinite(df[col]).all():
            raise ValueError(
                f"Non-finite values in {col}"
            )

    if not df[
        "representative_feature_fdr"
    ].between(0, 1).all():
        raise ValueError("Invalid FDR values.")

    expected_eligibility = (
        ~df["direction_conflict"]
        & (mode == "real")
    )

    if not df[
        "eligible_for_directional_analysis"
    ].eq(expected_eligibility).all():
        raise ValueError(
            "Unexpected directional eligibility."
        )

    synthetic_symbols = (
        df["gene_symbol"].str.startswith("SYNGENE")
    )

    if mode == "real" and synthetic_symbols.any():
        raise ValueError(
            "Synthetic genes detected in real data."
        )

    if mode == "synthetic" and not synthetic_symbols.all():
        raise ValueError(
            "Unexpected genes in synthetic data."
        )

    return df


# ============================================================
# 3. Pathway membership
# ============================================================

def build_membership(pathways, mode):
    records = []

    for pathway, genes in pathways.items():
        for gene in sorted(genes):
            records.append({
                "pathway": pathway,
                "gene_symbol": gene,
                "dataset_mode": mode,
                "source": (
                    "Manual exploratory gene set"
                    if mode == "real"
                    else "Synthetic technical control"
                )
            })

    return pd.DataFrame(records)


# ============================================================
# 4. Pathway analysis
# ============================================================

def analyse_pathways(df, pathways, mode):
    records = []
    member_tables = []

    background = set(df["gene_symbol"])

    for pathway, genes in pathways.items():

        overlap = background.intersection(genes)

        members = df[
            df["gene_symbol"].isin(overlap)
        ].copy()

        members.insert(0, "pathway", pathway)

        members["feature_fdr_below_threshold"] = (
            members["representative_feature_fdr"]
            <= FDR_THRESHOLD
        )

        if mode == "real":
            eligible = members[
                members[
                    "eligible_for_directional_analysis"
                ]
            ].copy()
        else:
            # Technical validation only.
            eligible = members[
                ~members["direction_conflict"]
            ].copy()

        eligible_count = len(eligible)

        positive = int(
            (eligible["ranking_score"] > 0).sum()
        )

        negative = int(
            (eligible["ranking_score"] < 0).sum()
        )

        zero = int(
            (eligible["ranking_score"] == 0).sum()
        )

        mean_score = np.nan
        median_score = np.nan
        direction = "Insufficient coverage"

        if eligible_count >= MIN_DIRECTIONAL_GENES:

            mean_score = float(
                eligible["ranking_score"].mean()
            )

            median_score = float(
                eligible["ranking_score"].median()
            )

            if positive > 0 and negative == 0:
                direction = "Positive scores only"

            elif negative > 0 and positive == 0:
                direction = "Negative scores only"

            elif positive == 0 and negative == 0:
                direction = "Zero scores only"

            else:
                direction = "Mixed directions"

        records.append({
            "pathway": pathway,
            "dataset_mode": mode,
            "defined_genes": len(genes),
            "measured_genes": len(overlap),
            "coverage_percent": (
                100 * len(overlap) / len(genes)
            ),
            "background_genes": len(background),
            "directional_genes": eligible_count,
            "positive_scores": positive,
            "negative_scores": negative,
            "zero_scores": zero,
            "direction_conflicts": int(
                members["direction_conflict"].sum()
            ),
            "representative_features_fdr_le_005": int(
                members[
                    "feature_fdr_below_threshold"
                ].sum()
            ),
            "mean_ranking_score": mean_score,
            "median_ranking_score": median_score,
            "directional_pattern": direction,
            "analysis_type": (
                "Exploratory descriptive analysis"
                if mode == "real"
                else "Synthetic technical validation"
            )
        })

        member_tables.append(members)

    summary = pd.DataFrame(records)

    summary = summary.sort_values(
        ["coverage_percent", "pathway"],
        ascending=[False, True]
    ).reset_index(drop=True)

    members = pd.concat(
        member_tables,
        ignore_index=True
    )

    return summary, members


# ============================================================
# 5. Synthetic validation
# ============================================================

def validate_synthetic(df, summary):
    scores = df.set_index(
        "gene_symbol"
    )["ranking_score"]

    expected = {
        "SYNGENE001": 1,
        "SYNGENE002": 1,
        "SYNGENE003": 1,
        "SYNGENE004": -1,
        "SYNGENE005": -1
    }

    records = []

    for gene, direction in expected.items():

        present = gene in scores.index

        observed = (
            float(scores.loc[gene])
            if present
            else np.nan
        )

        correct = bool(
            present
            and np.sign(observed) == direction
        )

        records.append({
            "gene_symbol": gene,
            "expected_direction": direction,
            "observed_score": observed,
            "direction_correct": correct
        })

    validation = pd.DataFrame(records)

    positive = summary.loc[
        summary["pathway"].eq(
            "Synthetic_positive_control"
        )
    ].iloc[0]

    negative = summary.loc[
        summary["pathway"].eq(
            "Synthetic_negative_control"
        )
    ].iloc[0]

    passed = bool(
        validation["direction_correct"].all()
        and positive["positive_scores"] == 3
        and negative["negative_scores"] == 2
        and not df[
            "eligible_for_directional_analysis"
        ].any()
    )

    return validation, passed


# ============================================================
# 6. Visualisation
# ============================================================

def save_figure(fig, output, name):
    fig.savefig(
        output / f"{name}.png",
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        output / f"{name}.pdf",
        bbox_inches="tight"
    )

    plt.close(fig)


def plot_coverage(summary, output, mode):

    data = summary.sort_values(
        "coverage_percent"
    )

    fig, ax = plt.subplots(
        figsize=(11, 6)
    )

    ax.barh(
        data["pathway"],
        data["coverage_percent"],
        color="#4477AA"
    )

    ax.set_xlim(0, 100)
    ax.set_xlabel("Gene set coverage (%)")

    ax.set_title(
        f"Proteomics gene set coverage - {mode}"
    )

    ax.grid(
        axis="x",
        alpha=0.25
    )

    fig.tight_layout()

    save_figure(
        fig,
        output,
        "pathway_coverage"
    )


def plot_direction(summary, output, mode):

    data = summary.sort_values("pathway")

    fig, ax = plt.subplots(
        figsize=(11, 6)
    )

    ax.barh(
        data["pathway"],
        data["positive_scores"],
        color="#4477AA",
        label="Positive ranking score"
    )

    ax.barh(
        data["pathway"],
        -data["negative_scores"],
        color="#CC6677",
        label="Negative ranking score"
    )

    ax.axvline(
        0,
        color="black",
        linewidth=0.8
    )

    ax.set_xlabel(
        "Number of eligible genes"
    )

    ax.set_title(
        f"Descriptive score directions - {mode}"
    )

    ax.legend()

    fig.tight_layout()

    save_figure(
        fig,
        output,
        "pathway_direction"
    )


def plot_mean_scores(summary, output, mode):

    data = summary.dropna(
        subset=["mean_ranking_score"]
    ).sort_values("mean_ranking_score")

    fig, ax = plt.subplots(
        figsize=(11, 6)
    )

    if data.empty:

        ax.text(
            0.5,
            0.5,
            "Insufficient directional coverage",
            ha="center",
            va="center",
            transform=ax.transAxes
        )

    else:

        colors = [
            "#4477AA" if value >= 0
            else "#CC6677"
            for value in data["mean_ranking_score"]
        ]

        ax.barh(
            data["pathway"],
            data["mean_ranking_score"],
            color=colors
        )

    ax.axvline(
        0,
        color="black",
        linewidth=0.8
    )

    ax.set_xlabel(
        "Mean representative Welch t-statistic"
    )

    ax.set_title(
        f"Exploratory gene set scores - {mode}"
    )

    fig.tight_layout()

    save_figure(
        fig,
        output,
        "pathway_mean_scores"
    )


# ============================================================
# 7. Summary and output
# ============================================================

def run_analysis(mode):

    df = load_input(mode)

    pathways = (
        REAL_PATHWAYS
        if mode == "real"
        else SYNTHETIC_PATHWAYS
    )

    output = OUTPUT_DIR / mode

    output.mkdir(
        parents=True,
        exist_ok=True
    )

    membership = build_membership(
        pathways,
        mode
    )

    summary, members = analyse_pathways(
        df,
        pathways,
        mode
    )

    membership.to_csv(
        output / "pathway_definitions.csv",
        index=False
    )

    summary.to_csv(
        output / "pathway_summary.csv",
        index=False
    )

    members.to_csv(
        output / "pathway_gene_membership.csv",
        index=False
    )

    measured_members = set(
        members["gene_symbol"]
    )

    unmapped = df[
        ~df["gene_symbol"].isin(measured_members)
    ]

    unmapped.to_csv(
        output / "genes_outside_defined_pathways.csv",
        index=False
    )

    validation_passed = None

    if mode == "synthetic":

        validation, validation_passed = (
            validate_synthetic(df, summary)
        )

        validation.to_csv(
            output / "synthetic_validation.csv",
            index=False
        )

    report = {
        "project": "MI-Agata-MultiOmicsFlow",
        "milestone": "Month 4 - Week 4",
        "mode": mode,
        "comparison": (
            "Node-positive vs Node-negative"
        ),
        "analysis": (
            "Descriptive pathway coverage"
        ),
        "pathway_source": (
            "Manual exploratory gene sets"
            if mode == "real"
            else "Artificial technical controls"
        ),
        "input_genes": int(len(df)),
        "defined_pathways": int(len(pathways)),
        "pathways_with_measured_genes": int(
            (summary["measured_genes"] > 0).sum()
        ),
        "genes_in_defined_pathways": int(
            len(measured_members)
        ),
        "genes_outside_defined_pathways": int(
            len(unmapped)
        ),
        "direction_conflict_genes": int(
            df["direction_conflict"].sum()
        ),
        "biological_directional_eligible_genes": int(
            df[
                "eligible_for_directional_analysis"
            ].sum()
        ),
        "representative_features_fdr_le_005": int(
            (
                df["representative_feature_fdr"]
                <= FDR_THRESHOLD
            ).sum()
        ),
        "feature_fdr_threshold": FDR_THRESHOLD,
        "minimum_directional_genes": (
            MIN_DIRECTIONAL_GENES
        ),
        "formal_enrichment_performed": False,
        "pathway_significance_tested": False,
        "pathway_activation_inferred": False,
        "synthetic_validation_passed": (
            validation_passed
        ),
        "limitations": [
            "Targeted RPPA panel",
            "Manually selected gene sets",
            "Not official Reactome or KEGG pathways",
            "Overlapping gene set membership",
            "Representative feature selection",
            "Feature-level FDR is not gene-level FDR",
            "Descriptive ranking scores only",
            "No formal enrichment statistics",
            "No confirmed pathway activation",
            "No causal or clinical biomarker claims"
        ]
    }

    with open(
        output / "pathway_analysis_summary.json",
        "w",
        encoding="utf-8"
    ) as handle:

        json.dump(
            report,
            handle,
            indent=4,
            allow_nan=False
        )

    plot_coverage(
        summary,
        output,
        mode
    )

    plot_direction(
        summary,
        output,
        mode
    )

    plot_mean_scores(
        summary,
        output,
        mode
    )

    print("\n=== PATHWAY ANALYSIS SUMMARY ===")

    print(
        json.dumps(
            report,
            indent=4
        )
    )

    print("\n=== PATHWAY RESULTS ===")

    columns = [
        "pathway",
        "measured_genes",
        "coverage_percent",
        "positive_scores",
        "negative_scores",
        "mean_ranking_score"
    ]

    print(
        summary[columns].to_string(
            index=False
        )
    )

    print("\nOutput directory:", output)

    if mode == "synthetic" and not validation_passed:
        raise RuntimeError(
            "Synthetic validation failed."
        )

    print("=== PATHWAY ANALYSIS COMPLETED ===")


# ============================================================
# 8. Command-line interface
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Exploratory proteomics pathway analysis"
        )
    )

    parser.add_argument(
        "--mode",
        choices=["real", "synthetic", "both"],
        default="both"
    )

    args = parser.parse_args()

    modes = (
        ["real", "synthetic"]
        if args.mode == "both"
        else [args.mode]
    )

    for mode in modes:
        run_analysis(mode)


if __name__ == "__main__":
    main()