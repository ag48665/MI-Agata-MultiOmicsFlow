
"""
MI-Agata-MultiOmicsFlow
Month 4 - Week 4
Proteomics biological interpretation

Exploratory interpretation of differential RPPA features.
Supports real and synthetic datasets.

Gene-level rankings are descriptive, not gene-level
statistical significance tests.
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]

DIFFERENTIAL = ROOT / "outputs" / "differential"
OUTPUT = ROOT / "outputs" / "interpretation"

FDR_THRESHOLD = 0.05

ANNOTATION_FILES = {
    "real": (
        ROOT / "data" / "processed"
        / "protein_annotation.csv"
    ),
    "synthetic": (
        ROOT / "data" / "synthetic"
        / "synthetic_protein_annotation.csv"
    ),
}

REQUIRED_RESULTS = [
    "protein_id",
    "mean_difference",
    "welch_t_statistic",
    "p_value",
    "fdr",
]

REQUIRED_ANNOTATION = [
    "protein_id",
    "gene_symbol",
    "protein_type",
]


def validate_columns(df, required, name):
    """Validate required input columns."""

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"{name}: missing columns {missing}"
        )


def validate_identifiers(df, name):
    """Prevent missing or duplicated feature identifiers."""

    if df["protein_id"].isna().any():
        raise ValueError(
            f"{name}: missing protein identifiers"
        )

    if df["protein_id"].str.strip().eq("").any():
        raise ValueError(
            f"{name}: empty protein identifiers"
        )

    if df["protein_id"].duplicated().any():
        raise ValueError(
            f"{name}: duplicated protein identifiers"
        )


def parse_gene_symbols(value):
    """Parse potentially ambiguous gene annotations."""

    if pd.isna(value):
        return []

    tokens = re.split(
        r"[\s,;/|]+",
        str(value).strip()
    )

    return list(dict.fromkeys(
        token.upper()
        for token in tokens
        if token
        and token.upper() not in {
            "NA", "NAN", "NONE", "UNKNOWN"
        }
    ))


def mapping_class(symbols):
    """Classify feature-to-gene mappings."""

    if len(symbols) == 0:
        return "Unmapped"

    if len(symbols) == 1:
        return "Single gene"

    return "Ambiguous multiple genes"


def effect_direction(value):
    """Describe the observed direction of abundance change."""

    if pd.isna(value):
        return "Unavailable"

    if value > 0:
        return "Higher in node-positive"

    if value < 0:
        return "Lower in node-positive"

    return "No difference"


def load_inputs(mode):
    """Load differential results and protein annotations."""

    results_path = (
        DIFFERENTIAL / mode
        / "differential_results.csv"
    )

    annotation_path = ANNOTATION_FILES[mode]

    for path in [results_path, annotation_path]:
        if not path.is_file():
            raise FileNotFoundError(path)

    results = pd.read_csv(
        results_path,
        dtype={"protein_id": str}
    )

    annotation = pd.read_csv(
        annotation_path,
        dtype={"protein_id": str}
    )

    validate_columns(
        results,
        REQUIRED_RESULTS,
        "Differential results"
    )

    validate_columns(
        annotation,
        REQUIRED_ANNOTATION,
        "Protein annotation"
    )

    validate_identifiers(
        results,
        "Differential results"
    )

    validate_identifiers(
        annotation,
        "Protein annotation"
    )

    for col in REQUIRED_RESULTS[1:]:
        results[col] = pd.to_numeric(
            results[col],
            errors="raise"
        )

    for col in ["p_value", "fdr"]:
        values = results[col].dropna()

        if not values.between(0, 1).all():
            raise ValueError(
                f"Invalid probability values in {col}"
            )

    return results, annotation


def annotate_results(results, annotation):
    """Merge differential features with biological metadata."""

    merged = results.merge(
        annotation,
        on="protein_id",
        how="left",
        validate="one_to_one",
        indicator=True
    )

    merged["annotation_matched"] = (
        merged["_merge"] == "both"
    )

    merged = merged.drop(columns="_merge")

    merged["parsed_gene_symbols"] = (
        merged["gene_symbol"]
        .apply(parse_gene_symbols)
    )

    merged["gene_count"] = (
        merged["parsed_gene_symbols"]
        .apply(len)
    )

    merged["mapping_class"] = (
        merged["parsed_gene_symbols"]
        .apply(mapping_class)
    )

    merged["observed_direction"] = (
        merged["mean_difference"]
        .apply(effect_direction)
    )

    merged["fdr_significant"] = (
        merged["fdr"] <= FDR_THRESHOLD
    )

    merged["absolute_mean_difference"] = (
        merged["mean_difference"].abs()
    )

    merged["absolute_t_statistic"] = (
        merged["welch_t_statistic"].abs()
    )

    merged["valid_test"] = np.isfinite(
        merged[
            [
                "mean_difference",
                "welch_t_statistic",
                "p_value",
                "fdr",
            ]
        ]
    ).all(axis=1)

    merged["resolved_gene_symbol"] = (
        merged["parsed_gene_symbols"]
        .apply(
            lambda genes:
            genes[0] if len(genes) == 1 else ""
        )
    )

    return merged


def rank_proteins(annotated):
    """Rank individual tested proteomic features."""

    ranked = annotated.loc[
        annotated["valid_test"]
    ].copy()

    ranked = ranked.sort_values(
        by=[
            "fdr",
            "p_value",
            "absolute_t_statistic",
            "protein_id",
        ],
        ascending=[
            True,
            True,
            False,
            True,
        ],
        kind="stable"
    ).reset_index(drop=True)

    ranked.insert(
        0,
        "protein_rank",
        np.arange(1, len(ranked) + 1)
    )

    return ranked


def build_gene_rankings(ranked):
    """
    Build descriptive gene-level summaries.

    Ambiguous multi-gene mappings are excluded.
    The representative feature has the best protein rank.

    Representative statistics are not gene-level p-values
    or gene-level FDR estimates.
    """

    eligible = ranked.loc[
        ranked["mapping_class"] == "Single gene"
    ].copy()

    columns = [
        "gene_symbol",
        "feature_count",
        "protein_types",
        "higher_features",
        "lower_features",
        "zero_effect_features",
        "direction_conflict",
        "significant_feature_count",
        "representative_protein_id",
        "representative_protein_type",
        "representative_mean_difference",
        "representative_t_statistic",
        "representative_p_value",
        "representative_feature_fdr",
        "representative_protein_rank",
    ]

    rows = []

    for gene, group in eligible.groupby(
        "resolved_gene_symbol",
        sort=True
    ):
        group = group.sort_values("protein_rank")

        representative = group.iloc[0]

        higher = int(
            (group["mean_difference"] > 0).sum()
        )

        lower = int(
            (group["mean_difference"] < 0).sum()
        )

        zero = int(
            (group["mean_difference"] == 0).sum()
        )

        types = sorted(
            group["protein_type"]
            .dropna()
            .astype(str)
            .unique()
        )

        rows.append({
            "gene_symbol": gene,
            "feature_count": int(len(group)),
            "protein_types": "; ".join(types),
            "higher_features": higher,
            "lower_features": lower,
            "zero_effect_features": zero,
            "direction_conflict": (
                higher > 0 and lower > 0
            ),
            "significant_feature_count": int(
                group["fdr_significant"].sum()
            ),
            "representative_protein_id":
                representative["protein_id"],
            "representative_protein_type":
                representative["protein_type"],
            "representative_mean_difference":
                representative["mean_difference"],
            "representative_t_statistic":
                representative["welch_t_statistic"],
            "representative_p_value":
                representative["p_value"],
            "representative_feature_fdr":
                representative["fdr"],
            "representative_protein_rank":
                representative["protein_rank"],
        })

    genes = pd.DataFrame(
        rows,
        columns=columns
    )

    genes = genes.sort_values(
        "representative_protein_rank",
        kind="stable"
    ).reset_index(drop=True)

    genes.insert(
        0,
        "gene_rank",
        np.arange(1, len(genes) + 1)
    )

    return genes


def build_pathway_input(genes, mode):
    """
    Prepare exploratory ranked pathway input.

    Synthetic gene symbols are not biological identifiers.
    Genes with opposing feature directions are flagged
    and excluded from the default directional input.
    """

    pathway = genes[
        [
            "gene_symbol",
            "representative_protein_id",
            "representative_t_statistic",
            "representative_feature_fdr",
            "feature_count",
            "direction_conflict",
        ]
    ].copy()

    pathway = pathway.rename(
        columns={
            "representative_t_statistic":
                "ranking_score"
        }
    )

    pathway["dataset_mode"] = mode

    pathway["eligible_for_directional_analysis"] = (
        ~pathway["direction_conflict"].astype(bool)
        & (mode == "real")
    )

    pathway = pathway.sort_values(
        ["ranking_score", "gene_symbol"],
        ascending=[False, True],
        kind="stable"
    ).reset_index(drop=True)

    return pathway


def prepare_export(df):
    """Convert list-valued annotations into readable text."""

    export = df.copy()

    if "parsed_gene_symbols" in export.columns:
        export["parsed_gene_symbols"] = (
            export["parsed_gene_symbols"]
            .apply(lambda genes: ";".join(genes))
        )

    return export


def build_summary(
    mode,
    annotated,
    ranked,
    genes,
    ambiguous,
    conflicts,
    pathway
):
    """Create machine-readable interpretation metadata."""

    total = len(annotated)

    matched = int(
        annotated["annotation_matched"].sum()
    )

    return {
        "mode": mode,
        "comparison":
            "Node-positive vs Node-negative",
        "analysis_type":
            "Exploratory biological interpretation",
        "fdr_threshold": FDR_THRESHOLD,
        "total_proteomic_features": int(total),
        "matched_features": matched,
        "unmatched_features": int(total - matched),
        "annotation_match_percentage": (
            round(100 * matched / total, 2)
            if total else 0.0
        ),
        "ranked_proteomic_features": int(len(ranked)),
        "untested_or_invalid_features": int(
            total - len(ranked)
        ),
        "significant_proteomic_features": int(
            ranked["fdr_significant"].sum()
        ),
        "single_gene_features": int(
            (
                annotated["mapping_class"]
                == "Single gene"
            ).sum()
        ),
        "ambiguous_mapping_features": int(
            len(ambiguous)
        ),
        "unmapped_gene_features": int(
            (
                annotated["mapping_class"]
                == "Unmapped"
            ).sum()
        ),
        "unique_ranked_genes": int(len(genes)),
        "genes_with_multiple_features": int(
            (genes["feature_count"] > 1).sum()
        ),
        "genes_with_direction_conflicts": int(
            len(conflicts)
        ),
        "pathway_input_genes": int(len(pathway)),
        "directional_pathway_eligible_genes": int(
            pathway[
                "eligible_for_directional_analysis"
            ].sum()
        ),
        "protein_type_counts": {
            str(key): int(value)
            for key, value in annotated[
                "protein_type"
            ].value_counts(
                dropna=False
            ).items()
        },
        "gene_ranking_strategy":
            "Best-ranked unambiguous proteomic feature",
        "gene_level_statistical_inference": False,
        "ambiguous_mappings_in_gene_ranking": False,
        "pathway_ranking_score":
            "Representative signed Welch t-statistic",
        "pathway_enrichment_performed": False,
        "pathway_background":
            "Measured RPPA panel required",
        "synthetic_biological_interpretation": False,
        "covariate_adjustment": False,
        "limitations": [
            "Targeted RPPA panel",
            "Feature-level statistical inference",
            "Multiple features may represent one gene",
            "Total and phosphorylated proteins differ",
            "Representative feature selection is exploratory",
            "Opposing directions do not imply annotation errors",
            "No confirmed pathway activation",
            "No causal or clinical biomarker claims",
        ],
    }


def validate_outputs(
    annotated,
    ranked,
    genes,
    ambiguous,
    pathway
):
    """Validate internal consistency of generated tables."""

    if annotated["protein_id"].duplicated().any():
        raise ValueError(
            "Duplicated annotated feature identifiers"
        )

    if not annotated["annotation_matched"].all():
        raise ValueError(
            "Unmatched differential features detected"
        )

    if ranked["protein_id"].duplicated().any():
        raise ValueError(
            "Duplicated ranked feature identifiers"
        )

    if genes["gene_symbol"].duplicated().any():
        raise ValueError(
            "Duplicated ranked gene identifiers"
        )

    if pathway["gene_symbol"].duplicated().any():
        raise ValueError(
            "Duplicated pathway gene identifiers"
        )

    if not ambiguous["gene_count"].gt(1).all():
        raise ValueError(
            "Invalid ambiguous mapping classification"
        )

    expected = int(
        (
            ranked["mapping_class"]
            == "Single gene"
        ).sum()
    )

    observed = int(
        genes["feature_count"].sum()
    )

    if expected != observed:
        raise ValueError(
            "Gene aggregation feature count mismatch"
        )

    if len(pathway) != len(genes):
        raise ValueError(
            "Pathway input gene count mismatch"
        )

    if not ranked["fdr"].is_monotonic_increasing:
        raise ValueError(
            "Incorrect feature ranking order"
        )


def run_analysis(mode):
    """Execute biological interpretation for one dataset."""

    print("\n" + "=" * 65)
    print("PROTEOMICS BIOLOGICAL INTERPRETATION")
    print("Mode:", mode)
    print("=" * 65)

    results, annotation = load_inputs(mode)

    annotated = annotate_results(
        results,
        annotation
    )

    ranked = rank_proteins(annotated)

    genes = build_gene_rankings(ranked)

    ambiguous = annotated.loc[
        annotated["mapping_class"]
        == "Ambiguous multiple genes"
    ].copy()

    conflicts = genes.loc[
        genes["direction_conflict"].astype(bool)
    ].copy()

    pathway = build_pathway_input(
        genes,
        mode
    )

    validate_outputs(
        annotated,
        ranked,
        genes,
        ambiguous,
        pathway
    )

    summary = build_summary(
        mode,
        annotated,
        ranked,
        genes,
        ambiguous,
        conflicts,
        pathway
    )

    output_dir = OUTPUT / mode

    output_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    tables = {
        "annotated_proteins.csv": annotated,
        "ranked_proteins.csv": ranked,
        "ranked_genes.csv": genes,
        "ambiguous_mappings.csv": ambiguous,
        "direction_conflicts.csv": conflicts,
        "pathway_input.csv": pathway,
    }

    for filename, table in tables.items():
        prepare_export(table).to_csv(
            output_dir / filename,
            index=False
        )

        print(
            f"Saved {filename}: "
            f"{len(table)} rows"
        )

    summary_path = (
        output_dir
        / "interpretation_summary.json"
    )

    with summary_path.open(
        "w",
        encoding="utf-8"
    ) as handle:
        json.dump(
            summary,
            handle,
            indent=4,
            allow_nan=False
        )

        handle.write("\n")

    print("\n=== INTERPRETATION SUMMARY ===")

    print(
        json.dumps(
            summary,
            indent=4
        )
    )

    print("\n=== TOP 10 RANKED GENES ===")

    print(
        genes[
            [
                "gene_rank",
                "gene_symbol",
                "feature_count",
                "representative_mean_difference",
                "representative_feature_fdr",
                "direction_conflict",
            ]
        ].head(10).to_string(index=False)
    )

    print("\nOutput directory:", output_dir)

    print(
        "=== BIOLOGICAL INTERPRETATION COMPLETED ==="
    )


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Exploratory interpretation "
            "of differential proteomics"
        )
    )

    parser.add_argument(
        "--mode",
        choices=[
            "real",
            "synthetic",
            "both"
        ],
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
