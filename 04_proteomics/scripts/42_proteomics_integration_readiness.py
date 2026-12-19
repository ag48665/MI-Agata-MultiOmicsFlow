
"""
Month 4 - Week 4
Script 42: Proteomics Integration Readiness

Prepare validated proteomics integration tables at sample,
patient, protein-feature and gene levels.

Real and synthetic datasets remain strictly separated.
"""

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
OUTPUT_ROOT = ROOT / "outputs" / "integration"


def load_differential_module():
    """Reuse the validated QC loader from Script 39."""

    path = SCRIPTS / "39_differential_proteomics.py"

    spec = importlib.util.spec_from_file_location(
        "differential_proteomics",
        path,
    )

    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {path}")

    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    return module


def require_columns(frame, columns, label):
    """Validate required table columns."""

    missing = sorted(set(columns) - set(frame.columns))

    if missing:
        raise ValueError(
            f"{label}: missing columns {missing}"
        )


def validate_identifiers(values, label, unique=False):
    """Reject missing, blank or duplicated identifiers."""

    values = pd.Series(values, dtype="string")

    if values.isna().any():
        raise ValueError(f"{label}: missing identifiers")

    if values.str.strip().eq("").any():
        raise ValueError(f"{label}: blank identifiers")

    if values.ne(values.str.strip()).any():
        raise ValueError(f"{label}: surrounding whitespace")

    if unique and values.duplicated().any():
        raise ValueError(f"{label}: duplicated identifiers")


def parse_boolean(values):
    """Parse CSV boolean values without string coercion errors."""

    parsed = (
        values.astype("string")
        .str.strip()
        .str.lower()
        .map({"true": True, "false": False})
    )

    if parsed.isna().any():
        raise ValueError("Invalid boolean values")

    return parsed.astype(bool)


def prepare_sample_manifest(matrix, metadata, mode):
    """Construct sample-level integration metadata."""

    if "sample_id" not in metadata.columns:
        metadata = metadata.rename_axis(
            "sample_id"
        ).reset_index()
    else:
        metadata = metadata.reset_index(drop=True)

    require_columns(
        metadata,
        [
            "sample_id",
            "patient_id",
            "matching_key",
            "analysis_group",
        ],
        "QC metadata",
    )

    validate_identifiers(
        metadata["sample_id"],
        "Sample IDs",
        unique=True,
    )

    validate_identifiers(
        metadata["patient_id"],
        "Patient IDs",
    )

    validate_identifiers(
        metadata["matching_key"],
        "Matching keys",
    )

    if set(matrix.columns) != set(metadata["sample_id"]):
        raise ValueError("Sample identifiers do not agree")

    manifest = (
        metadata.set_index("sample_id")
        .loc[matrix.columns]
        .rename_axis("sample_id")
        .reset_index()
    )

    manifest["dataset_mode"] = mode

    manifest["measured_features"] = (
        matrix.notna().sum(axis=0).to_numpy()
    )

    manifest["missing_features"] = (
        matrix.isna().sum(axis=0).to_numpy()
    )

    manifest["missing_fraction"] = (
        manifest["missing_features"] / matrix.shape[0]
    )

    manifest["samples_per_patient"] = (
        manifest.groupby("patient_id")["sample_id"]
        .transform("size")
    )

    manifest["multiple_samples"] = (
        manifest["samples_per_patient"] > 1
    )

    if mode == "real":
        valid_patient_ids = (
            manifest["patient_id"]
            .astype(str)
            .str.fullmatch(
                r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}"
            )
        )

        if not valid_patient_ids.all():
            raise ValueError("Unexpected TCGA patient IDs")

    else:
        if manifest["patient_id"].astype(str).str.startswith(
            "TCGA-"
        ).any():
            raise ValueError(
                "Real identifiers found in synthetic data"
            )

    return manifest


def prepare_patient_manifest(samples):
    """Summarise patients without silently aggregating samples."""

    patients = (
        samples.groupby("patient_id", sort=True)
        .agg(
            sample_count=("sample_id", "size"),
            matching_key_count=("matching_key", "nunique"),
            analysis_group_count=("analysis_group", "nunique"),
            matching_key=("matching_key", "first"),
            analysis_group=("analysis_group", "first"),
            dataset_mode=("dataset_mode", "first"),
            sample_id=("sample_id", "first"),
        )
        .reset_index()
    )

    patients["multiple_samples"] = (
        patients["sample_count"] > 1
    )

    patients["group_conflict"] = (
        patients["analysis_group_count"] > 1
    )

    patients["matching_key_conflict"] = (
        patients["matching_key_count"] > 1
    )

    patients["matching_key_collision"] = (
        patients["matching_key"].duplicated(keep=False)
    )

    patients["eligible_for_patient_matrix"] = (
        ~patients["multiple_samples"]
        & ~patients["group_conflict"]
        & ~patients["matching_key_conflict"]
        & ~patients["matching_key_collision"]
    )

    patients.loc[
        patients["group_conflict"],
        "analysis_group",
    ] = pd.NA

    patients.loc[
        patients["matching_key_conflict"],
        "matching_key",
    ] = pd.NA

    patients.loc[
        patients["multiple_samples"],
        "sample_id",
    ] = pd.NA

    patients["eligible_for_cross_omics_matching"] = (
        patients["eligible_for_patient_matrix"]
        & patients["dataset_mode"].eq("real")
    )

    return patients


def prepare_feature_manifest(matrix, mode):
    """Preserve individual RPPA features."""

    if mode == "real":
        annotation_path = (
            ROOT / "data" / "processed"
            / "protein_annotation.csv"
        )
    else:
        annotation_path = (
            ROOT / "data" / "synthetic"
            / "synthetic_protein_annotation.csv"
        )

    annotation = pd.read_csv(annotation_path)

    require_columns(
        annotation,
        ["protein_id", "gene_symbol", "protein_type"],
        "Protein annotation",
    )

    validate_identifiers(
        annotation["protein_id"],
        "Annotation protein IDs",
        unique=True,
    )

    validate_identifiers(
        matrix.index,
        "QC protein IDs",
        unique=True,
    )

    features = pd.DataFrame({
        "protein_id": matrix.index,
        "observed_samples": matrix.notna().sum(
            axis=1
        ).to_numpy(),
        "missing_samples": matrix.isna().sum(
            axis=1
        ).to_numpy(),
    })

    features = features.merge(
        annotation,
        on="protein_id",
        how="left",
        validate="one_to_one",
        indicator=True,
    )

    features["annotation_matched"] = (
        features["_merge"].eq("both")
    )

    features = features.drop(columns="_merge")

    features["dataset_mode"] = mode

    features["missing_fraction"] = (
        features["missing_samples"] / matrix.shape[1]
    )

    if not features["annotation_matched"].all():
        raise ValueError("Unmatched QC protein annotations")

    return features


def prepare_gene_manifest(features, mode):
    """Prepare exploratory gene-level integration results."""

    path = (
        ROOT / "outputs" / "interpretation"
        / mode / "ranked_genes.csv"
    )

    genes = pd.read_csv(path)

    require_columns(
        genes,
        [
            "gene_symbol",
            "feature_count",
            "representative_protein_id",
            "representative_mean_difference",
            "representative_t_statistic",
            "representative_feature_fdr",
            "direction_conflict",
        ],
        "Ranked genes",
    )

    validate_identifiers(
        genes["gene_symbol"],
        "Gene symbols",
        unique=True,
    )

    genes["direction_conflict"] = parse_boolean(
        genes["direction_conflict"]
    )

    genes["representative_feature_matched"] = (
        genes["representative_protein_id"]
        .isin(features["protein_id"])
    )

    if not genes["representative_feature_matched"].all():
        raise ValueError(
            "Ranked genes contain unmatched protein features"
        )

    genes["dataset_mode"] = mode

    genes["multiple_protein_features"] = (
        genes["feature_count"] > 1
    )

    genes["feature_fdr_below_005"] = (
        genes["representative_feature_fdr"] < 0.05
    )

    genes["eligible_for_directional_comparison"] = (
        ~genes["direction_conflict"]
        & np.isfinite(genes["representative_t_statistic"])
        & (mode == "real")
    )

    genes["statistical_inference_level"] = (
        "Representative protein feature"
    )

    genes["integration_status"] = (
        "Exploratory gene-level candidate"
        if mode == "real"
        else "Synthetic validation only"
    )

    return genes


def prepare_patient_matrix(matrix, patients):
    """Export one sample per unambiguous patient."""

    eligible = patients.loc[
        patients["eligible_for_patient_matrix"]
    ].copy()

    patient_matrix = matrix.loc[
        :, eligible["sample_id"].tolist()
    ].copy()

    patient_matrix.columns = eligible[
        "patient_id"
    ].tolist()

    patient_matrix.index.name = "protein_id"

    if patient_matrix.columns.duplicated().any():
        raise ValueError("Duplicated patient matrix columns")

    return patient_matrix


def build_summary(
    mode,
    matrix,
    samples,
    patients,
    features,
    genes,
    patient_matrix,
):
    """Generate machine-readable readiness metrics."""

    return {
        "mode": mode,
        "qc_proteomic_features": int(matrix.shape[0]),
        "qc_samples": int(matrix.shape[1]),
        "unique_patients": int(len(patients)),
        "patients_with_multiple_samples": int(
            patients["multiple_samples"].sum()
        ),
        "patients_with_group_conflicts": int(
            patients["group_conflict"].sum()
        ),
        "patients_with_matching_key_conflicts": int(
            patients["matching_key_conflict"].sum()
        ),
        "patients_with_matching_key_collisions": int(
            patients["matching_key_collision"].sum()
        ),
        "patient_matrix_columns": int(
            patient_matrix.shape[1]
        ),
        "cross_omics_matching_candidates": int(
            patients[
                "eligible_for_cross_omics_matching"
            ].sum()
        ),
        "matched_protein_annotations": int(
            features["annotation_matched"].sum()
        ),
        "missing_measurements": int(
            matrix.isna().sum().sum()
        ),
        "ranked_genes": int(len(genes)),
        "genes_with_multiple_features": int(
            genes["multiple_protein_features"].sum()
        ),
        "genes_with_direction_conflicts": int(
            genes["direction_conflict"].sum()
        ),
        "directional_comparison_candidates": int(
            genes[
                "eligible_for_directional_comparison"
            ].sum()
        ),
        "genes_with_significant_representative_features": int(
            genes["feature_fdr_below_005"].sum()
        ),
        "cross_omics_integration_performed": False,
        "cross_omics_overlap_validated": False,
        "patient_aggregation_performed": False,
        "gene_abundance_aggregation_performed": False,
        "missing_value_imputation_performed": False,
        "clinical_biomarker_claims": False,
        "limitations": [
            "Targeted RPPA panel",
            "QC analysis cohort only",
            "Multiple samples require explicit resolution",
            "Total and phosphorylated proteins remain separate",
            "Representative feature FDR is not gene-level FDR",
            "Gene-level results are exploratory",
            "Cross-omics identifier overlap remains unvalidated",
            "Synthetic data are excluded from biological integration",
        ],
    }


def run(mode):
    """Execute the integration readiness workflow."""

    print("\n=== PROTEOMICS INTEGRATION READINESS ===")
    print("Mode:", mode)

    differential = load_differential_module()

    matrix, metadata = differential.load_data(mode)

    if matrix.empty:
        raise ValueError("Empty QC matrix")

    samples = prepare_sample_manifest(
        matrix, metadata, mode
    )

    patients = prepare_patient_manifest(samples)

    features = prepare_feature_manifest(matrix, mode)

    genes = prepare_gene_manifest(features, mode)

    patient_matrix = prepare_patient_matrix(
        matrix, patients
    )

    summary = build_summary(
        mode,
        matrix,
        samples,
        patients,
        features,
        genes,
        patient_matrix,
    )

    output_dir = OUTPUT_ROOT / mode
    output_dir.mkdir(parents=True, exist_ok=True)

    samples.to_csv(
        output_dir / "sample_manifest.csv",
        index=False,
    )

    patients.to_csv(
        output_dir / "patient_manifest.csv",
        index=False,
    )

    patients.loc[
        ~patients["eligible_for_patient_matrix"]
    ].to_csv(
        output_dir / "patient_resolution_required.csv",
        index=False,
    )

    features.to_csv(
        output_dir / "protein_feature_manifest.csv",
        index=False,
    )

    genes.to_csv(
        output_dir / "gene_integration_candidates.csv",
        index=False,
    )

    patient_matrix.to_csv(
        output_dir / "patient_proteomics_matrix.csv"
    )

    with (
        output_dir / "integration_readiness_summary.json"
    ).open("w", encoding="utf-8") as handle:
        json.dump(
            summary,
            handle,
            indent=4,
            allow_nan=False,
        )

    print(json.dumps(summary, indent=4))

    print("\nOutput directory:", output_dir)
    print("=== INTEGRATION READINESS COMPLETED ===")


def main():
    parser = argparse.ArgumentParser(
        description="Proteomics integration readiness"
    )

    parser.add_argument(
        "--mode",
        choices=["real", "synthetic", "both"],
        default="both",
    )

    args = parser.parse_args()

    modes = (
        ["real", "synthetic"]
        if args.mode == "both"
        else [args.mode]
    )

    for mode in modes:
        run(mode)


if __name__ == "__main__":
    main()
