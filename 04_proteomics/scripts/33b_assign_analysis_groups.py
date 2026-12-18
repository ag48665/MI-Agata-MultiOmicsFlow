from pathlib import Path
import pandas as pd

BASE = Path("04_proteomics")

metadata_path = (
    BASE / "data/processed/protein_sample_metadata.csv"
)

clinical_path = (
    BASE / "data/raw/data_clinical_patient.txt"
)

meta = pd.read_csv(metadata_path, dtype=str)

clinical = pd.read_csv(
    clinical_path,
    sep="\t",
    comment="#",
    dtype=str
)

assert meta["sample_id"].is_unique
assert clinical["PATIENT_ID"].is_unique

negative = {"N0", "N0 (I-)"}

positive = {
    "N1", "N1A", "N1B", "N1C", "N1MI",
    "N2", "N2A", "N2B",
    "N3", "N3A", "N3B", "N3C"
}

def assign_group(stage):
    if pd.isna(stage):
        return "Excluded"

    stage = stage.strip().upper()

    if stage in negative:
        return "Node-negative"

    if stage in positive:
        return "Node-positive"

    return "Excluded"

stage_map = clinical.set_index(
    "PATIENT_ID"
)["PATH_N_STAGE"]

meta["path_n_stage"] = meta["patient_id"].map(
    stage_map
)

meta["analysis_group"] = meta["path_n_stage"].apply(
    assign_group
)

print("=== ANALYSIS GROUPS ===")
print(meta["analysis_group"].value_counts())

patients = meta[
    ["patient_id", "analysis_group"]
].drop_duplicates()

assert patients["patient_id"].is_unique

print("\n=== UNIQUE PATIENT COUNTS ===")
print(patients["analysis_group"].value_counts())

print("\n=== STAGE CLASSIFICATION ===")
print(pd.crosstab(
    meta["path_n_stage"].fillna("Missing"),
    meta["analysis_group"]
))

assert len(meta) == 876
assert meta["analysis_group"].notna().all()

meta.to_csv(metadata_path, index=False)

out = BASE / "outputs/tables"
out.mkdir(parents=True, exist_ok=True)

summary = (
    patients["analysis_group"]
    .value_counts()
    .rename_axis("analysis_group")
    .reset_index(name="patient_count")
)

summary.to_csv(
    out / "proteomics_analysis_group_summary.csv",
    index=False
)

print("\nSTATUS: PASS")
print("Updated:", metadata_path)
