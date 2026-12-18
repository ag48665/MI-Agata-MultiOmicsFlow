"""Generate independent synthetic RPPA-like demonstration data."""

from pathlib import Path

import numpy as np
import pandas as pd


BASE = Path(__file__).resolve().parents[1]
OUT = BASE / "data" / "synthetic"

OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
N_SAMPLES = 60
N_FEATURES = 20

rng = np.random.default_rng(SEED)

# Synthetic identifiers
sample_ids = [
    f"SYN-SAMPLE-{i:03d}"
    for i in range(1, N_SAMPLES + 1)
]

patient_ids = [
    f"SYN-PATIENT-{i:03d}"
    for i in range(1, N_SAMPLES + 1)
]

groups = np.array(
    ["Node-negative"] * 30 +
    ["Node-positive"] * 30
)

# Synthetic protein annotations
annotations = []

for i in range(1, N_FEATURES + 1):
    gene = f"SYNGENE{i:03d}"
    is_phospho = i > 15

    antibody = (
        f"{gene}_pS100"
        if is_phospho else gene
    )

    annotations.append({
        "protein_id": f"{gene}|{antibody}",
        "gene_symbol": gene,
        "antibody_name": antibody,
        "protein_type": (
            "Phosphoprotein"
            if is_phospho
            else "Putative total protein"
        ),
        "phosphorylation_site": (
            "S100" if is_phospho else ""
        ),
        "protein_accession": "",
        "assay": "Synthetic RPPA",
        "cohort": "SYNTHETIC",
        "mapping_source": "Synthetic generator",
        "mapping_status": "Synthetic",
        "annotation_status": "Synthetic"
    })

annotation = pd.DataFrame(annotations)

# Simulated log2-like measurements
values = rng.normal(
    loc=0.0,
    scale=1.0,
    size=(N_FEATURES, N_SAMPLES)
)

# Artificial group effects for pipeline testing
values[:3, groups == "Node-positive"] += 0.8
values[3:5, groups == "Node-positive"] -= 0.6

# Introduce exactly 3% missing measurements
n_missing = int(values.size * 0.03)

missing_positions = rng.choice(
    values.size,
    size=n_missing,
    replace=False
)

values.flat[missing_positions] = np.nan

matrix = pd.DataFrame(
    values,
    columns=sample_ids
)

matrix.insert(
    0,
    "Composite.Element.REF",
    annotation["protein_id"]
)

# Synthetic sample metadata
metadata = pd.DataFrame({
    "patient_id": patient_ids,
    "sample_id": sample_ids,
    "matching_key": patient_ids,
    "cohort": "SYNTHETIC",
    "assay": "Synthetic RPPA",
    "sample_type": "Primary",
    "sample_type_code": "01",
    "batch": "SYN-BATCH-01",
    "analysis_group": groups,
    "os_status": "Not simulated",
    "os_months": np.nan,
    "path_t_stage": "Not simulated",
    "path_n_stage": np.where(
        groups == "Node-positive", "N1", "N0"
    ),
    "path_m_stage": "Not simulated"
})

# Save demonstration datasets
matrix.to_csv(
    OUT / "synthetic_proteomics_matrix.csv",
    index=False
)

metadata.to_csv(
    OUT / "synthetic_sample_metadata.csv",
    index=False
)

annotation.to_csv(
    OUT / "synthetic_protein_annotation.csv",
    index=False
)

print("=== SYNTHETIC PROTEOMICS DATASET ===")
print("Random seed:", SEED)
print("Matrix shape:", matrix.shape)
print("Metadata shape:", metadata.shape)
print("Annotation shape:", annotation.shape)
print("Missing measurements:", np.isnan(values).sum())
print("Missing percentage:",
      round(np.isnan(values).mean() * 100, 2))

print("\nAnalysis groups:")
print(metadata["analysis_group"].value_counts())

print("\nProtein types:")
print(annotation["protein_type"].value_counts())

print("\nOutput directory:", OUT)
print("GENERATION: COMPLETE")
