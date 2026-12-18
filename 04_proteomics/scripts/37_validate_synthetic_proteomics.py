"""Validate synthetic proteomics demonstration datasets."""

from pathlib import Path
import csv

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
P = BASE / "data" / "synthetic"

matrix_file = P / "synthetic_proteomics_matrix.csv"

x = pd.read_csv(matrix_file)
m = pd.read_csv(
    P / "synthetic_sample_metadata.csv",
    dtype={"sample_type_code": str}
)
a = pd.read_csv(
    P / "synthetic_protein_annotation.csv"
)

with matrix_file.open(newline="") as f:
    header = next(csv.reader(f))

features = x["Composite.Element.REF"]
samples = x.columns[1:].tolist()
values = x.iloc[:, 1:]
numeric = values.apply(pd.to_numeric, errors="coerce")

invalid = (
    values.notna() & numeric.isna()
).sum().sum()

phospho = a["protein_type"].eq("Phosphoprotein")
total = a["protein_type"].eq("Putative total protein")

checks = {
    "Matrix dimensions": x.shape == (20, 61),
    "Metadata dimensions": m.shape == (60, 14),
    "Annotation dimensions": a.shape == (20, 11),

    "Unique matrix feature IDs": features.is_unique,
    "Unique annotation IDs": a["protein_id"].is_unique,
    "Unique sample IDs": m["sample_id"].is_unique,
    "Unique patient IDs": m["patient_id"].is_unique,
    "Unique CSV headers": len(header) == len(set(header)),

    "Feature alignment":
        features.tolist() == a["protein_id"].tolist(),

    "Sample alignment":
        samples == m["sample_id"].tolist(),

    "Patient matching keys":
        m["patient_id"].equals(m["matching_key"]),

    "Synthetic sample identifiers":
        m["sample_id"].str.fullmatch(
            r"SYN-SAMPLE-\d{3}", na=False
        ).all(),

    "Synthetic patient identifiers":
        m["patient_id"].str.fullmatch(
            r"SYN-PATIENT-\d{3}", na=False
        ).all(),

    "Synthetic gene identifiers":
        a["gene_symbol"].str.fullmatch(
            r"SYNGENE\d{3}", na=False
        ).all(),

    "Synthetic cohort":
        m["cohort"].eq("SYNTHETIC").all()
        and a["cohort"].eq("SYNTHETIC").all(),

    "Synthetic assay":
        m["assay"].eq("Synthetic RPPA").all()
        and a["assay"].eq("Synthetic RPPA").all(),

    "Balanced biological groups":
        m["analysis_group"].value_counts().to_dict()
        == {"Node-negative": 30, "Node-positive": 30},

    "Correct N-stage assignment":
        m["path_n_stage"].eq(
            m["analysis_group"].map({
                "Node-negative": "N0",
                "Node-positive": "N1"
            })
        ).all(),

    "Total protein count": total.sum() == 15,
    "Phosphoprotein count": phospho.sum() == 5,

    "Phosphorylation sites present":
        a.loc[phospho, "phosphorylation_site"].notna().all(),

    "Total protein sites absent":
        a.loc[total, "phosphorylation_site"].isna().all(),

    "No non-numeric measurements": invalid == 0,

    "No infinite measurements":
        not np.isinf(numeric.to_numpy()).any(),

    "Exactly 36 missing measurements":
        numeric.isna().sum().sum() == 36,

    "No entirely missing features":
        not numeric.isna().all(axis=1).any(),

    "No entirely missing samples":
        not numeric.isna().all(axis=0).any(),

    "Survival not simulated":
        m["os_months"].isna().all()
        and m["os_status"].eq("Not simulated").all()
}

print("=== SYNTHETIC PROTEOMICS VALIDATION ===")

for name, result in checks.items():
    print(f"{name}: {'PASS' if result else 'FAIL'}")

passed = sum(bool(v) for v in checks.values())

print("\nTotal checks:", len(checks))
print("Passed checks:", passed)
print("Failed checks:", len(checks) - passed)
print("STATUS:", "PASS" if all(checks.values()) else "REVIEW")

if not all(checks.values()):
    raise SystemExit(1)
