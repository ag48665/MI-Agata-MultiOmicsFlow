
"""
Month 4 - Proteomics and Proteogenomic Integration
Script 33: Prepare proteomics data
Dataset: TCGA-BRCA PanCancer Atlas 2018
Assay: RPPA
"""

import csv
import math
import hashlib
from pathlib import Path
from collections import Counter

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
PROCESSED = BASE / "data" / "processed"
TABLES = BASE / "outputs" / "tables"

PROCESSED.mkdir(parents=True, exist_ok=True)
TABLES.mkdir(parents=True, exist_ok=True)

STUDY = "brca_tcga_pan_can_atlas_2018"

MISSING = {"", "NA", "NAN", "NULL", "N/A"}


def read_clinical(path):
    with path.open(encoding="utf-8-sig") as f:
        reader = csv.DictReader(
            (line for line in f if not line.startswith("#")),
            delimiter="\t"
        )
        return list(reader)


def unique_index(records, key):
    index = {}

    for record in records:
        identifier = record[key].strip()

        if not identifier:
            raise ValueError(f"Empty identifier: {key}")

        if identifier in index:
            raise ValueError(f"Duplicate identifier: {identifier}")

        index[identifier] = record

    return index


def write_csv(path, records, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def main():
    print("=" * 50)
    print("MONTH 4 - PROTEOMICS DATA PREPARATION")
    print("=" * 50)

    matrix_path = RAW / "data_rppa.txt"

    with matrix_path.open(encoding="utf-8-sig") as f:
        rows = list(csv.reader(f, delimiter="\t"))

    header = rows[0]

    if header[0] != "Composite.Element.REF":
        raise ValueError("Unexpected RPPA matrix header")

    samples = header[1:]
    proteins = [row[0] for row in rows[1:]]

    if len(samples) != len(set(samples)):
        raise ValueError("Duplicate sample IDs")

    if len(proteins) != len(set(proteins)):
        raise ValueError("Duplicate protein IDs")

    missing_count = 0

    for row in rows[1:]:
        if len(row) != len(header):
            raise ValueError("Inconsistent matrix dimensions")

        for value in row[1:]:
            if value.strip().upper() in MISSING:
                missing_count += 1
            elif not math.isfinite(float(value)):
                raise ValueError("Non-finite protein value")

    sample_records = read_clinical(
        RAW / "data_clinical_sample.txt"
    )

    patient_records = read_clinical(
        RAW / "data_clinical_patient.txt"
    )

    sample_index = unique_index(
        sample_records, "SAMPLE_ID"
    )

    patient_index = unique_index(
        patient_records, "PATIENT_ID"
    )

    metadata = []
    matching = []
    retained_indices = []

    for i, sample_id in enumerate(samples, start=1):

        patient_id = sample_id[:12]
        sample_record = sample_index.get(sample_id)
        patient_record = patient_index.get(patient_id)

        status = "matched"

        if sample_record is None:
            status = "sample_not_found"
        elif sample_record.get("PATIENT_ID") != patient_id:
            status = "patient_id_mismatch"
        elif patient_record is None:
            status = "patient_not_found"

        matching.append({
            "sample_id": sample_id,
            "patient_id": patient_id,
            "status": status
        })

        if status != "matched":
            continue

        retained_indices.append(i)

        metadata.append({
            "patient_id": patient_id,
            "sample_id": sample_id,
            "matching_key": sample_id,
            "cohort": "TCGA-BRCA",
            "assay": "RPPA",
            "sample_type": sample_record.get(
                "SAMPLE_TYPE", "Unknown"
            ),
            "sample_type_code": sample_id[13:15],
            "batch": "Unknown",
            "analysis_group": "Not assigned",
            "os_status": patient_record.get("OS_STATUS", ""),
            "os_months": patient_record.get("OS_MONTHS", ""),
            "path_t_stage": patient_record.get("PATH_T_STAGE", ""),
            "path_n_stage": patient_record.get("PATH_N_STAGE", ""),
            "path_m_stage": patient_record.get("PATH_M_STAGE", "")
        })

    if not metadata:
        raise ValueError("No verified sample matches")

    write_csv(
        PROCESSED / "protein_sample_metadata.csv",
        metadata,
        list(metadata[0])
    )

    write_csv(
        TABLES / "proteomics_id_matching_summary.csv",
        matching,
        ["sample_id", "patient_id", "status"]
    )

    with (PROCESSED / "proteomics_prepared_matrix.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        writer = csv.writer(f)

        for row in rows:
            writer.writerow(
                [row[0]] + [row[i] for i in retained_indices]
            )

    manifest = []

    for filename in [
        "data_rppa.txt",
        "meta_rppa.txt",
        "data_clinical_sample.txt",
        "data_clinical_patient.txt"
    ]:
        path = RAW / filename

        host = (
            "https://raw.githubusercontent.com/"
            if filename == "meta_rppa.txt"
            else "https://media.githubusercontent.com/media/"
        )

        manifest.append({
            "filename": filename,
            "study_id": STUDY,
            "source": "cBioPortal DataHub",
            "source_url": (
                host + "cBioPortal/datahub/master/public/"
                + STUDY + "/" + filename
            ),
            "size_bytes": path.stat().st_size,
            "sha256": hashlib.sha256(
                path.read_bytes()
            ).hexdigest(),
            "assay": "RPPA",
            "protein_measurement_scale": "LOG2-VALUE"
        })

    write_csv(
        RAW / "data_manifest.csv",
        manifest,
        list(manifest[0])
    )

    print("Protein features:", len(proteins))
    print("Input samples:", len(samples))
    print("Matched samples:", len(metadata))
    print("Unmatched samples:", len(samples) - len(metadata))
    print("Unique matched patients:",
          len({r["patient_id"] for r in metadata}))
    print("Missing input measurements:", missing_count)
    print("Matching results:",
          dict(Counter(r["status"] for r in matching)))

    print("\nGenerated files:")
    print("protein_sample_metadata.csv")
    print("proteomics_id_matching_summary.csv")
    print("proteomics_prepared_matrix.csv")
    print("data_manifest.csv")

    print("\nDATA PREPARATION: PASS")


if __name__ == "__main__":
    main()
