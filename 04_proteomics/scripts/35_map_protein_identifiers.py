
"""
Month 4 - Proteomics and Proteogenomic Integration
Script 35: Map protein identifiers
Dataset: TCGA-BRCA PanCancer Atlas 2018
Assay: RPPA
"""

import csv
import re
from pathlib import Path
from collections import Counter

BASE = Path(__file__).resolve().parents[1]
RAW = BASE / "data" / "raw"
PROCESSED = BASE / "data" / "processed"

INPUT = RAW / "data_rppa.txt"
OUTPUT = PROCESSED / "protein_annotation.csv"


def main():

    print("=" * 50)
    print("PROTEIN IDENTIFIER ANNOTATION")
    print("=" * 50)

    annotations = []

    with INPUT.open(encoding="utf-8-sig") as f:

        reader = csv.reader(f, delimiter="\t")
        next(reader)

        for row in reader:

            if not row:
                continue

            protein_id = row[0].strip()

            gene, separator, antibody = protein_id.partition("|")

            gene = gene.strip() if separator else ""
            antibody = antibody.strip() if separator else protein_id

            phospho_match = re.search(
                r"_p([STY]\d+(?:[STY]\d+)*)",
                antibody,
                flags=re.IGNORECASE
            )

            if phospho_match:

                protein_type = "Phosphoprotein"
                phospho_site = phospho_match.group(1)

            elif re.search(
                r"phospho|_p",
                antibody,
                flags=re.IGNORECASE
            ):

                protein_type = "Possible phosphoprotein"
                phospho_site = "Unresolved"

            else:

                protein_type = "Putative total protein"
                phospho_site = ""

            if not gene:

                mapping_status = "Unmapped"

            elif re.search(r"[;,/ ]", gene):

                mapping_status = "Ambiguous source mapping"

            else:

                mapping_status = "Source gene symbol"

            annotations.append({
                "protein_id": protein_id,
                "gene_symbol": gene,
                "antibody_name": antibody,
                "protein_type": protein_type,
                "phosphorylation_site": phospho_site,
                "protein_accession": "",
                "assay": "RPPA",
                "cohort": "TCGA-BRCA",
                "mapping_source": "cBioPortal RPPA identifiers",
                "mapping_status": mapping_status,
                "annotation_status": "Provisional"
            })

    if not annotations:
        raise ValueError("No protein annotations found")

    identifiers = [
        row["protein_id"] for row in annotations
    ]

    if len(identifiers) != len(set(identifiers)):
        raise ValueError("Duplicate protein identifiers")

    PROCESSED.mkdir(parents=True, exist_ok=True)

    with OUTPUT.open(
        "w", newline="", encoding="utf-8"
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(annotations[0])
        )

        writer.writeheader()
        writer.writerows(annotations)

    print("Total protein features:", len(annotations))

    print("\nProtein types:")

    for name, count in Counter(
        row["protein_type"] for row in annotations
    ).items():

        print(f" - {name}: {count}")

    print("\nMapping status:")

    for name, count in Counter(
        row["mapping_status"] for row in annotations
    ).items():

        print(f" - {name}: {count}")

    print("\nUnique source gene labels:", len({
        row["gene_symbol"]
        for row in annotations
        if row["gene_symbol"]
    }))

    print("\nOutput:", OUTPUT)

    print("\nINITIAL ANNOTATION: PASS")


if __name__ == "__main__":
    main()
