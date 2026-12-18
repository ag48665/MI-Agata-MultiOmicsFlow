# Synthetic Proteomics Demonstration Dataset

## Purpose

This dataset provides a reproducible demonstration
of the proteomics component of MI-Agata-MultiOmicsFlow
without requiring access to the original TCGA-BRCA
RPPA dataset.

## Data provenance

The dataset is artificially generated using Python
and a fixed random seed of 42.

It is designed to reproduce the general structural
format of RPPA data for software testing.

Synthetic identifiers do not represent real patients,
clinical records or biological gene annotations.

## Dataset files

| File | Dimensions |
|---|---|
| synthetic_proteomics_matrix.csv | 20 x 61 |
| synthetic_sample_metadata.csv | 60 x 14 |
| synthetic_protein_annotation.csv | 20 x 11 |

## Dataset characteristics

- Synthetic patients: 60
- Synthetic samples: 60
- Proteomic features: 20
- Putative total protein features: 15
- Phosphoprotein features: 5
- Node-positive samples: 30
- Node-negative samples: 30
- Total possible measurements: 1200
- Missing measurements: 36
- Missing measurement percentage: 3%
- Measurement completeness: 97%
- Random seed: 42

Survival outcomes are intentionally not simulated.

## Reproducibility

Run the following commands from the repository root:

    python 04_proteomics/scripts/36_generate_synthetic_proteomics.py

    python 04_proteomics/scripts/37_validate_synthetic_proteomics.py

## Validation

The synthetic dataset passed all 28 structural
and consistency checks on 18 December 2026.

- Total checks: 28
- Passed checks: 28
- Failed checks: 0
- Validation status: PASS

Validation includes identifier uniqueness, matrix
alignment, metadata consistency, group assignment,
missing measurements and numeric integrity.

## Intended use

- Pipeline development
- Software testing
- Reproducibility demonstrations
- Educational examples
- Repository demonstrations

## Limitations

This dataset is not intended for biological discovery,
clinical interpretation, biomarker validation,
survival analysis or clinical decision-making.

Synthetic group differences must not be interpreted
as evidence of real biological associations.

Structural validation does not establish biological
validity or replace a repository publication audit.

## Data availability

Original TCGA-BRCA source datasets and patient-level
processed datasets are maintained separately from
the synthetic demonstration dataset.
