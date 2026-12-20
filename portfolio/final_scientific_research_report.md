# Multi-Omics Integration and Survival Modeling in Breast Cancer

**Author:** Agata

**Project:** MI-Agata-MultiOmicsFlow

**Dataset:** TCGA-BRCA

**Study type:** Exploratory computational research

**Report date:** 20 December 2026

## Abstract

This project investigated the integration of genomic,
epigenomic, transcriptomic and proteomic data in breast
cancer, followed by exploratory overall survival modeling.

A matched cohort of 73 patients was established across
four molecular modalities. Seven survival model
configurations were evaluated using repeated internal
cross-validation.

The clinical baseline achieved a mean Harrell C-index
of 0.5977, compared with 0.5714 for the clinical model
combined with integrated multi-omics features.

Under the evaluated modeling protocol, molecular
integration did not improve mean discrimination
relative to the clinical baseline.

## 1. Introduction

Breast cancer is molecularly heterogeneous.
Multi-omics analysis provides a framework for
investigating relationships between different layers
of molecular information.

This project explored molecular data preparation,
cross-platform integration, biological interpretation
and survival machine learning within a reproducible
computational workflow.

## 2. Research Objectives

- Process and assess four molecular data modalities.
- Establish a matched patient-level cohort.
- Investigate cross-omics relationships.
- Evaluate molecular and clinical survival models.
- Assess model stability and reproducibility.
- Document limitations and protect patient-level data.

## 3. Molecular Data and Methods

### 3.1 Genomics

Mutation-derived patient-level features were constructed
from genomic data. Three mutation summary features
were retained as candidates for survival modeling.

### 3.2 Epigenomics

DNA methylation data were processed and assessed
for quality. A candidate matrix of 6,597 CpG features
was reconstructed for the matched survival cohort.

### 3.3 Transcriptomics

Tumor gene expression provided 60,660 candidate
features for survival modeling. Transcriptomic
reconstruction and differential expression analyses
were documented separately.

### 3.4 Proteomics

RPPA protein abundance data were processed and
evaluated for integration readiness.

The reconstructed survival candidate matrix contained
198 protein features.

### 3.5 Multi-Omics Integration

The complete matched cohort consisted of 73 patients
with data available across all four molecular modalities.

| Modality | Candidate features |
|---|---:|
| Genomics | 3 |
| Epigenomics | 6,597 |
| Transcriptomics | 60,660 |
| Proteomics | 198 |
| Total | 67,458 |

These are candidate features before fold-specific
model preprocessing, not the final predictor count.

## 4. Survival Modeling

Overall survival was selected as the research endpoint.

- Patients: 73
- Observed events: 25
- Censored observations: 48
- Cross-validation: five repetitions of three folds
- Validation folds: 15
- Model configurations: 7

The clinical baseline used age and ordinal tumor stage.

Model-specific imputation, scaling, molecular feature
selection and principal component analysis were fitted
within training subsets.

Regularized Cox proportional hazards models were
evaluated using Harrell's concordance index.

## 5. Results

### 5.1 Survival Model Comparison

| Model | Mean C-index |
|---|---:|
| Clinical | 0.5977 |
| Transcriptomics | 0.5719 |
| Clinical + multi-omics | 0.5714 |
| Proteomics | 0.5488 |
| Integrated multi-omics | 0.5211 |
| Epigenomics | 0.4567 |
| Genomics | 0.4480 |

![Survival model comparison](figures/01_survival_model_comparison.png)

### 5.2 Molecular Variance

The mean variance explained by the first principal
component after fold-specific preprocessing was:

| Modality | Explained variance |
|---|---:|
| Genomics | 85.25% |
| Epigenomics | 17.85% |
| Transcriptomics | 21.00% |
| Proteomics | 19.44% |

![Molecular PCA variance](figures/02_molecular_pca_variance.png)

Explained molecular variance should not be interpreted
as prognostic importance.

### 5.3 Model Stability

Adding integrated molecular features to the clinical
baseline improved discrimination in seven validation
folds and worsened it in eight.

The mean paired C-index difference was -0.0264.

![Paired model stability](figures/03_paired_model_stability.png)

Repeated validation folds are statistically dependent.
These comparisons are descriptive.

## 6. Discussion

The clinical baseline produced the highest mean
C-index among the evaluated model configurations.

Adding integrated molecular features did not improve
mean discrimination under the selected protocol.

This finding does not establish that molecular
information lacks prognostic value. It is specific
to the available cohort, preprocessing strategy,
feature representation and model configurations.

## 7. Limitations

- Small matched cohort and limited observed events.
- High molecular dimensionality relative to cohort size.
- Potential complete-case selection bias.
- Potential upstream preprocessing effects.
- Unverified prospective predictor availability.
- Historical transcriptomic sample identity not fully confirmed.
- Patient-level matching does not establish specimen identity.
- No independent external validation.
- No established clinical utility.

The results are exploratory and are not intended
for clinical decision-making.

## 8. Computational Reproducibility

Four survival analysis scripts were computationally
rerun in a separate working directory using the same prepared inputs
and software environment.

All 16 compared output files were byte-identical.

All three portfolio figures also passed
pixel-level reproducibility checks.

These checks demonstrate computational repeatability
under the evaluated conditions, not independent
clinical validation.

## 9. Data Governance

Patient-level research files are excluded from
the portfolio publication artifacts.

Published portfolio figures and model summaries
contain aggregate results.

Encrypted private backups were created and
checksum verification was performed.

## 10. Conclusion

This project established a computational workflow
covering molecular data preparation, biological
interpretation, multi-omics integration and
exploratory survival machine learning.

The analysis showed that the evaluated integrated
molecular representation did not improve mean
discrimination relative to the clinical baseline.

Larger cohorts, independent validation and alternative
molecular representations are appropriate directions
for subsequent research.

## 11. Supporting Project Documentation

- [Epigenomics report](../month2_epigenomics/reports/month2_final_report.md)
- [Transcriptomics report](../month3_transcriptomics/reports/tcga_brca_final_summary.md)
- [Proteomics report](../04_proteomics/docs/month4_proteomics_final_report.md)
- [Multi-omics integration report](../05_multiomics/docs/month5_final_integration_report.md)
- [Machine learning report](../06_machine_learning/docs/month6_final_machine_learning_report.md)
- [Aggregate results](aggregate_results.json)
- [Figure generation script](scripts/01_generate_figures.py)

---

Research portfolio report. Not peer-reviewed.
