# Month 5 - Final Multi-Omics Integration Report

Project: MI-Agata-MultiOmicsFlow
Cohort: TCGA-BRCA
Date: 2026-12-20

## 1. Data Quality and Harmonisation

73 patients were matched across four molecular modalities.

| Modality | Original features | Retained features |
|---|---:|---:|
| Genomics | 13 | 13 |
| Epigenomics | 500 | 483 |
| Transcriptomics | 60660 | 53824 |
| Proteomics | 191 | 191 |
| Total | 61364 | 54511 |

All four source agreement and patient alignment checks passed.
17 incomplete methylation features and 6836 constant RNA
features were removed. No baseline imputation was applied.

## 2. Multi-Omics Integration

Modality-specific PCA and balanced block integration
were completed using standardised features.

Integrated PCA used 229 input components.
PC1 explained 8.95% and PC2 explained 7.08% of variance.

| Comparison | RV | Holm p-value |
|---|---:|---:|
| Genomics-Epigenomics | 0.2249 | 0.0060 |
| Genomics-RNA | 0.3033 | 0.0092 |
| Genomics-Proteomics | 0.1766 | 0.0980 |
| Epigenomics-RNA | 0.5063 | 0.0012 |
| Epigenomics-Proteomics | 0.3041 | 0.0012 |
| RNA-Proteomics | 0.4817 | 0.0012 |

Five of six RV permutation tests were significant.

Distance stability under alternative preprocessing:

- 80% variance component selection: 0.9762.
- Centering only: 0.7795.
- Alternative methylation median imputation: 0.9999.

## 3. Biological Interpretation

| Analysis | Tests | Significant |
|---|---:|---:|
| RNA-Protein | 135 | 53 |
| Methylation-RNA | 259 | 18 |
| Mutation-expression | 13 | 3 |
| Methylation-Protein | 4 | 0 |

Selected Spearman correlations:

- PGR RNA-protein: 0.8570.
- ESR1 RNA-protein: 0.8295.
- MKRN3 methylation-RNA: -0.8442.
- TSPYL5 methylation-RNA: -0.8115 and -0.7020.

No fully significant three-layer association was identified.
Multiple-testing correction was applied per test family.

## 4. Robustness Assessment

All 53 previously significant RNA-protein associations
and all 18 previously significant methylation-RNA
associations retained their direction after age and
subtype adjustment within the Luminal A/B subset.

All three significant mutation-expression associations
retained their direction across leave-one-out evaluations.

| Gene | Modality | Rank-biserial effect | LOO minimum | LOO maximum |
|---|---|---:|---:|---:|
| GATA3 | Protein | 0.6254 | 0.5873 | 0.7460 |
| TP53 | Protein | 0.4217 | 0.3976 | 0.4705 |
| CDH1 | RNA | -0.7015 | -0.9224 | -0.6418 |

Direction retention does not establish statistical
significance after adjustment or patient exclusion.

## 5. Computational Reproducibility

- Scripts replayed: 12/12.
- Tables compared: 27.
- Matching tables: 27.
- Failed tables: 0.
- Status: PASS.

Reproduction used the same source datasets and software
environment in a separate working directory.
It was not independent validation or raw-data reconstruction.

## 6. Scientific Limitations

- Small cohort relative to the number of features.
- Potential selection bias and clinical confounding.
- Imbalanced clinical subtype distributions.
- Permutation tests assume exchangeability.
- Provisional RPPA protein annotations.
- Unverified CpG regulatory locations.
- Historical methylation selection not verified as training-only.
- Exact historical RNA sample identity not established.
- Patient matching does not prove identical physical specimens.
- No independent cohort validation.
- No predictive model was trained.

## 7. Future Validation

Independent cohort validation is required.

Future prediction must use predefined targets,
training-only feature selection, imputation and scaling,
nested validation and independent external testing.

## 8. Conclusion

A reproducible four-modality exploratory integration
of 73 TCGA-BRCA patients was completed.

The findings support hypothesis generation, not
causal inference or validated clinical prediction.

## 9. Final Status

MONTH 5 EXPLORATORY ANALYSIS: COMPLETE

COMPUTATIONAL REPRODUCIBILITY: PASS

PREDICTIVE MODEL READY: NO

INDEPENDENT VALIDATION: NOT PERFORMED
