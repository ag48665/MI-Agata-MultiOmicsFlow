# Month 6 - Survival Machine Learning

## 1. Research Objective

To assess whether integrated molecular features improve
overall survival risk discrimination beyond age and
pathological tumor stage in a selected TCGA-BRCA cohort.

## 2. Cohort and Endpoint

- Patients: 73
- Observed deaths: 25
- Censored observations: 48
- Endpoint: overall survival in months
- Median observed time: 41.62 months

Median observed time is not median survival.
The complete multi-omics cohort is not representative
of the full genomics cohort.

## 3. Molecular Inputs

| Modality | Candidate features | Missing values |
|---|---:|---:|
| Genomics | 3 | 0 |
| Epigenomics | 6597 | 1141 |
| Transcriptomics | 60660 | 0 |
| Proteomics | 198 | 511 |
| Total | 67458 | 1652 |

Genomic features were limited to three mutation aggregates.
Historically selected mutation indicators were excluded.
Methylation and protein candidates were reconstructed
before additional feature selection.
RNA inputs used tumor-sample log2(TPM + 1) values.

## 4. Modeling and Validation

- Ridge Cox proportional hazards regression
- Fixed regularization alpha = 1.0
- Breslow handling of tied event times
- Repeated event-stratified three-fold cross-validation
- Five repetitions, random seed 42
- Identical validation splits for all models
- Primary metric: Harrell concordance index
- No hyperparameter optimization

Median imputation, missingness and variance filtering,
feature selection, scaling and PCA were fitted using
the training subset of each validation fold.

One PCA component was retained per molecular modality.
A second PCA combined standardized modality scores
into one integrated component.

## 5. Model Comparison

| Model | Mean C-index | Minimum | Maximum |
|---|---:|---:|---:|
| Clinical | 0.5977 | 0.3476 | 0.7500 |
| Genomics | 0.4480 | 0.3690 | 0.5909 |
| Epigenomics | 0.4567 | 0.3103 | 0.5641 |
| Transcriptomics | 0.5719 | 0.4182 | 0.8000 |
| Proteomics | 0.5488 | 0.1467 | 0.7143 |
| Integrated multi-omics | 0.5211 | 0.2800 | 0.7701 |
| Clinical + multi-omics | 0.5714 | 0.3867 | 0.7976 |

Seven model specifications were evaluated across
15 validation folds, comprising 105 model fits.

## 6. Primary Comparison and Stability

- Clinical C-index: 0.5977
- Clinical + multi-omics C-index: 0.5714
- Mean paired difference: -0.0264
- Median paired difference: -0.0192
- Improved folds: 7/15
- Worsened folds: 8/15
- Improved repetitions: 2/5

The specified molecular integration method did not
improve mean discrimination over the clinical baseline.
This does not establish absence of prognostic value
in molecular data.

Repeated cross-validation folds are dependent;
these comparisons are descriptive.

## 7. Preprocessing Audit

| Modality | Min selected | Max selected | Mean PC1 variance |
|---|---:|---:|---:|
| epigenomics | 500 | 500 | 17.85% |
| genomics | 3 | 3 | 85.25% |
| proteomics | 191 | 191 | 19.44% |
| transcriptomics | 500 | 500 | 21.00% |

## 8. Computational Reproducibility

- Replayed scripts: 4/4
- Matching files: 16/16
- Byte-identical files: 16/16
- Original results preserved
- Input: prepared clinical and molecular matrices

This was a same-environment computational replay,
not independent validation or raw-to-result reproduction.

## 9. Limitations

- Small cohort and limited number of survival events.
- Complete-case cohort selection and follow-up differences.
- Unverified predictor availability at the intended prediction time.
- Possible upstream preprocessing and selection bias.
- Patient alignment does not establish identical specimens.
- Ordinal stage treated as a simplified numeric predictor.
- Fixed regularization and substantial PCA compression.
- Proportional hazards assumption not independently assessed.
- No calibration analysis or clinical utility assessment.
- No independent external validation.

## 10. Software Environment

- Python: 3.12.3
- NumPy: 2.5.5
- Pandas: 3.1.2
- SciPy: 1.18.1
- Scikit-learn: 1.9.1
- Scikit-survival: 0.28.0

## 11. Final Conclusion

An exploratory survival modeling workflow was
implemented and computationally reproduced.
The prespecified integrated molecular score did not
improve mean C-index over the clinical baseline.
Further research requires larger cohorts, verification
of predictor timing and independent validation.

The results are not suitable for clinical deployment.

## 12. Final Status

EXPLORATORY MACHINE LEARNING: COMPLETE

COMPUTATIONAL REPRODUCIBILITY: PASS

INDEPENDENT VALIDATION: NOT PERFORMED

CLINICAL DEPLOYMENT READY: NO
