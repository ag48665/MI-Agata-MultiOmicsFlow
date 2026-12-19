# Month 4 - Week 2
## Proteomics Quality Control, Normalisation and Principal Component Analysis

### 1. Objectives

The objective of Week 2 was to establish a reproducible proteomics quality control and preprocessing workflow, evaluate global proteomic variation using principal component analysis (PCA), and assess the sensitivity of the results to extreme measurements.

The workflow supports both real and synthetic data modes. Quantitative results presented in this report refer to the real dataset.

### 2. Dataset dimensions

| Parameter | Value |
|---|---:|
| Initial protein features | 198 |
| Retained protein features | 191 |
| Removed protein features | 7 |
| Initial samples | 836 |
| Retained samples | 836 |
| Removed samples | 0 |
| Node-positive samples | 454 |
| Node-negative samples | 382 |

All 836 samples were retained following quality control.

### 3. Quality control and preprocessing

The following quality control parameters were applied:

| Parameter | Value |
|---|---:|
| Feature missingness threshold | 20% |
| Sample missingness threshold | 10% |
| Robust z-score threshold | 3.5 |
| Missing values before QC | 3.432% |
| Missing values after QC filtering | 0.0808% |
| Recorded batches | 1 |

Seven protein features were excluded during quality control.

No additional logarithmic transformation or batch correction was applied. The presence of a single recorded batch does not exclude unrecorded technical variation.

Feature-wise median imputation was applied exclusively to the PCA input matrix. Missing values were retained in the matrix intended for differential protein analysis.

### 4. Extreme measurement assessment

Extreme measurements were identified using a median absolute deviation-based robust z-score approach.

| Parameter | Value |
|---|---:|
| Extreme measurements | 2544 |
| Samples containing extreme measurements | 529 |
| Features with zero MAD | 0 |
| Maximum extreme measurements per sample | 66 |

Extreme measurements were flagged rather than automatically removed.

Exploratory comparisons between the node-positive and node-negative groups produced the following results:

| Statistical measure | Value |
|---|---:|
| Mann-Whitney U | 85546.5 |
| Mann-Whitney p-value | 0.7287 |
| Rank-biserial correlation | -0.0135 |
| Fisher exact odds ratio | 0.9342 |
| Fisher exact p-value | 0.6659 |

These results provide no clear evidence of a difference in overall extreme measurement burden between the two groups. However, they do not establish statistical equivalence or exclude feature-specific effects.

### 5. Principal component analysis

PCA was performed on the quality-controlled matrix containing 836 samples and 191 protein features.

Samples were represented as rows and protein features as columns. Feature-wise standardisation was performed using StandardScaler.

Ten principal components were calculated using the full singular value decomposition solver.

| Component | Explained variance (%) |
|---|---:|
| PC1 | 15.4645 |
| PC2 | 9.3633 |
| PC3 | 6.2288 |
| PC4 | 5.5021 |
| PC5 | 3.7322 |
| PC6 | 3.3123 |
| PC7 | 3.1034 |
| PC8 | 2.2930 |
| PC9 | 2.1978 |
| PC10 | 1.8724 |

The first two principal components explained 24.8277% of the total variance.

The first ten principal components explained 53.0697% of the total variance.

The PCA scatter plot showed substantial overlap between node-positive and node-negative samples.

This observation suggests that lymph node status is not a dominant source of variation in the first two principal components. It does not exclude individual protein associations or more complex multivariate relationships.

### 6. Sensitivity analysis

An exploratory winsorisation-based sensitivity analysis was conducted to assess the influence of extreme measurements on PCA results.

The original quality-controlled matrix remained the primary analysis dataset.

| Measure | Original | Winsorised |
|---|---:|---:|
| PC1 variance (%) | 15.4645 | 15.5997 |
| PC2 variance (%) | 9.3633 | 9.2619 |
| PC1-PC2 cumulative variance (%) | 24.8277 | 24.8615 |
| Top 10 cumulative variance (%) | 53.0697 | 53.6313 |

The cumulative explained variance of the first ten components changed by approximately 0.5616 percentage points.

Additional stability measurements were:

| Stability measure | Value |
|---|---:|
| Mean absolute score correlation | 0.9898 |
| Minimum absolute score correlation | 0.9828 |
| Mean absolute loading cosine | 0.9926 |
| Minimum absolute loading cosine | 0.9847 |
| PC1-PC5 subspace overlap | 99.2838% |
| PC1-PC10 subspace overlap | 99.4210% |
| Components retaining their order | 10/10 |

Changes in centroid distance, relative group separation and silhouette coefficients were small.

The results indicate that the principal component structure was stable under the investigated winsorisation procedure.

This finding supports retaining the original quality-controlled matrix rather than automatically modifying extreme measurements.

### 7. Numerical validation

The PCA outputs were subjected to structural and numerical validation.

Validation included:

- Sample and protein feature dimensions.
- Sample identifier alignment.
- Analysis group consistency.
- Finite numerical values.
- Component ordering.
- Loading orthonormality.
- Centred and uncorrelated PCA scores.
- Explained variance reconstruction.
- Cumulative variance reconstruction.
- Independent PCA reconstruction.
- Score projection agreement.
- Standardisation consistency.

| Validation stage | Checks | Violations |
|---|---:|---:|
| PCA output validation | 36 | 0 |
| Independent numerical reconstruction | 18 | 0 |
| Group separation sensitivity integrity | 9 | 0 |

All 63 checks across these three validation stages passed.

The maximum absolute reconstruction errors were approximately:

| Numerical output | Maximum absolute error |
|---|---:|
| PCA scores | 2.15e-13 |
| PCA loadings | 6.31e-15 |
| Explained variance | 1.60e-14 |
| Cumulative variance | 2.13e-14 |

These differences are consistent with floating-point numerical precision.

### 8. Generated outputs

Quality control outputs:

- proteomics_qc_matrix.csv
- proteomics_pca_matrix.csv
- proteomics_qc_metadata.csv
- outlier_summary.csv
- qc_summary.json

PCA outputs:

- pca_scores.csv
- pca_loadings.csv
- pca_explained_variance.csv
- pca_summary.json
- pca_scatter.png
- pca_scatter.pdf
- pca_scree.png
- pca_scree.pdf

Real and synthetic outputs are stored in separate directories.

Generated output directories are excluded from Git tracking through the project .gitignore configuration.

### 9. Reproducibility

The workflow is implemented in:

- scripts/34_qc_normalise_proteomics.py
- scripts/38_pca_proteomics.py

From the repository root, the real-data workflow can be executed using:

```bash
python 04_proteomics/scripts/34_qc_normalise_proteomics.py --mode real
python 04_proteomics/scripts/38_pca_proteomics.py --mode real
```

The synthetic-data workflow can be executed using:

```bash
python 04_proteomics/scripts/34_qc_normalise_proteomics.py --mode synthetic
python 04_proteomics/scripts/38_pca_proteomics.py --mode synthetic
```

Execution requires the corresponding prepared input datasets.

Recorded software environment:

| Software | Version |
|---|---|
| Python | 3.14.2 |
| pandas | 3.1.2 |
| NumPy | 2.5.5 |
| SciPy | 1.18.1 |
| scikit-learn | 1.10.0 |
| Matplotlib | 3.11.2 |

### 10. Methodological limitations

PCA is an unsupervised exploratory method and is not a formal test of differential protein abundance.

The first two principal components capture only approximately one quarter of the total proteomic variance.

Potential biological and technical confounding factors may contribute to the observed variation.

Median imputation may affect covariance structure, although residual missingness after quality control was low.

The sensitivity analysis evaluates robustness under a specific winsorisation procedure and does not establish robustness under all possible preprocessing strategies.

The exact winsorisation parameters and exploratory validation procedures require additional documentation for full reproducibility.

For future predictive modelling, preprocessing parameters must be estimated within training folds to prevent information leakage.

### 11. Conclusion

Week 2 established a quality-controlled proteomics dataset containing 836 samples and 191 protein features.

The PCA workflow passed structural and numerical validation. Exploratory sensitivity analyses indicated substantial stability of the principal component structure following winsorisation.

The original quality-controlled matrix was retained as the primary dataset.

The results support progression to differential protein analysis between node-positive and node-negative samples, with appropriate statistical testing, multiple-testing correction and consideration of potential confounding factors.