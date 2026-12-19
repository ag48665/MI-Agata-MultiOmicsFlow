# Month 4 - Week 3

## Differential Proteomics Analysis

**Project:** MI-Agata-MultiOmicsFlow
**Module:** 04_proteomics
**Date:** 19 December 2026
**Analysis:** Node-positive versus node-negative primary tumours

---

## 1. Objectives

The objective of Month 4, Week 3 was to implement and evaluate
a reproducible differential proteomics workflow for comparing
protein abundance between node-positive and node-negative
primary tumour samples.

The main objectives were:

- Verify input data integrity.
- Confirm sample and metadata alignment.
- Implement protein-level statistical testing.
- Apply multiple testing correction.
- Estimate the direction and magnitude of abundance differences.
- Validate the workflow using synthetic data.
- Perform differential analysis using real proteomics data.
- Generate statistical tables and diagnostic visualisations.
- Evaluate potential clinical confounding factors.
- Document scientific findings and analytical limitations.

---

## 2. Workflow Implementation

A dedicated Python script was implemented:

`04_proteomics/scripts/39_differential_proteomics.py`

The script supports two execution modes:

- Real proteomics data.
- Synthetic proteomics data.

Both modes use the same statistical framework while maintaining
separate input and output environments.

The implementation was checked using Python syntax compilation
and command-line argument validation.

Both execution modes completed successfully.

---

## 3. Input Data Integrity

The real proteomics dataset was inspected before statistical
analysis.

| Parameter | Result |
|---|---:|
| Protein features | 191 |
| Samples | 836 |
| Metadata records | 836 |
| Unique patients | 836 |
| Repeated patients | 0 |
| Missing patient identifiers | 0 |
| Missing abundance measurements | 129 |
| Infinite abundance measurements | 0 |
| Recorded batches | 1 |
| Missing batch labels | 0 |

Additional integrity checks confirmed:

- Unique protein identifiers.
- Unique matrix sample identifiers.
- Unique metadata sample identifiers.
- Agreement between matrix and metadata samples.
- One sample per patient.
- No infinite abundance values.

The dataset contained approximately 0.081% missing abundance
measurements.

All samples were classified as primary tumour samples.

---

## 4. Analysis Groups

The real dataset contained two clinical comparison groups.

| Analysis group | Samples | Percentage |
|---|---:|---:|
| Node-negative | 382 | 45.69% |
| Node-positive | 454 | 54.31% |
| Total | 836 | 100% |

The comparison was defined as:

Node-positive minus node-negative.

Positive abundance differences indicate higher mean abundance
in node-positive samples.

Negative abundance differences indicate lower mean abundance
in node-positive samples.

---

## 5. Statistical Methodology

### 5.1 Differential Statistical Testing

Welch's independent two-sample t-test was applied separately
to each protein feature.

Welch's t-test was selected because it does not require equal
population variances between the comparison groups.

A minimum of three available observations per group was
required for statistical testing.

### 5.2 Missing Value Handling

Missing abundance measurements were excluded separately
for each protein.

Available observations were used without additional
imputation during differential statistical testing.

### 5.3 Multiple Testing Correction

The Benjamini-Hochberg procedure was applied to control
the false discovery rate across tested protein features.

The statistical significance threshold was:

FDR < 0.05

### 5.4 Effect Size

The effect measure was calculated as the difference between
mean QC-processed abundance values:

Mean abundance in node-positive samples minus mean abundance
in node-negative samples.

This measure represents an abundance difference on the
processed data scale.

It should not automatically be interpreted as log2 fold change.

### 5.5 Covariate Adjustment

The current analysis was unadjusted.

Clinical covariates were not included in the statistical
testing model.

The results therefore represent marginal associations
between protein abundance and lymph node status.

---

## 6. Synthetic Data Validation

### 6.1 Synthetic Dataset

The synthetic dataset was used to evaluate the ability of
the workflow to recover artificially introduced abundance
differences.

| Parameter | Result |
|---|---:|
| Protein features | 20 |
| Samples | 59 |
| Node-negative samples | 29 |
| Node-positive samples | 30 |
| Missing measurements | 33 |
| Tested protein features | 20 |
| Untested protein features | 0 |

### 6.2 Artificial Biological Effects

Five protein features were assigned artificial group effects.

Three features received a positive abundance shift of +0.8
in node-positive samples.

Two features received a negative abundance shift of -0.6
in node-positive samples.

The remaining features received no deliberately introduced
group-specific abundance shift.

### 6.3 Validation Results

| Protein | Expected effect | Observed difference | FDR |
|---|---:|---:|---:|
| SYNGENE001 | +0.8 | +0.861439 | 0.001064 |
| SYNGENE002 | +0.8 | +0.628436 | 0.033412 |
| SYNGENE003 | +0.8 | +0.781303 | 0.045641 |
| SYNGENE004 | -0.6 | -0.692389 | 0.063000 |
| SYNGENE005 | -0.6 | -0.562541 | 0.157539 |

Three protein features reached statistical significance
after multiple testing correction.

All five artificially modified features demonstrated
the expected direction of abundance difference.

### 6.4 Synthetic Performance

| Metric | Result |
|---|---:|
| True positives | 3 |
| False positives | 0 |
| True negatives | 15 |
| False negatives | 2 |
| Sensitivity | 60% |
| Specificity | 100% |
| Precision | 100% |
| Directional agreement | 100% |

The synthetic experiment demonstrated that the workflow
could recover deliberately introduced abundance differences.

The two negative effects did not reach the predefined
FDR threshold.

These performance estimates describe one synthetic
experiment and should not be interpreted as general
performance guarantees.

---

## 7. Real Proteomics Results

### 7.1 Statistical Summary

| Parameter | Result |
|---|---:|
| Total protein features | 191 |
| Tested protein features | 191 |
| Untested protein features | 0 |
| Total samples | 836 |
| Node-negative samples | 382 |
| Node-positive samples | 454 |
| Missing measurements | 129 |
| Significant protein features | 0 |
| Higher in node-positive | 0 |
| Lower in node-positive | 0 |
| FDR threshold | 0.05 |

No protein feature reached statistical significance after
Benjamini-Hochberg multiple testing correction.

### 7.2 Top-Ranked Protein Features

| Protein feature | Mean difference | P-value | FDR |
|---|---:|---:|---:|
| NDRG1_pT346 | -0.190744 | 0.000497 | 0.094838 |
| INPP4B | +0.248122 | 0.001095 | 0.104556 |
| HER2 | +0.204783 | 0.002308 | 0.146935 |
| EGFR | -0.079830 | 0.003791 | 0.181026 |
| MIG-6 | -0.046807 | 0.005421 | 0.196235 |
| JNK2 | +0.073372 | 0.006164 | 0.196235 |
| Cyclin_E1 | -0.127601 | 0.009197 | 0.236604 |
| YB-1_pS102 | -0.042210 | 0.009910 | 0.236604 |
| S6_pS235_S236 | -0.126821 | 0.011278 | 0.239341 |
| PDK1_pS241 | +0.060346 | 0.018709 | 0.295972 |

These protein features represent exploratory candidates
for further investigation.

None should be described as statistically significant
or as a validated biomarker.

### 7.3 Biological Interpretation

Several top-ranked protein features are associated with
biological processes relevant to cancer research, including:

- Growth factor signalling.
- PI3K-related signalling.
- Cell cycle regulation.
- Cellular stress responses.
- Protein phosphorylation.
- Translational regulation.

However, biological relevance alone does not establish
a statistically supported association with lymph node status.

The current results are hypothesis-generating.

---

## 8. Volcano Plot Visualisation

Volcano plots were generated for both real and synthetic data.

The horizontal axis represents the difference in mean
processed protein abundance.

The vertical axis represents:

-log10(FDR)

The horizontal significance line corresponds to FDR = 0.05.

The vertical reference line represents zero abundance
difference.

### 8.1 Real Data Volcano Plot

The real data volcano plot contained 191 tested features.

All features remained below the statistical significance
threshold.

The plot demonstrated the absence of statistically
significant findings after multiple testing correction.

### 8.2 Synthetic Data Volcano Plot

The synthetic data volcano plot contained 20 tested features.

Three positive-effect features exceeded the significance
threshold.

Seventeen features remained statistically non-significant.

The visualisation was consistent with the synthetic
statistical results.

### 8.3 P-value Histograms

P-value histograms were generated as additional statistical
diagnostic outputs for both execution modes.

These plots support inspection of the distribution of
uncorrected statistical test results.

---

## 9. Clinical Metadata Assessment

Clinical metadata were inspected to identify variables
available for future statistical modelling.

| Clinical variable | Unique values | Missing values |
|---|---:|---:|
| Patient identifier | 836 | 0 |
| Sample identifier | 836 | 0 |
| Matching key | 836 | 0 |
| Cohort | 1 | 0 |
| Assay | 1 | 0 |
| Sample type | 1 | 0 |
| Sample type code | 1 | 0 |
| Batch | 1 | 0 |
| Analysis group | 2 | 0 |
| Overall survival status | 2 | 0 |
| Overall survival months | 667 | 0 |
| Pathological T stage | 11 | 0 |
| Pathological N stage | 13 | 0 |
| Pathological M stage | 4 | 0 |

### 9.1 Pathological T Stage

Pathological T stage describes primary tumour extent.

Differences in T-stage distributions between the comparison
groups may influence the observed protein abundance
associations.

T stage represents a candidate variable for future
covariate-adjusted analysis.

### 9.2 Pathological N Stage

Pathological N stage defines lymph node involvement.

Because lymph node status is used to construct the primary
comparison groups, N stage should not be included as an
independent adjustment variable in this comparison.

### 9.3 Pathological M Stage

Pathological M stage describes distant metastatic status.

The metadata include categories representing unknown
metastatic status, such as MX.

These categories require appropriate handling before
additional statistical modelling.

### 9.4 Batch Information

Only one recorded batch was available.

Between-batch effects could therefore not be estimated
from the current batch variable.

This does not establish the absence of other technical
sources of variation.

### 9.5 Survival Information

Overall survival status and survival duration were available.

These variables may support future survival analysis.

Survival outcomes were not included in the current
differential proteomics model.

### 9.6 Additional Clinical Variables

Age and molecular subtype were not present in the
current QC metadata file.

Their availability should be investigated in the original
clinical data resources before future adjusted analyses.

---

## 10. Generated Outputs

The workflow generated separate output directories.

### Real Data

`04_proteomics/outputs/differential/real/`

### Synthetic Data

`04_proteomics/outputs/differential/synthetic/`

Each directory contains:

- differential_results.csv
- differential_summary.json
- significant_proteins.csv
- top20_proteins.csv
- volcano_plot.png
- volcano_plot.pdf
- pvalue_histogram.png
- pvalue_histogram.pdf

The CSV files contain statistical results and ranked
protein features.

The JSON files contain machine-readable analysis summaries.

PNG files support visual inspection.

PDF files provide scalable graphical outputs.

---

## 11. Output Validation

Generated result files were inspected after execution.

| Output | Real data rows | Synthetic data rows |
|---|---:|---:|
| differential_results.csv | 191 | 20 |
| significant_proteins.csv | 0 | 3 |
| top20_proteins.csv | 20 | 20 |

The reported row counts exclude CSV header lines.

The real significant-protein file contained only its header,
which is consistent with the absence of significant findings.

The synthetic significant-protein file contained three
protein features.

The result counts were consistent with the analysis summaries
and volcano plot classifications.

---

## 12. Reproducibility

The workflow can be executed using the following commands.

Synthetic analysis:

    python 04_proteomics/scripts/39_differential_proteomics.py --mode synthetic

Real analysis:

    python 04_proteomics/scripts/39_differential_proteomics.py --mode real

Syntax validation:

    python -m py_compile 04_proteomics/scripts/39_differential_proteomics.py

Command-line help:

    python 04_proteomics/scripts/39_differential_proteomics.py --help

The workflow maintains separation between real and
synthetic analysis outputs.

Generated output directories are excluded from Git tracking
through the existing project configuration.

---

## 13. Scientific Limitations

The current analysis has several limitations.

1. Statistical comparisons were not adjusted for clinical
   covariates.

2. Molecular subtype and age were unavailable in the
   current QC metadata.

3. Pathological T-stage distributions differed between
   the comparison groups.

4. Unknown metastatic status requires additional handling.

5. Only one recorded batch was available.

6. Missing observations were excluded on a per-protein basis.

7. The synthetic validation represents a single simulation
   rather than a comprehensive statistical benchmarking study.

8. Protein abundance differences do not establish causal
   relationships.

9. No independent external validation cohort was analysed.

10. The absence of significant findings does not establish
    biological equivalence between the comparison groups.

11. Protein and phosphoprotein features require appropriate
    interpretation before gene-level biological integration.

---

## 14. Future Directions

Potential extensions of the proteomics workflow include:

- Covariate-adjusted differential analysis.
- Clinical subgroup analysis.
- Additional synthetic benchmarking experiments.
- Confidence interval estimation.
- Sensitivity analysis.
- Molecular subtype integration.
- Protein interaction network analysis.
- Pathway-level exploratory analysis.
- Integration with transcriptomic data.
- Integration with epigenomic data.
- Survival analysis.
- Independent biological validation.

Future pathway analysis should account for the measured
protein panel and the mapping of protein and phosphoprotein
features to genes.

Exploratory candidates must remain clearly distinguished
from statistically significant discoveries.

---

## 15. Conclusion

Month 4, Week 3 established a functional and reproducible
differential proteomics workflow within the
MI-Agata-MultiOmicsFlow project.

The workflow successfully completed statistical analysis
of both real and synthetic proteomics datasets.

Synthetic validation recovered three statistically
significant artificially introduced effects and demonstrated
correct directional agreement for all five modified features.

The real proteomics analysis evaluated 191 protein features
across 836 primary tumour samples.

No protein feature reached the predefined FDR threshold
of 0.05.

This negative statistical result was retained without
modifying the significance threshold.

The analysis provides an exploratory foundation for future
covariate-adjusted modelling, pathway investigation and
multi-omics integration.

---

**Project:** MI-Agata-MultiOmicsFlow

**Module:** Proteomics

**Milestone:** Month 4 - Week 3

**Analytical status:** Completed

**Repository publication:** Pending final review and commit