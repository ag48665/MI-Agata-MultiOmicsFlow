


# Month 4 – Proteomics Final Report

## MI-Agata-MultiOmicsFlow

**Module:** 04 – Proteomics\
**Project:** MI-Agata-MultiOmicsFlow\
**Author:** Agata\
**Date:** 19 December 2026\
**Status:** Proteomics workflow completed – integration readiness established\
**Analysis type:** Exploratory computational proteomics\
**Dataset:** TCGA breast cancer RPPA and synthetic validation data\

---

## 1. Executive Summary

Month 4 focused on the development, implementation,
validation and documentation of a reproducible proteomics
analysis workflow within the MI-Agata-MultiOmicsFlow project.

The proteomics module extends the existing multi-omics
framework through the processing and exploratory analysis
of reverse phase protein array (RPPA) measurements.

The workflow covers:

- Dataset selection and preparation.
- Sample identifier harmonisation.
- Analysis group assignment.
- Protein identifier mapping.
- Quality control and normalisation.
- Principal component analysis.
- Differential proteomics.
- Multiple testing correction.
- Biological interpretation.
- Exploratory gene ranking.
- Descriptive pathway analysis.
- Synthetic dataset validation.
- Patient-level integration readiness.

The original real dataset contained 198 protein features
and 876 samples.

Following quality control, the analytical dataset contained
191 protein features and 836 samples representing
836 unique patients.

All 191 retained protein features were matched to
protein annotations.

Biological interpretation generated 150 ranked genes,
including 141 candidates for future directional
cross-omics comparison.

No statistically significant representative protein
features were identified in the real dataset following
multiple testing correction.

The absence of statistically significant findings was
retained as a valid analytical result.

The completed workflow establishes a structured foundation
for future multi-omics integration without making
unsupported biological or clinical claims.

---

## 2. Scientific Objectives

The primary objective of Month 4 was to develop a
reproducible computational proteomics workflow suitable
for exploratory cancer research and subsequent
multi-omics integration.

Specific objectives included:

1. Preparing structured proteomics datasets.
2. Harmonising sample and patient identifiers.
3. Establishing quality control procedures.
4. Evaluating global proteomic variation.
5. Performing differential protein analysis.
6. Controlling multiple testing.
7. Mapping protein features to gene symbols.
8. Preserving protein-specific biological information.
9. Exploring pathway-associated directional patterns.
10. Preparing patient-level integration resources.
11. Validating computational behaviour using synthetic data.
12. Documenting scientific and methodological limitations.

The project was designed as an exploratory research
workflow rather than a clinical diagnostic system.

---

## 3. Dataset Description

### 3.1 Real Proteomics Dataset

The real dataset consists of breast cancer RPPA
measurements associated with TCGA patient identifiers.

RPPA provides targeted measurements of selected proteins
and protein modifications.

Unlike untargeted mass spectrometry, RPPA does not
represent comprehensive proteome-wide coverage.

The prepared dataset contained:

| Metric | Value |
|---|---:|
| Original protein features | 198 |
| Original samples | 876 |
| Protein annotation columns | 11 |
| Sample metadata columns | 14 |

Protein annotations include information such as:

- Protein identifiers.
- Gene symbols.
- Antibody names.
- Protein types.
- Phosphorylation sites.
- Protein accessions.
- Assay information.
- Cohort information.

Sample metadata include patient identifiers, sample
identifiers, matching keys and sample characteristics.

### 3.2 Synthetic Dataset

A separate synthetic proteomics dataset was generated
to evaluate computational behaviour under controlled
conditions.

Synthetic data support technical validation without
being interpreted as biological evidence.

Real and synthetic datasets remain separated throughout
the workflow.

Synthetic data are excluded from biological
multi-omics integration.

---

## 4. Proteomics Pipeline Architecture

The proteomics workflow is organised into modular
processing and analytical stages.

```text
Raw RPPA data
      |
      v
Dataset preparation
      |
      v
Sample and group harmonisation
      |
      v
Quality control and normalisation
      |
      v
Protein identifier mapping
      |
      v
Principal component analysis
      |
      v
Differential proteomics
      |
      v
Biological interpretation
      |
      v
Descriptive pathway analysis
      |
      v
Integration readiness
      |
      v
Future multi-omics integration
```

Synthetic data generation and validation provide
a parallel technical testing framework.

The modular architecture separates individual analytical
responsibilities and supports reproducibility,
maintenance and future extension.

### 4.1 Script Inventory

| Script | Responsibility |
|---|---|
| 33 | Proteomics data preparation |
| 33b | Analysis group assignment |
| 34 | Quality control and normalisation |
| 35 | Protein identifier mapping |
| 36 | Synthetic proteomics generation |
| 37 | Synthetic proteomics validation |
| 38 | Principal component analysis |
| 39 | Differential proteomics |
| 40 | Biological interpretation |
| 41 | Descriptive pathway analysis |
| 42 | Integration readiness |

The module contains 11 numbered processing and
analysis scripts.

---

## 5. Week 1 – Dataset Selection and Preparation

Week 1 established the data foundation for the
proteomics module.

The preparation stage focused on:

- Dataset selection.
- Structured data organisation.
- Protein feature identification.
- Sample identifier extraction.
- Patient identifier harmonisation.
- Metadata preparation.
- Analysis group assignment.
- Protein annotation preparation.

The prepared proteomics matrix contained 198 protein
features and 876 sample columns.

An additional identifier column was retained in the
CSV representation.

### 5.1 Prepared Data Resources

The preparation workflow produced:

- `proteomics_prepared_matrix.csv`
- `protein_sample_metadata.csv`
- `protein_annotation.csv`

These resources provide the input foundation for
subsequent proteomics analysis.

### 5.2 Scientific Importance

Reliable sample identification and metadata preparation
are essential for preventing incorrect sample alignment
and inappropriate biological comparisons.

Patient identifiers and matching keys were preserved
to support future cross-omics matching.

Detailed documentation is available in the Week 1 report.

---

## 6. Week 2 – Quality Control and PCA

Week 2 focused on evaluating data quality and
exploring global proteomic variation.

### 6.1 Quality Control

The quality control stage established the analytical
proteomics dataset.

| Metric | Before QC | After QC |
|---|---:|---:|
| Protein features | 198 | 191 |
| Samples | 876 | 836 |

A total of seven protein features and 40 samples
were not retained in the final QC dataset.

The retained proportions were:

- Protein features: approximately 96.46%.
- Samples: approximately 95.43%.

The final real QC dataset contained 129 missing
measurements.

Missing measurements were not replaced during the
integration-readiness stage.

### 6.2 Principal Component Analysis

Principal component analysis was implemented to explore
major patterns of variation within the proteomics data.

PCA provides an unsupervised representation of
high-dimensional molecular measurements.

The analysis supports exploratory assessment of:

- Global sample variation.
- Potential sample grouping.
- Sample heterogeneity.
- Major components of molecular variation.
- Potential technical or biological structure.

PCA visualisations and summary files were generated
for real and synthetic datasets.

PCA results are exploratory and do not independently
establish statistically significant biological differences.

Detailed PCA results and preprocessing procedures
are documented in the Week 2 report.

---

## 7. Week 3 – Differential Proteomics

Week 3 established the differential proteomics
analysis framework.

The analysis compares protein measurements between
the predefined analytical groups.

The workflow includes:

- Sample and metadata alignment.
- Analysis group validation.
- Feature-level statistical comparisons.
- Directional effect estimation.
- Test statistic calculation.
- P-value calculation.
- Benjamini-Hochberg multiple testing correction.
- Protein feature ranking.
- Statistical result visualisation.

### 7.1 Multiple Testing Correction

Multiple testing correction is necessary because
individual statistical comparisons are performed
across multiple protein features.

The Benjamini-Hochberg procedure was implemented
to control the false discovery rate.

Adjusted results were retained alongside the
original statistical measurements.

### 7.2 Real Dataset Results

The real dataset did not yield statistically
significant representative protein features
following multiple testing correction.

This result was preserved without modifying the
analysis criteria to obtain artificial significance.

The absence of statistically significant findings
does not establish the absence of biological effects.

Possible contributing factors include:

- Biological heterogeneity.
- Limited targeted protein coverage.
- Small molecular effect sizes.
- Statistical variability.
- Group composition.
- Unmeasured confounding factors.

These possibilities require further investigation.

### 7.3 Generated Differential Outputs

The differential analysis produced resources
including:

- Differential results tables.
- Significant protein tables.
- Ranked protein feature tables.
- Volcano plots.
- P-value histograms.
- Analysis summary files.

Detailed results are documented in the Week 3 report.

---

## 8. Week 4 – Biological Interpretation

Week 4 extended differential proteomics results
through structured biological interpretation.

Script 40 performs protein annotation integration,
feature ranking and exploratory protein-to-gene
interpretation.

### 8.1 Protein Annotation Matching

All 191 retained real protein features were matched
to protein annotations.

| Metric | Value |
|---|---:|
| QC protein features | 191 |
| Matched protein annotations | 191 |
| Annotation matching rate | 100% |
| Ranked genes | 150 |
| Genes with multiple features | 25 |
| Genes with direction conflicts | 9 |
| Directional comparison candidates | 141 |

### 8.2 Protein-to-Gene Mapping

Multiple protein measurements may correspond to
the same gene symbol.

These measurements may represent different protein
forms, antibodies or phosphorylation states.

Protein-specific information was preserved rather
than treating all measurements associated with a
gene as biologically interchangeable.

Representative feature selection was used to
construct exploratory gene-level rankings.

### 8.3 Directional Conflicts

Nine genes contained conflicting directional
information across associated protein features.

These genes were excluded from the real directional
comparison candidate set.

The remaining 141 genes provide a structured
resource for future exploratory comparison.

Representative feature FDR values must not be
interpreted as independently calculated gene-level
FDR values.

---

## 9. Pathway Analysis

Script 41 implements descriptive pathway-associated
analysis using manually selected gene sets.

The analysis evaluates:

- Defined gene set size.
- Measured gene coverage.
- Directionally eligible genes.
- Positive ranking scores.
- Negative ranking scores.
- Mean directional ranking scores.
- Directional patterns.

### 9.1 Real Dataset Pathway Results

| Gene set | Defined genes | Measured genes | Coverage (%) | Mean ranking score |
|---|---:|---:|---:|---:|
| PI3K_AKT_mTOR | 17 | 12 | 70.59 | 0.953576 |
| Cell_cycle | 15 | 10 | 66.67 | -0.885841 |
| ERBB_receptor_signalling | 10 | 6 | 60.00 | -0.420898 |
| DNA_damage_response | 12 | 7 | 58.33 | -0.306823 |
| Apoptosis | 14 | 8 | 57.14 | 0.635517 |
| MAPK_signalling | 15 | 8 | 53.33 | 0.493065 |
| Metabolic_stress | 11 | 5 | 45.45 | 0.052326 |
| EMT_and_adhesion | 13 | 5 | 38.46 | -0.871200 |

All eight real gene sets exhibited mixed directional
patterns.

The observed mean ranking scores are descriptive
summaries rather than formal enrichment statistics.

### 9.2 Minimum Directional Gene Threshold

The pathway analysis requires at least three eligible
genes to calculate a mean directional ranking score.

The threshold is implemented as:

`MIN_DIRECTIONAL_GENES = 3`

This project-specific safeguard prevents calculation
of mean directional scores for very small eligible
gene sets.

It is not a statistical significance threshold.

### 9.3 Interpretation Boundaries

The manually selected gene sets are not official
Reactome or KEGG pathway definitions.

No formal pathway enrichment analysis was performed.

No pathway significance was established.

No confirmed pathway activation or inhibition
was inferred.

---

## 10. Synthetic Dataset Validation

Synthetic datasets were used to evaluate the
technical behaviour of the proteomics workflow.

The synthetic QC dataset contained:

| Metric | Value |
|---|---:|
| Protein features | 20 |
| Samples | 59 |
| Unique patients | 59 |
| Matched protein annotations | 20 |
| Missing measurements | 33 |
| Ranked genes | 20 |
| Genes with multiple features | 0 |
| Genes with direction conflicts | 0 |
| Genes with significant representative features | 3 |

### 10.1 Synthetic Pathway Controls

| Control | Measured genes | Positive scores | Negative scores | Mean score |
|---|---:|---:|---:|---:|
| Mixed | 4 | 2 | 2 | 0.649199 |
| Negative | 2 | 0 | 2 | NaN |
| Null | 5 | 2 | 3 | -0.197425 |
| Positive | 3 | 3 | 0 | 3.431272 |

All four synthetic control gene sets achieved
100% measured gene coverage.

The positive control demonstrated recovery of
positive directional scores.

The negative control demonstrated negative directional
agreement but did not satisfy the minimum requirement
of three eligible genes.

Its mean ranking score was therefore reported as NaN.

This behaviour is consistent with the implemented
methodological safeguard.

### 10.2 Validation Outcome

The synthetic pathway validation returned a
successful validation status.

Synthetic validation supports technical confidence
in the implemented analytical procedures.

It does not establish biological validity,
clinical utility or generalisation to independent
patient cohorts.

---

## 11. Multi-Omics Integration Readiness

Script 42 prepares proteomics resources for future
cross-omics analysis.

The integration-readiness workflow evaluates:

- Patient identifier consistency.
- Sample identifier uniqueness.
- Matching key consistency.
- Multiple samples per patient.
- Analysis group conflicts.
- Protein annotation coverage.
- Patient-level matrix structure.
- Directional comparison eligibility.

### 11.1 Real Dataset Integration Readiness

| Metric | Value |
|---|---:|
| QC protein features | 191 |
| QC samples | 836 |
| Unique patients | 836 |
| Patients with multiple samples | 0 |
| Patients with group conflicts | 0 |
| Patients with matching key conflicts | 0 |
| Patients with matching key collisions | 0 |
| Patient matrix columns | 836 |
| Cross-omics matching candidates | 836 |
| Matched protein annotations | 191 |
| Missing measurements | 129 |
| Ranked genes | 150 |
| Directional comparison candidates | 141 |

The real proteomics dataset contains one retained
sample per patient.

No patient-level aggregation was required or performed.

The 836 patient identifiers represent potential
cross-omics matching candidates.

They do not represent confirmed overlap with other
omics datasets.

### 11.2 Integration Safeguards

The following operations were not performed:

- Cross-omics data integration.
- Cross-omics overlap validation.
- Patient-level measurement aggregation.
- Gene abundance aggregation.
- Missing value imputation during integration readiness.
- Clinical biomarker validation.

Synthetic data remain excluded from biological
integration.

---

## 12. Key Quantitative Results

### 12.1 Real Dataset Summary

| Metric | Result |
|---|---:|
| Original samples | 876 |
| QC samples | 836 |
| Sample retention | 95.43% |
| Original protein features | 198 |
| QC protein features | 191 |
| Feature retention | 96.46% |
| Unique QC patients | 836 |
| Matched protein annotations | 191 |
| Annotation matching | 100% |
| Missing QC measurements | 129 |
| Ranked genes | 150 |
| Genes with multiple features | 25 |
| Genes with direction conflicts | 9 |
| Directional comparison candidates | 141 |
| Significant representative features | 0 |
| Descriptive pathway gene sets | 8 |
| Potential patient matching candidates | 836 |

### 12.2 Synthetic Dataset Summary

| Metric | Result |
|---|---:|
| QC samples | 59 |
| Unique patients | 59 |
| QC protein features | 20 |
| Matched annotations | 20 |
| Ranked genes | 20 |
| Missing measurements | 33 |
| Significant representative features | 3 |
| Synthetic pathway controls | 4 |
| Synthetic pathway validation | Passed |
| Biological integration candidates | 0 |

---

## 13. Software Engineering and Reproducibility

The proteomics module was developed using a
structured computational research approach.

### 13.1 Programming Environment

The workflow uses Python and supporting scientific
computing libraries.

Available project dependencies include:

- pandas.
- NumPy.
- Matplotlib.
- scikit-learn.
- joblib.
- tabulate.

Development and execution were performed within
GitHub Codespaces using a VS Code environment.

### 13.2 Engineering Principles

The implementation follows principles including:

- Modular script architecture.
- Structured input and output directories.
- Explicit dataset modes.
- Separation of real and synthetic data.
- Input validation.
- Identifier consistency checks.
- Reusable computational functions.
- Structured summary generation.
- Scientific documentation.
- Repository version control.

### 13.3 Quality Assurance

Technical checks include:

- Required input file validation.
- Duplicate identifier detection.
- Matrix and metadata consistency checks.
- Numeric measurement validation.
- Infinite value detection.
- Analysis group validation.
- Protein annotation matching.
- Synthetic pathway validation.
- Patient matching key consistency checks.

These procedures improve transparency and reduce
the risk of silent computational errors.

---

## 14. Generated Outputs

The proteomics workflow generated 93 files across
six analytical output categories.

| Output category | File count |
|---|---:|
| Quality control | 10 |
| Principal component analysis | 16 |
| Differential proteomics | 16 |
| Biological interpretation | 14 |
| Pathway analysis | 23 |
| Integration readiness | 14 |
| Total | 93 |

These counts reflect the output directory inspection
performed on 19 December 2026.

Generated resources include:

- CSV data tables.
- JSON analysis summaries.
- PNG visualisations.
- PDF visualisations.
- Ranked protein and gene resources.
- Patient-level integration resources.

The generated file count describes the local
analytical outputs and does not imply that every
output is tracked by Git.

### 14.1 Documentation

The documentation directory contains reports
covering:

- Week 1 – Dataset selection and preparation.
- Week 2 – Quality control and PCA.
- Week 3 – Differential proteomics.
- Week 4 – Biological interpretation, pathway
  analysis and integration readiness.
- Month 4 – Proteomics final report.

---

## 15. Scientific and Methodological Limitations

The proteomics results must be interpreted within
the limitations of the implemented methodology.

### 15.1 Dataset Limitations

- Targeted RPPA protein coverage.
- Incomplete representation of the human proteome.
- Potential cohort-specific characteristics.
- Biological and technical heterogeneity.
- Missing protein measurements.
- Potential unmeasured confounding factors.

### 15.2 Statistical Limitations

- No statistically significant representative
  protein features in the real dataset.
- Exploratory feature and gene rankings.
- Representative feature FDR is not gene-level FDR.
- No independent external cohort validation.
- No demonstrated clinical predictive performance.

### 15.3 Biological Interpretation Limitations

- Multiple protein features may map to one gene.
- Total and phosphorylated proteins may represent
  different biological processes.
- Directional conflicts require cautious interpretation.
- Representative feature selection does not establish
  gene-level abundance.

### 15.4 Pathway Analysis Limitations

- Manually selected gene sets.
- Limited measured gene coverage.
- Overlapping gene set membership.
- No formal pathway enrichment statistics.
- No pathway-level significance testing.
- No confirmed pathway activation or inhibition.

### 15.5 Integration Limitations

- Cross-omics overlap remains unvalidated.
- Patient matching candidates are not confirmed matches.
- No integrated molecular model has been constructed.
- Synthetic datasets cannot provide biological evidence.

The workflow does not support causal, diagnostic,
prognostic or clinical biomarker claims.

---

## 16. Skills and Competencies Developed

Month 4 provided practical experience in
computational proteomics and bioinformatics
software development.

### 16.1 Bioinformatics

- Cancer proteomics data preparation.
- RPPA data interpretation.
- Molecular identifier harmonisation.
- Protein annotation management.
- Protein-to-gene mapping.
- Exploratory pathway-associated analysis.
- Multi-omics integration preparation.

### 16.2 Statistical Analysis

- Quality control.
- Missing data assessment.
- Principal component analysis.
- Differential molecular analysis.
- Multiple testing correction.
- False discovery rate interpretation.
- Directional effect assessment.
- Synthetic control validation.

### 16.3 Scientific Programming

- Python programming.
- DataFrame manipulation.
- Numerical computation.
- Data visualisation.
- Modular workflow development.
- Input validation.
- Exception handling.
- Structured output generation.

### 16.4 Research Engineering

- Reproducible computational workflows.
- Git and GitHub version control.
- Cloud development environments.
- Scientific documentation.
- Technical quality assurance.
- Separation of exploratory findings from
  validated scientific conclusions.

---

## 17. Future Development

The completed proteomics module provides a
foundation for subsequent multi-omics research.

Future development may include:

1. Cross-omics patient identifier matching.
2. Validation of shared patient populations.
3. Cross-omics gene identifier harmonisation.
4. Evaluation of cohort and comparison compatibility.
5. Transcriptomic and proteomic directional comparison.
6. Epigenomic and proteomic relationship exploration.
7. Assessment of genomic and protein-level associations.
8. Formal pathway enrichment using appropriate
   reference gene sets and measured backgrounds.
9. Sensitivity analysis.
10. Independent cohort validation.
11. Integrated molecular visualisation.
12. Development of exploratory multi-omics models.

Future integration must preserve the distinction
between patient-level measurements, protein features,
gene-level summaries and molecular modifications.

Any predictive or clinical modelling would require
additional validation and appropriate study design.

---

## 18. Final Conclusion

Month 4 established a structured computational
proteomics workflow within the MI-Agata-MultiOmicsFlow
project.

The module covers dataset preparation, quality control,
principal component analysis, differential proteomics,
biological interpretation, descriptive pathway analysis
and integration readiness.

The real analytical dataset contains 191 protein
features and 836 unique patients.

All retained protein features were matched to
protein annotations.

The biological interpretation stage generated
150 ranked genes and 141 directional comparison
candidates.

Eight manually defined pathway-associated gene sets
were evaluated descriptively.

Synthetic pathway validation was completed successfully.

A total of 93 analytical output files were identified
across six output categories.

The absence of statistically significant representative
protein features in the real dataset was retained
as a valid scientific result.

No formal pathway enrichment, confirmed pathway
activation, clinical biomarker validation or
cross-omics integration was claimed.

The completed module provides a reproducible and
scientifically cautious foundation for future
multi-omics research.

---

**Month 4 analytical status:** Completed

**Synthetic pathway validation:** Passed

**Biological interpretation:** Exploratory

**Integration readiness:** Established

**Cross-omics integration:** Not yet performed

**Next milestone:** Repository finalisation and
cross-omics integration planning.

---

*MI-Agata-MultiOmicsFlow – Month 4 Proteomics Module*
