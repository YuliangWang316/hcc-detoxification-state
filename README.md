# Detoxification gene expression in hepatocellular carcinoma

This repository tests how much of a tumor's detoxification expression profile tracks hepatocyte differentiation, whether the RNA signal is detectable in matched proteins, and how those associations compare with evidence on overall survival.

**Release 1.0.0** contains analysis functions, plotting code and cohort-level results. All examples run offline. It contains no individual observations or clinical prediction tool.

## Reproduce the aggregate checks

Run from the repository root with R 4.3 or later. The first two commands use only packages distributed with R.

```sh
Rscript --vanilla verify.R
Rscript --vanilla plot.R diagnostic_plots
Rscript --vanilla test_kernels.R
```

The checks independently derive the common panel, tissue contrasts, multiple-testing adjustments, hazard ratios and confidence limits, survival replication tests and prediction differences from summary statistics. The plotting script creates five PDF files in a **new** directory. The function tests use simulated values solely to test software. They require the recommended R package `survival`. If `survminer` and `exactRankTests` are installed, they also exercise the cutpoint routine.

## How to read the analyses

- **Tissue contrast.** Tumor and adjacent liver were compared within assay. All 70 candidate genes have rows in each cohort and stratum. Eligibility precedes the effect-size and false-discovery thresholds.
- **Differentiation.** The cross-cohort analysis uses 58 genes meeting a common expression threshold, divided into phases I, II and III. It compares the three scores with six hepatocyte markers, a disjoint 225-gene differentiation reference and local histology where available. The 58 genes were selected for assay coverage without using outcome. The analysis was developed after the original gene-level screen.
- **Paired protein.** The CHCC-HBV and Jiang series contribute separate within-patient RNA and protein measurements. Their phase scores use the same RNA definitions and protein coverage rules. The remaining association after conditioning on the broad RNA reference is a correlation between assays. No enzyme activity or chemical clearance was measured.
- **Prognosis.** Optimized splits and continuous expression are separate analyses. Candidate-level results retain UGT2B15 alongside CYP2C8, CYP3A5 and FMO4. The four-marker external family, the three-marker subset and the post hoc partial-conjunction tests answer different questions.
- **Anatomical context.** Coexpression, matched-sector measurements and clinical model transport have separate denominators. Multiple sectors from one person stay together. P62 is a tentative feature annotation.

These retrospective analyses do not support decisions for individual patients. Read the estimates with their uncertainty, assay coverage and diagnostic flags. The additional tests were exploratory.

## Files and reproducibility

[Data dictionary](TABLES.md) lists every aggregate input and correction family. [Input contracts](INPUTS.md) describe private inputs and the optional analyses. [Sources](SOURCES.md) gives access routes and study references.

| File | Purpose |
|---|---|
| `verify.R` and `plot.R` | Verify reported aggregates and draw statistical plots |
| `run_paired.R` | Orchestrate the phase and protein analyses in an authorized data environment |
| `phase_models.R` and `matched_proteins.R` | Score panels, resample participants, permute residuals and estimate Cox models |
| `survival_screen.R` and `performance.R` | Evaluate gene-level cutpoints, nested models and performance under resampling |
| `coexpression.R` and `cellular.py` | Test the fixed transcript set in bulk tissue and patient-level cellular summaries |
| `regional.py` | Evaluate within-person co-occurrence using matched sectors |
| `paired_contrasts.R` | Compare correlations in the same patients and perturb the number of genes per score |
| `test_kernels.R` | Run synthetic smoke tests for the R functions |

The release starts from processed assays or aggregate results. It does not include private harmonization keys, raw-read processing, the complete paper, journal artwork, third-party gene-set files, or the full set of exploratory analyses. Exact numerical reproduction of a patient-level fit requires authorized data, matching feature definitions, equivalent cohort ordering and the appropriate software versions.

## License and citation

The original software is distributed under the [MIT License](LICENSE). Data providers retain their own terms. This license grants no right to retrieve or redistribute controlled data, third-party databases or proprietary signatures. Please cite the software version and the original studies used in your analysis. Repository [YuliangWang316/hcc-detoxification-state](https://github.com/YuliangWang316/hcc-detoxification-state).
