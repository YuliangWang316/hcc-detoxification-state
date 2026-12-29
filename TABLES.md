# Aggregate file guide

Every name below is prefixed by `data_` and ends in `.tsv`. Files contain study-level estimates or feature definitions. Blank numeric measurements are encoded as `NA`. Counts are specific to the analysis and must not be added across overlapping series.

| Table | Unit and interpretation |
|---|---|
| `tissue` | 70 genes by assay and population. Tumor minus adjacent log2 fold change. A discovery requires absolute change >1 and BH q <0.05 within the tested genes in each assay and population. Assay SC uses patient hepatocyte pools. |
| `phase_coverage` | Fraction of tumors with abundance at least 1 in each series. The core flag requires at least half of tumors in every series and nonconstant expression. The without4 column excludes all four original OS candidates. |
| `phase_corr` | Partial Spearman correlation at patient level, plus unadjusted correlation. Adjust for age, sex and stage. The additional content comparisons use hepatocyte capture or matched tumor purity. BH by score definition and content adjustment across 30 or 21 tests. |
| `phase_pairs` | Unadjusted correlations among the three phases and two reference scores. Descriptive only. |
| `phase_os` | Stage-stratified overall survival per SD with age and sex, with or without an additional differentiation reference. BH across 36. A false ok flag means at least one proportional hazards diagnostic had P <0.05, maximum variance inflation was at least 5, or fewer than 5 deaths per fitted slope were available. |
| `protein_map` | Protein availability in the two series for each RNA core gene before applying per-person coverage. A missing row value denotes no exact match. |
| `protein_paired` | Cross-assay partial correlations. The base adjustment includes age, sex, tumor content and stage if variable. RNA_given_S3 adds the broad reference. P is a two-sided residual permutation test. q uses 12 comparisons per series. q24 covers both series together. Core and Omit4 are separate analyses. |
| `search` | Cohort by gene. Search P uses the maximum rank statistic. The columns hr and p refer to a **continuous**, per-SD effect. BH uses 70 slots per cohort separately for each scale. Only admissible searches have a search P. |
| `candidates` | Eight discovery estimates for the four nominally concordant genes. Binary high vs low and continuous effects are distinguished. Selected cutpoint comparisons remain exploratory. |
| `external` | Four genes by five series on two scales. HR compares above vs at or below the transferred percentile for binary and a one-SD increase for continuous expression. BH uses 15 (three selected genes) or 20 (all four) tests per scale. Qualification requires the expected direction, PH checks, at least five deaths per slope and q <0.05, plus balance and nominal log-rank support for binary. |
| `replication` | Sensitivity for evidence in at least two of five series. Failed diagnostic or direction checks assign P=1. Both scales use their maximum P per gene and series. Multiply the second smallest by four and cap at one. Holm4 covers the genes for one specification. Holm8 combines both specifications. |
| `external_protein` | Patient-level gene-product Cox models from two sources. Test families include the original five proteins per series, the additional UGT2B15 tests and broader sensitivities. Missing effects cannot support a protein claim. |
| `transcripts` | The 29 transcripts shared by all three high-expression contrasts in both discovery assays. Twenty qualify in both external RNA series after removing overlap with markers and lack of coverage. |
| `coexpression` | Twenty-gene score and single-gene checks in CHCC-HBV and LIRI-JP. G3 is the mean of three standardized enzyme transcripts. Models adjust for six-gene identity and an S3-like reference depleted of shared features, in addition to clinical covariates. BH over 28 slots including two unavailable tests. |
| `coexpression_ci` | Subject bootstrap limits, set perturbations and matched random-background diagnostics. Reference triplet proportions are descriptive. |
| `leave_gene_out` | Remove one transcript at a time from the 20-gene set. Each row identifies a gene, not a person. |
| `cellular` | Three cell datasets, two minimum cell counts, raw and identity-adjusted analyses. BH across 12. Each observation in a fit is a patient-level pseudobulk summary. |
| `differentiation` | Stage-stratified likelihood ratios for adding three separate transcripts. Reference models contain six markers (hep), the broader S3 proxy, or both. BH for the original three models and, separately, the six additional ones. |
| `prediction` | Paired comparisons at 24 months. B uses age, sex, six-gene identity and separate baseline hazards by stage. G3 adds three individual coefficients. Delta is G3 minus B. Calibration here is observed minus predicted. Fixed intervals resample the external patients. Refit intervals also resample the TCGA development set, keeping the selected genes fixed. |
| `metabolite` | Across-patient partial correlations in 18 people, adjusted for identity and optionally grade. BH across 16. The assay feature P62 has a provisional annotation. |
| `regional` | Within-patient results from 52 sectors of 16 people with multiple sectors. BH across eight markers per weighting choice and across both choices combined. |

Unless explicitly stated, intervals are pointwise 95% intervals. Bootstrap and permutation inference answer different questions. A percentile interval can exclude zero even when a residual-permutation test does not reject. Never infer multiplicity-adjusted significance from an interval alone.

## Additional sensitivity tables

`data_phase_differences.tsv` compares correlations computed in the same patients. RNA rows contrast the correlation of each phase with the S3-derived reference. Protein rows use phase I RNA throughout and compare the three protein scores after reference and content adjustment. SE denotes the SD of paired bootstrap differences. Bounds are bootstrap percentiles. P uses a normal approximation, q uses separate correction across 8 RNA and 4 protein tests.

`data_phase_subsets.tsv` holds 5,000 equal-length gene-set draws per scenario. Each draw includes seven genes per phase and fixes all patients. I_above is the fraction of draws where the phase I correlation was higher. The 2.5th and 97.5th percentiles describe changes with panel membership, not patient confidence limits or P values.
