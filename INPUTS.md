# Reanalysis with authorized inputs

The public checks use only summary files. For participant-level work, keep private data in a restricted folder **outside** the checked-out repository. Use a separate, previously unused output directory. The scripts do not contact data providers.

## Matrices

Run `Rscript --vanilla run_paired.R PRIVATE_INPUT NEW_OUTPUT`. Use tab-separated text with a single header, dot decimals, unique column names and `NA` for missing values. Each file starts with a unique string `id` used only for matching. Treat identifiers as strings with a nonnumeric prefix. Order clinical rows as in the analytical cohort to repeat random shuffles. A row is one person. Use one eligible tumor per person after resolving replicate aliquots. Never add adjacent specimens to survival models.

For each of `Resection`, `TCGA`, `CHCC_HBV` and `LIRI_JP`, provide matching `<name>_clinical.tsv` and `<name>_RNA.tsv`. Tumor RNA is a matrix of log2(1 + abundance) with gene symbols as columns. Use counts per million after summing hepatocyte counts per patient for the resection series. Use transcripts per million for bulk cohorts. Do not feed raw counts, pre-standardized values or scores into the RNA matrix. Include all observed panel symbols, the six marker genes and the 225 reference genes. Absent features must not be filled from another patient or tissue.

- `t` is overall survival time in months, `e` is 1 for death and 0 for censoring. Convert TCGA days by dividing by 30.4375. The resection source uses the reverse status convention. Check `event = 1 - source status` once for that cohort only.
- `age` in years, `male` coded 1/0 and `advanced` coded 1 for stage III or IV and 0 for stage I or II. Do not recode an unknown stage as early. Use the complete data for these fields and the endpoint. The analysis sets have 69, 345, 157 and 202 people, respectively. The smaller resection analysis requires at least 50 tumor hepatocytes and a capture fraction of at least 0.01.
- `morph` increases toward better differentiation. Use 1 to 5 for Low, Low-Moderate, Moderate, Moderate-High and High in the resection source, and 1 to 4 for G4, G3, G2 and G1 in TCGA. Leave it absent in the other cohorts. Incomplete morphology affects the histology comparison only.
- `content` is the tumor hepatocyte capture fraction for the resection cohort, H&E purity for CHCC-HBV and PCAWG purity for LIRI-JP. Omit this column for TCGA in this design. Seven Japanese cases lack matched purity. None of these quantities is a direct measure of absolute hepatocyte abundance.
- `S3.txt` contains the 225 common, nonconstant gene symbols in the Hoshida S3-derived reference. Obtain the original 266-member set from MSigDB under its terms. Remove the entire 70-gene panel and ALB, ASGR1, TAT, ARG1, CPS1 and APOB, leaving 248 symbols. Retain jointly measurable, nonconstant entries in TCGA, CHCC-HBV and LIRI-JP. All 225 were also represented in the resection profiles. The score is a proxy for differentiation, not a formal subtype assignment.

## Tumor proteins

`CHCC_HBV_protein.tsv` is the published gene-level matrix in the tumor columns matched to the 157 unambiguous RNA records. Keep original relative abundance units and exact gene names. Supply all measured proteins for the 58 candidate RNA genes.

The optional `Jiang_clinical.tsv`, `Jiang_RNA.tsv` and `Jiang_protein.tsv` run the cross-platform sensitivity analysis. The 35 published tumor transcriptomes include 31 specimens passing the source protein quality check. The 29 with cellularity data enter per-phase eligibility. Use age, sex and tumor cellularity as `age`, `male` and `content`. Set `advanced` to zero in this uniform BCLC A series. The constant field is omitted from the model. Use published log2(1 + FPKM) after summing duplicate symbols before transformation. For protein remove reverse, contaminant and site-only hits, discard nonpositive iBAQ, log2 transform and subtract each sample's median across all remaining features. Collapse exact, single-symbol assignments by median. Missing abundance stays missing.

Each marker must be available in at least 80% of the eligible people. At least three proteins per phase and at least 80% coverage of those proteins per person are required. RNA and protein are standardized within each analysis sample. Results retain the actual per-phase denominators. The version without four OS candidates repeats eligibility.

## Additional functions

`coexpression.R` expects a named list with CHCC_HBV and LIRI_JP. Each element is a list of `X` (tumor RNA matrix) and `v` (aligned clinical frame). Include every available member of the 29-transcript set and the three bile acid genes. Supply the 225 S3-derived genes as the second argument. This analysis removes another four shared transcripts from the reference. The two missing CYP7A1 tests remain in the 28-test adjustment. The routine returns estimable rows.

`survival_screen.R` supplies functions to use within a single endpoint and stratum. Discard ineligible genes and inputs without admissible cutpoints before calling `search_adjust`. Run the balance gate separately. The within-gene search statistic maximizes the standardized log-rank score with a minimum fraction of 0.34. Use the default R generator, seed 20261213 and 199,999 patient permutations in cohort order. Exact reproduction requires the original input order. `transfer` transfers the TCGA lower-group percentile to the external tumor distribution. Do not reselect a threshold against an external survival time. For `additional_information` include the reference scores `hep` and `S3` and separate columns for each marker.

`performance.R` accepts the development frame and a named list of external frames in CHCC_HBV, LIRI_JP order. Include continuous CYP2C8, CYP3A5 and FMO4, the six-gene mean `hep`, and the clinical variables. The function refits both models in development resamples and uses paired external draws. It holds the marker list fixed. Input times are in months.

`python cellular.py PRIVATE_DIRECTORY` expects GSE151530.tsv, GSE149614.tsv and GSE156625.tsv with id, cells, samples and log2(1 + CPM) patient pseudobulk values for markers and the 20 transcripts. Use malignant annotation for the first and tumor hepatocyte annotation for the other two. `python regional.py PRIVATE_MATRIX.tsv` expects code, region, P62, Hepatic_identity, the five gene and three phase columns named in the script. It reproduces the centered analyses restricted to patients with multiple matched regions. Both programs write aggregate tables to standard output.

## Versions used

R 4.3.2 locally and 4.4.3 at the external analysis site. Required R package for Cox modeling is survival. Cutpoint analysis additionally uses survminer and exactRankTests. Python 3.12 with NumPy 2.0, pandas 2.2 and SciPy 1.14 was used for aggregate and regional computations. Small numerical differences may arise across platforms. Monte Carlo P values use an exceedance count plus one divided by the number of permutations plus one.

## Paired comparisons

Source `phase_models.R`, `matched_proteins.R` and `paired_contrasts.R` from the same folder. After running `run_paired.R` with approved inputs, call `delta_phase(k, ob[[k]], ph, s3, seed)` in the same R session. Use the four seeds 20261236 through 20261239 in `labs` order. For protein call `delta_protein(k, clinical, RNA, protein, ph, s3, seed)` with identically ordered clinical rows and numeric patient-by-gene matrices. The seeds are 20261247 for CHCC-HBV and 20261248 for Jiang. Adjust the RNA and protein sets of P values separately with `p.adjust(p, "BH")`. For each cohort run `equal(ob[[k]], ph, s3)` and `equal(ob[[k]], lapply(ph, setdiff, y=os4), s3)`. Preserve gene order from the coverage table. This diagnostic samples gene memberships, with the same patients in every draw.
