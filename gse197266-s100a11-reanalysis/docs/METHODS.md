# Implemented analysis

This document describes code behavior, not a claim that the corrected biological analysis has been completed.

## Raw UMI generation

Download mapped SRA/ENA paired-end FASTQs and validate their complete-file MD5s. The alignment runner requires configured read roles, a documented GRCm38 reference and Cell Ranger 5.0.1. It records the executable version, commands, read lengths and reference FASTA/GTF hashes. Exact original reference release details have not been recovered.

## Quality control and doublets

Default thresholds are at least 300 detected genes, at least 500 UMIs and less than 20% mitochondrial UMI. Optional upper thresholds are configurable. Metrics are recalculated on real UMI counts. Sample-wise Scrublet uses expected rate 0.06, seed 123, minimum counts 2, minimum cells 3, variability percentile 85 and 30 PCs. Failed automatic threshold estimation stops the stage. Predicted doublets are removed by default; the configured alternative retains calls as annotations.

## Clustering and annotation

Normalize to 10,000 counts per cell, apply log1p and perform sample-aware HVG selection with Scanpy `flavor='seurat'`. Mitochondrial genes remain in the complete matrix but are excluded from HVGs. This is neither Seurat-v3 VST nor batch correction. Do not regress UMI or mitochondrial percentage.

Kidney analysis uses 3,000 HVGs, scaling capped at 10, PCA with 50 components, 30 neighbors and 40 PCs, UMAP minimum distance 0.3/spread 1, Leiden resolution 0.6 and seed 123. PT analysis filters genes expressed in fewer than three PT cells, uses 2,500 HVGs, 35 PCs for neighbors, and Leiden resolutions 0.3/0.5/0.7. PT resolution 0.5 is used for target-state selection.

The pipeline exports marker means/detection fractions and UMAPs. PT selection and injury-state selection are marker-supported annotation inputs, not automatic reuse of historical cluster IDs. S100a11 alone must not define the selected state. Raw UMIs remain in the count master and counts layer; AnnData `.raw` in clustered objects holds log-normalized expression.

## Biological-sample pseudobulk

Sum original UMIs for each sample separately in the selected target state and remaining PT cells. Check that the two sums equal the all-PT sum. Default eligibility is at least 20 cells per population per sample and two eligible pairs per model.

The paired edgeR design contains biological-sample fixed effects plus model-specific target-state coefficients. It blocks the two cell-state measurements from each sample. Sixteen libraries from eight samples do not constitute sixteen independent biological samples. Dispersion estimation shares information across genes and target models.

Low-expression filtering uses `filterByExpr` with minimum count 10 and minimum total count 15, followed by TMM normalization, robust dispersion estimation, robust quasi-likelihood fitting and two-sided QL F-tests. Equal-weight model averages, heterogeneity and leave-one-model-out results are exported where estimable. The separate all-PT condition model compares each injury group with Control. It can reflect cell-state composition changes and is not an injury effect within the target state.

Unavailable model comparisons or a filtered target gene receive explicit untested statuses and missing P values. Two BH families are reported separately: target-gene model contrasts within an analysis panel, and all retained genes within each contrast. Missing model tests remain part of the originally requested target-family size. Exact sign tests summarize sample-level directions as a complementary check.

## Interpretation

Two samples per model limit inference. The heterogeneous OtherPT comparator does not establish exclusivity against every PT subtype. Same-data gene/state selection is not independent validation. A nonsignificant heterogeneity test does not establish equivalent effect sizes. These analyses do not establish causal effects.
