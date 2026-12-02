# Data provenance

The primary study is [GSE197266](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197266), linked to BioProject PRJNA799138. Public GEO/ENA metadata were retrieved on 2026-12-02.

`metadata/samples_runs.csv` records the 12 biological-sample labels and their GSM, SRX and SRR mappings. Control ENA aliases are D1/D2, while historical merged-matrix prefixes were con1/con2. Mappings were joined by accessions rather than guessed from alias strings. Two annotated samples per condition are used; independent original animal-record tracing has not been repeated.

`metadata/download_manifest.csv` contains URLs, byte sizes and checksums. The workflow selects its 24 FASTQ rows. Two supplementary-expression rows are retained for audit only and are not used as raw counts by the corrected pipeline.

## Historical input correction

The submitted `RNA_data.txt.gz` matrices contain fractional expression, and GEO processing records describe LogNormalize. The historical conversion used an integer cast, which truncated these values rather than recovering UMIs.

In an audit of the first 500 gene rows in each supplementary matrix, all examined nonzero values were fractional: 2,677,787 values in the AKI file and 326,285 in the Control file. A sampled comparison with the historical stored object matched the floor of the original values. See `metadata/source_matrix_value_audit.json` and `docs/historical_input_correction.txt`.

Historical edgeR/DESeq2 count-inference outputs from those objects are not included here and must not be used as genuine-UMI evidence. Reproducing the same invalid input is not validation of its suitability. The correction does not establish that a biological association is false; it establishes that the previous count-model evidence requires replacement.

## Accepted corrected inputs

The ingestion stage accepts Cell Ranger `filtered_feature_bc_matrix.h5` files with companion metrics and web summary outputs. It checks integer/nonnegative values, feature-set consistency and sample/barcode identity, then records source H5 hashes. Count provenance remains a documented chain of records: an integer-valued matrix or H5 structure alone cannot mathematically prove its laboratory origin.

Using the filtered matrix adopts Cell Ranger cell calls. This workflow does not start downstream QC from every uncalled droplet. All samples must use a consistent reference feature set. Annotated doublets are removed by default, with an explicit annotation-only option for a separately configured sensitivity analysis.

No public reads, reference genomes or large matrix objects are redistributed in this repository. Source data remain with their original providers. Code licensing and third-party data terms are separate; see `LICENSING.md`.
