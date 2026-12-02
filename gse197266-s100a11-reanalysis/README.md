# GSE197266 S100a11 single-cell reanalysis

[中文说明](README.zh-CN.md) · [Installation](docs/INSTALLATION.md) · [Methods](docs/METHODS.md) · [Data provenance](docs/DATA_PROVENANCE.md) · [Validation](docs/VALIDATION.md)

A configurable workflow from public FASTQ files to genuine UMI counts, kidney/proximal-tubule clustering and biological-sample pseudobulk analysis of **S100a11** across CP, FA, IRI and SO injury models.

**Status:** implementation with local synthetic software checks. Real-data FASTQ alignment and the corrected end-to-end biological analysis have **not** been completed. This repository does not contain corrected biological results or evidence that S100a11 is significantly enriched in every model. GitHub Actions is configured; a hosted CI run has not yet occurred.

## Workflow

```text
Verified GEO/SRA/ENA sample map
  → FASTQ download + MD5 validation
  → Cell Ranger UMI quantification
  → raw-count QC
  → sample-wise Scrublet and doublet handling
  → kidney clustering and lineage-marker inspection
  → reviewed PT selection and PT reclustering
  → reviewed injury-state annotation
  → sample × state raw-count aggregation
  → paired edgeR and separate all-PT injury/control contrasts
  → source tables, PDF/SVG/PNG figures and an HTML report
```

PT and injury-state identities require marker-supported annotation. Historical numeric cluster labels are not reused automatically.

## Input-data correction

The submitted GEO `RNA_data.txt.gz` matrices contain fractional normalized expression. A historical analysis converted those values to integers; the resulting objects are **not raw UMIs** and must not be used for count-based pseudobulk inference. The corrected workflow accepts Cell Ranger feature-barcode H5 outputs and records source fingerprints. Integer values alone do not establish raw-count provenance. See [the source audit](metadata/source_matrix_value_audit.json).

## Quick start

Use Python 3.12; run Cell Ranger under Linux/WSL/HPC. Install Python and R dependencies as described in [Installation](docs/INSTALLATION.md).

```bash
python -m pip install -r requirements.txt
Rscript scripts/install_r_dependencies.R
python run_analysis.py --stage preflight
python run_analysis.py --stage plan
```

Edit `config.json` with the actual GRCm38 reference path and provenance, Cell Ranger/Rscript paths and reviewed FASTQ read roles. The exact original FASTA/GTF reference release has not been established. The alignment runner targets GEO-recorded Cell Ranger **5.0.1**, which must be installed separately.

Start the configured workflow:

```bash
python run_analysis.py --config config.json --stage all --execute
```

Without `--execute`, commands only display the plan. FASTQ download is approximately **291.5 GB compressed**, excluding references and analysis outputs. There are no FASTQs or large expression matrices in this repository.

## Staged execution

```bash
python run_analysis.py --stage download --execute
python run_analysis.py --stage align --execute
python run_analysis.py --stage upstream --execute
# Inspect kidney markers/UMAP; set annotation.pt_kidney_clusters in config.json.
python run_analysis.py --stage pt --execute
# Inspect PT markers/UMAP; set annotation.injury_pt_clusters in config.json.
python run_analysis.py --stage statistics --execute
```

With existing genuine Cell Ranger outputs, set `cellranger_root` and start at `upstream`. Relative configuration paths are resolved against the configuration file's directory. Changed input fingerprints or completed-stage parameters require a new output directory. Cell calling follows the Cell Ranger **filtered** matrix.

## Statistical outputs

- Within-sample target-state versus other-PT contrasts, blocking by biological sample and estimating model-specific effects.
- Separate all-PT injury-versus-control contrasts.
- Model eligibility, equal-weight average effects, heterogeneity and leave-one-model-out analyses.
- Exact directional sign tests and per-sample expression/source tables.
- Both target-gene model-family BH-adjusted P values and within-contrast genome-wide FDRs, with distinct labels.
- Explicit untested statuses when sample support is insufficient or the target gene is filtered.

Default support: at least 20 cells per state per sample and two eligible sample pairs per injury model. Variance estimation shares information across genes and target models. The small biological sample size remains a limitation; same-data marker/state selection is not independent validation.

## Repository layout

```text
run_analysis.py              unified command-line entry point
config.json                 editable configuration with safe empty annotations
config.example.json         original example configuration
code/                       single-cell, pseudobulk, edgeR and plotting modules
metadata/                   public accession/download maps and source audit
tests/                      synthetic software checks and static checks
scripts/                    R dependency installer and test runner
docs/                       methods, provenance, installation and release status
.github/workflows/          CI for static and synthetic checks; no FASTQ download
```

Generated files belong under ignored `work/` and `downloads/` directories. Output includes raw UMI objects, QC/marker tables, pseudobulk counts, full-gene statistics, source data, figures, run fingerprints and a report. See [Methods](docs/METHODS.md).

## Tests

```bash
python scripts/run_checks.py
```

The runner uses `Rscript` when available, or the `GSE197266_TEST_RSCRIPT` environment variable. Without Rscript, the R-dependent test is explicitly skipped; it is not reported as passed. Temporary synthetic fixtures are software checks, never biological results.

## Citation and licensing

See [CITATION.md](CITATION.md) for data/method citations and [LICENSING.md](LICENSING.md) for the current license status. No software license has been selected by the repository owner; no author names, repository URL or DOI have been invented.
