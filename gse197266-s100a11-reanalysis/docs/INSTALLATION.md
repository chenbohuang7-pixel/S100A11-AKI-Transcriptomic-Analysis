# Installation and configuration

Use Python 3.12 and R with edgeR, limma, statmod and jsonlite. Cell Ranger alignment requires Linux, WSL or an HPC environment and a separately installed Cell Ranger executable.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
Rscript scripts/install_r_dependencies.R
python run_analysis.py --stage preflight
```

On Windows, activate the environment with `.venv\Scripts\Activate.ps1`. Native Windows can run the downstream Python/R stages, but the Cell Ranger stage must run in Linux/WSL/HPC.

## Dependency versions

`requirements.txt` uses compatible installation ranges, not a frozen environment. The original observed core-version list is preserved in `original_environment_snapshot.txt`; it is an audit snapshot, not a complete dependency lockfile. No clean installation using the new ranges has been verified locally. A real run records versions in `environment.json`; archive that file together with a resolved `pip freeze`, R session information and the reference provenance.

The CI test environment installs `requirements-test.txt`. It does not install Cell Ranger, download FASTQs or execute Scrublet/clustering. CI uses R to exercise the statistical software on temporary synthetic fixtures.

## Reference and software settings

Edit `config.json`, or copy `config.example.json` to ignored `config.local.json` and pass `--config config.local.json` for all commands.

| Setting | Meaning |
|---|---|
| `alignment.executable` | Cell Ranger executable path |
| `alignment.required_version` | Defaults to GEO-recorded 5.0.1; another version requires explicit CLI review |
| `alignment.transcriptome` | Actual GRCm38 Cell Ranger reference directory |
| `alignment.reference_label` | Actual reference release/source description |
| `alignment.reference_fasta_sha256`, `reference_gtf_sha256` | Optional expected hashes, verified if supplied; actual hashes are computed |
| `alignment.read_roles_checked` | Set true only after examining R1 barcode/UMI and R2 cDNA roles |
| `cellranger_root` | Parent directory containing one Cell Ranger result directory per sample |
| `output_dir` | New output directory; never point at historical invalid objects |
| `rscript` | `Rscript` on PATH or its full executable path |
| `annotation.pt_kidney_clusters` | New kidney-cluster IDs supported as PT by marker inspection |
| `annotation.injury_pt_clusters` | New PT-cluster IDs supported as the injury-associated target state |

Relative paths are resolved against the configuration file directory. Reference and read-role details are not inferred from an example path. The exact original FASTA/GTF/reference release is not established.

## Storage and restart behavior

The FASTQ manifest describes approximately 291.5 GB compressed; reserve additional space for reference files, alignment outputs and analysis objects. Complete FASTQs are validated by ENA MD5 and file size. Interrupted `.part` downloads restart from the beginning; validated complete files are skipped.

Completed analysis stages are skipped only if recorded parameters, inputs and output fingerprints agree. A changed completed-stage parameter or modified output requires a new output directory. A failed, incomplete stage is not automatically relabeled as completed.

## Local checks

```bash
python scripts/run_checks.py
```

For an Rscript outside PATH:

```bash
GSE197266_TEST_RSCRIPT=/path/to/Rscript python scripts/run_checks.py
```

PowerShell:

```powershell
$env:GSE197266_TEST_RSCRIPT = 'C:\path\to\Rscript.exe'
python scripts/run_checks.py
```
