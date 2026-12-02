# Validation status

The source code was packaged for GitHub on 2026-12-02. `validation_snapshot.json` preserves the prior local code-development validation record.

## Completed locally

- Python syntax and R parsing checks.
- Dry-run plan and dependency preflight.
- Four integrity test methods, including an R statistical software test on temporary synthetic input.
- Fractional/negative/nonfinite count rejection before any integer conversion.
- Count conservation and sample/state alignment.
- Rejection of modified checkpoint outputs.
- Paired 16-by-12 full-rank design, explicit BH families and full-gene FDR outputs.
- Explicit untested status when a model lacks eligible pairs.
- PDF/SVG/PNG and source-data export on a temporary synthetic fixture.

Synthetic fixtures and their output figures are not experimental data and are not distributed as research results.

## Not yet validated

- A clean installation of the new compatible dependency ranges.
- GitHub-hosted Actions execution; the workflow is configured but has not run until upload.
- Cell Ranger real-data alignment.
- Full corrected real-data QC, Scrublet and de novo clustering.
- Corrected biological-sample differential-expression results.
- Cross-platform numerical equivalence or complete reference/environment locking.

The current local environment lacks Scrublet, igraph, leidenalg and Cell Ranger. This prevents a genuine end-to-end rerun here. Do not describe this code package as a completed correction of the manuscript results.
