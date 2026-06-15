# Data

## Derived (analysis-ready) — included in this repository
- `longitudinal_matrix.csv` — per-allele state matrix across snapshots (V/P/B/C).
- `incident_cohort.csv` — incident VUS cohort with covariates, time, and event.
- `allele_coords.csv` — GRCh38 coordinates (for population-frequency linkage).
- `markov_long.csv` — long table for the multistate Markov model.

## Raw ClinVar data — NOT included (too large for GitHub)
The 15-gene-filtered annual snapshots (`data/vs_YYYY.tsv`) total ~600 MB, and some files
exceed GitHub's 100 MB per-file limit. Regenerate them with:

    bash scripts/01_download_clinvar.sh

Files are downloaded from the NCBI ClinVar archive
(https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/), which is in the public
domain. An exact archived copy may also be deposited on Zenodo (DOI: [Zenodo DOI]).
