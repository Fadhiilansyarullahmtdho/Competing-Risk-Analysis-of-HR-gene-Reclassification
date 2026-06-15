# Competing Risk Analysis of HR-gene Reclassification

A population-scale, longitudinal analysis of the reclassification of variants of uncertain
significance (VUS) across 15 homologous-recombination repair (HRR) genes, based on dated
ClinVar archival releases (December 2015–December 2025). Reclassification is modelled as a
competing-risks process and complemented by a continuous-time multistate Markov model, a
hierarchical (random-gene-intercept) model, trend models for conflicting interpretations,
and a PARP-inhibitor actionability analysis.

**Preregistration (OSF):** https://osf.io/7e4jw/

---

## Repository structure

```
.
├── scripts/                 # Pipeline 01–07 (Bash, Python, R)
├── data/                    # Analysis-ready derived tables (*.csv); raw TSVs not included
│   └── README.md            # How to obtain the raw ClinVar data
├── outputs/
│   ├── main/                # Main tables and figures (manuscript)
│   ├── supplementary/       # Supplementary tables and figures
│   └── figures_formal/      # Publication figures (PDF/EPS/PNG)
├── external/                # User-supplied external data (convergent validity)
├── requirements.txt         # Python dependencies
├── install_packages.R       # R dependencies
├── DEVIATIONS_LOG.md         # Deviations from the registered protocol
├── CITATION.cff             # Citation metadata
└── LICENSE                  # MIT (code)
```

---

## Requirements

- **Python ≥ 3.10** — install dependencies with `pip install -r requirements.txt`
- **R ≥ 4.2** — install dependencies with `Rscript install_packages.R`
- Internet access to `ftp.ncbi.nlm.nih.gov` (data download); the convergent-validity
  checks additionally use `api.mavedb.org` and `gnomad.broadinstitute.org`.

---

## Data

- Analysis-ready derived tables are included under `data/*.csv`
  (`longitudinal_matrix.csv`, `incident_cohort.csv`, `allele_coords.csv`, `markov_long.csv`).
- **Raw ClinVar snapshots are not stored in this repository** (~600 MB; some files exceed
  GitHub's 100 MB per-file limit). Regenerate them with
  `bash scripts/01_download_clinvar.sh`; see `data/README.md`. ClinVar data are in the
  public domain (NCBI).

---

## Running the pipeline (in order)

| Step | Script | Produces |
|---|---|---|
| 1 | `scripts/01_download_clinvar.sh` | Annual 15-gene-filtered snapshots (`data/vs_*.tsv`) |
| 2 | `scripts/02_build_dataset.py` | Longitudinal matrix, incident cohort, coordinates, Markov table |
| 3 | `scripts/03_analysis.py` | Table 1, cumulative incidence and H2 contrast (bootstrap), Model 1, Model 4, actionability, alluvial transitions, sensitivity analyses SA1–SA5/SA7 |
| 4 | `scripts/04_markov_hierarchical.R` | Gray's test, multistate Markov (Model 3), hierarchical model (Model 2), SA6 |
| 5 | `scripts/05_convergent_validity.py` | Convergent validity (Findlay saturation genome editing; gnomAD) |
| 6 | `scripts/06_figures_formal.R` | Publication figures in `outputs/figures_formal/` |
| 7 | `scripts/07_figure1_cohort_flow.py` | Figure 1 (cohort flow) |

Optional quarterly snapshots (for SA7): `scripts/01b_download_quarterly.sh` then
`scripts/02b_build_quarterly.py`.

```bash
pip install -r requirements.txt
Rscript install_packages.R
bash    scripts/01_download_clinvar.sh
python3 scripts/02_build_dataset.py
python3 scripts/03_analysis.py
Rscript scripts/04_markov_hierarchical.R
python3 scripts/05_convergent_validity.py
Rscript scripts/06_figures_formal.R
python3 scripts/07_figure1_cohort_flow.py
```

---

## Reproducibility

- A fixed random seed (`20260614`) is used throughout all stochastic steps.
- Deviations from the registered protocol are documented in `DEVIATIONS_LOG.md`.

## Citation

See `CITATION.cff`. If you use this code or data, please cite the associated work.

## License

The code is released under the **MIT License** (see `LICENSE`). ClinVar data are in the
public domain (NCBI).

## Author

**Fadhiil Ansyarullah Murtadho** — Faculty of Medicine, Hasanuddin University, Makassar, Indonesia
