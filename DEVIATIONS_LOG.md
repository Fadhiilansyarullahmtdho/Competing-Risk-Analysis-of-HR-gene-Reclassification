# Deviations Log

| # | Date | Section | Deviation | Rationale | Impact |
|---|------|---------|-----------|-----------|--------|
| D1 | 2026-06-13 | Snapshots | Dec 2014 unavailable (HTTP 404); burn-in = Dec 2015 only | File not retrievable | Minor; addressed by SA1 |
| D2 | 2026-06-13 | Linking key | AlleleID instead of VariationID (absent 2015–2017) | Key not present early | None on inference |
| D3 | 2026-06-13 | Modules | Descriptive + CIF + H2 run pre-registration as pipeline validation | Pipeline development | Those modules exploratory/retrospective |
| D4 | 2026-06-14 | Model 1 (§5.2) | Submitter count modeled as log1p(nsub) linear instead of restricted cubic spline | Empirical nsub distribution near-degenerate (median 1) → spline collinear, non-finite estimates | Negligible; submitter effect still captured monotonically |
| D5 | 2026-06-14 | Model 1 (§5.2, H3) | expert_panel dropped from the regression; reported descriptively (tableS13) | Quasi-complete separation: ~0 reclassification events among expert-panel (3-star) VUS forces HR to 0 with [0,0] CI | H3 expert-panel claim assessed descriptively, not by HR; finding (expert-panel VUS rarely reclassify) reported in text |

Add new rows for any departure discovered during analysis (e.g. Model 1 SE method,
Markov convergence reductions, expert-panel operationalization, external-data substitutions).
