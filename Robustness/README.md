# Human brain myeloid cell communication analysis
## Robustness checks

[Report](https://rushalz.github.io/Mic_cell_comm_public_release/Robustness/robustness.html) (`robustness.Rmd`).

Inputs are read from `../data/` and results are written to `../data/robustness_results/`.

| Analysis | Description | Used in |
|---|---|---|
| Association refit | Refit of donor-level associations per cohort and combined (n = 840), with and without `log(1 + nuclei)` covariates | Fig 5a, Fig 6d-g, Figs S15, S16, S20, S21; Tables S16-S18, S23 |
| Matched runs | Aggregates the 1,000 nuclei-matched AD vs CT CellChat runs (`../Discovery/cellchat_perm_run.R`) | Fig 4 |
| NMF | NMF rank selection and pattern stability | Figs S9, S10, S12 |
| L-R pairs by participant | L-R pairs detected in per-participant networks across all four cohorts | `Spatial/` (Table S25) |
| Donor-level checks | Donor-level AD tests, NIA-Reagan vs NIA-AA comparison, participant flow | Manuscript text |
| Mic.15 and Mic.16 | Leave-one-cohort-out checks for Mic.15 and Mic.16 associations | Manuscript text |
