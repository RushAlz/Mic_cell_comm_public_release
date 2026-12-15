# Human brain myeloid cell communication analysis
## Replication

[Overlap](https://rushalz.github.io/Mic_cell_comm_public_release/Replication/rep_cell_comm.html) of participants, pathways, and interactions (`rep_cell_comm.Rmd`).

[Heatmap](https://rushalz.github.io/Mic_cell_comm_public_release/Replication/cellchat_by_donor_downstream_CUIMC2.html) for trait-association analysis in CUIMC2 (`cellchat_by_donor_downstream_CUIMC2.Rmd`).

[Heatmap](https://rushalz.github.io/Mic_cell_comm_public_release/Replication/cellchat_by_donor_downstream_diversity.html) for trait-association analysis in AMP-AD Diversity (`cellchat_by_donor_downstream_diversity.Rmd`).

[Heatmap](https://rushalz.github.io/Mic_cell_comm_public_release/Replication/cellchat_by_donor_downstream_MIT.html) for trait-association analysis in MIT (`cellchat_by_donor_downstream_MIT.Rmd`).

[Heatmap](https://rushalz.github.io/Mic_cell_comm_public_release/Replication/cellchat_by_donor_downstream_COMBINED.html) for trait-association combining Discovery + Replication (n = 840; `cellchat_by_donor_downstream_COMBINED.Rmd`).

[Summary](https://rushalz.github.io/Mic_cell_comm_public_release/Replication/cellchat_by_donor_replication_summary.html) of replication across cohorts (Figure 6 and Supplementary Tables 20-22; `cellchat_by_donor_replication_summary.Rmd`).

Preprocessing and per-donor inference scripts (run from `Replication/`):
- `Filter_replication.R` and `merge_mic_datasets.R`: prepare the replication myeloid Seurat objects.
- `run_cellchat_by_donor.R <cuimc2|mit|diversity>`: infer per-participant CellChat networks for each replication cohort.
