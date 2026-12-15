# Human brain myeloid cell communication analysis
## Donor-level support for trait-associated interactions (MultiNicheNet)

[Report](https://rushalz.github.io/Mic_cell_comm_public_release/MultiNicheNet/multinichenet.html) (`multinichenet.Rmd`).

For each sender-receiver pair associated with neuropathology in the combined datasets (Supplementary Table 23), CellChat L-R interactions are evaluated with MultiNicheNet donor-level pseudobulk differential expression (edgeR adjusted for age at death, sex, and education) and NicheNet ligand activity on the receiver.

Run the scripts in order from `MultiNicheNet/` as `Rscript scripts/<script>`. Paths and contrasts are set in `config.yaml`.

| Step | Script | Output (in `../data/multinichenet_results/`) |
|---|---|---|
| 1 | `scripts/01_get_nichenet_networks.R` | `../data/nichenet_v2/*.rds` |
| 2 | `scripts/02_prepare_sce.R` | `sce_microglia.rds`, `state_donor_summary.tsv` |
| 3 | `scripts/03_make_key_cell_pairs.R` | `data/key_cell_pairs.tsv` |
| 4 | `scripts/04_key_pairs.R <mode>`, once per mode (`ad`, `tau`, `tangles`, `tangles_min10`, `amyloid`, `amyloid_grp`, `caa`, `caa_grp`, `hs`, `hs_grp`) | `key_pairs_<mode>/` |
| 5 | `scripts/05_compare_cellchat.R` | `compare_cellchat/` |
| 6 | `scripts/06_ligand_coupling.R` | `coupling/` |
| 7 | `scripts/04_key_pairs.R <mode>_nucadj` for the same 10 modes, then `scripts/07_nuclei_covariate.R` | `key_pairs_<mode>_nucadj/`, `nuclei_covariate/` |

`scripts/lib_pseudobulk.R` provides shared helper functions.

Local inputs in `MultiNicheNet/data/` (not distributed): `key_cell_pairs.tsv` (from step 3), `cellchat_interactions_allcells.tsv` (Supplementary Table 4), and `cellchat_lr_genes.tsv` (CellChatDB L-R gene table).

The report shows Supplementary Figure S22 and Supplementary Table 24.
