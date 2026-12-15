# Human brain myeloid cell communication analysis
## Spatial co-localization and plaque data (Figure 7, Figure S23, Tables S25-S27)

[Report](https://rushalz.github.io/Mic_cell_comm_public_release/Spatial/spatial.html) (`spatial.Rmd`).

Visium sections from Avey et al. 2025 (77 DLPFC sections, 21 ROSMAP participants) and Miyoshi, Morabito et al. 2024 (GSE233208, 39 donors); GeoMx IBA1+ areas on, next to, and away from amyloid plaques (GSE306381); NICHES spot contrasts from Avey et al. (Supplementary Table 7).

All analyses are implemented in R inside `spatial.Rmd` and the helper scripts in `scripts/` (all run from `Spatial/`):
- `scripts/visium_coloc.R`: Visium 7-spot neighbourhood co-localization, example maps/nulls, and Lopes et al. module co-regulation baseline.
- `scripts/geomx_prep.R`: GeoMx DCC/PKC parsing, depth-matched plaque contrasts, expression-matched nulls, and paired-donor export.
- `scripts/geomx_limma.R`: donor-level paired limma-voom on GeoMx AOIs (`Rscript scripts/geomx_limma.R lenient_clean`).
- `scripts/geomx_stress.R`: AOI-level sensitivity checks for microglial state programs at plaques (`Rscript scripts/geomx_stress.R`).
- `scripts/rds_stream.R`: streams the full-transcriptome counts out of `ST_all_samples.rds` without loading it.
- `scripts/scipy_tests.R`: Wilcoxon, Mann-Whitney and Spearman tests with the defaults of scipy 1.12, used by the original Python code.

The depth-matched GeoMx counts are the published draw, shipped in `geomx_thinned/` (`gse306381_counts_thinned_all_aois.csv.gz` for the plaque contrasts and Figure 7d, `gse306381_counts_thinned_paired_donors.csv.gz` for the thinned limma runs).
The random draws of the nulls (co-localization z and z_ct, module baseline, GeoMx expression-matched nulls) use R's generator with fixed seeds, so these sampled numbers differ slightly from the published run, which used numpy.

### Local inputs (not distributed)

| Path | Content |
|---|---|
| `sections.tsv` | 77 Avey et al. sections (`sample`, `section`) |
| `results/` | `cellsubtypeSignatures.csv.gz` (Tsai/Mathys signatures), `snrna_nuclei_per_state.tsv.gz`, `spot_major_celltypes_published.tsv.gz`, `tsaiSub_plus_micStates.csv.gz` |
| `data/green2024/` | `MOESM5.xlsx` and `degs.csv.gz` (Green et al. 2024 supplementary data) |
| `negative_controls/` | Distributed in this repo: `cellchat_lr_in_panel.csv`, `mic_modules_lopes2025.csv` and `noncognate_pairs.csv` (the 200 non-cognate L-R controls of the published run) |
| `work/` | Avey et al. per-section Visium counts (`sub/`, `sub_mk/`, and `full/*.rds` from `scripts/rds_stream.R`), `ST_all_samples.rds` (Avey et al. Seurat object, uncompressed save() format) and `ST_metadata.csv` (its spot metadata, `barcode` and `section`), `spot_layers.csv.gz`, `barcode_coords.csv`, `full_section_map.csv`, `donor_pheno.tsv` (ROSMAP pathology for the 21 Visium donors, from RADC), `miyoshi2024/` (GSE233208 object, `genes.txt`, `genes_lr.txt`, `adds_patient_data.tsv`), `gse306381/` (GEO DCC, PKC, and series matrix files), `reference/` (`micSplit.csv` for the microglia-enriched gene pool, `micStatesClean.csv`) |
| `../data/avey2025_supp_tables/` | Supplementary Table 7 of Avey et al. 2025 (NICHES contrasts) |
