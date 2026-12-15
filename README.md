# Human brain myeloid cell communication analysis

> This repository includes code and reports. Exploratory analysis, intermediate processing files, and controlled-access data are too large for this repository and are read from a local `data/` folder (see below).

<p align="center">
<img src="brain_puzzle.png" width="600">
</p>

**Figure**: Piecing together the myeloid cellular communication puzzle in the dorsolateral prefrontal cortex. Figure created by Loren Santos with BioRender.

:point_down: Choose a folder to see the analysis and results.

| Folder | Description |
|---|---|
| [Discovery](Discovery/) | CellChat on the Discovery dataset (all nuclei, AD, CT, AD vs CT), permutation tests, per-participant networks, and AD-trait associations |
| [Replication](Replication/) | Per-participant networks and trait associations in CUIMC2, MIT, AMP-AD Diversity, and the four datasets combined (n = 840) |
| [Robustness](Robustness/) | Association refit with nuclei-count adjustment, matched permutation runs, NMF stability checks, and donor-level checks |
| [MultiNicheNet](MultiNicheNet/) | Donor-level pseudobulk DE and NicheNet ligand-activity support for trait-associated interactions |
| [Spatial](Spatial/) | Visium L-R co-localization (ROSMAP and Miyoshi et al.), GeoMx plaque-associated microglia, NICHES contrasts, and evidence overlap |
| [Cross_pathology](Cross_pathology/) | Ligands, receptors, and microglial state programs across neurological diseases (Chhatbar et al. myeloid atlas) |

Every report and script runs from its own analysis folder, including scripts kept in a `scripts/` subfolder.
```bash
cd Discovery && Rscript -e 'rmarkdown::render("cellchat_discovery_allcells.Rmd")'
cd MultiNicheNet && Rscript scripts/04_key_pairs.R ad
```

## Data

Place controlled-access and intermediate files under `data/` at the repository root:

```
data/
├── snrna_discovery/myeloid_seurat.Rdata          # Discovery myeloid nuclei (Seurat), states in meta.data$state
├── snrna_replication/                            # Replication myeloid Seurat objects ({cuimc2,mit,diversity}_microglia.rds)
├── microglia_integrated_4cohorts.rds             # Microglia of the four datasets combined (Replication/merge_mic_datasets.R)
├── discovery_participants.txt                    # Discovery projids excluded from replication cohorts
├── phenotypes/
│   ├── snrna_phenotypes.Rdata                    # Phenotypes of snRNA-seq participants
│   └── rosmap_basic_phenotypes.rds               # Full ROSMAP basic phenotypes
├── nichenet_v2/                                  # NicheNet v2 human networks (MultiNicheNet/scripts/01_get_nichenet_networks.R)
├── cellchat_by_donor/
│   ├── discovery/                                # Discovery per-participant CellChat outputs
│   └── replication/cellchat_by_donor_*filt/      # CUIMC2, MIT, and Diversity per-participant outputs
├── discovery_results/                            # Discovery CellChat objects, permutations, and associations
├── replication_results/                          # Replication association results
├── robustness_results/                           # Robustness refit, matched runs, and NMF outputs
├── multinichenet_results/                        # MultiNicheNet outputs
└── avey2025_supp_tables/                         # Supplementary Table 7 of Avey et al. 2025 (NICHES contrasts)
```

Public spatial and cross-pathology inputs go in `Spatial/work/` and `Cross_pathology/work/` (see each folder's README).

Transcriptomic data: Discovery CUIMC1 (Synapse `syn31512863`), CUIMC2 (`syn71711894`), AMP-AD Diversity (`syn52339332`), and MIT (`syn52293417`). Phenotype data can be requested at the [RADC Resource Sharing Hub](https://www.radc.rush.edu) or the [AD Knowledge Portal](https://adknowledgeportal.synapse.org).

## Software

R 4.4 (`CellChat`, `Seurat`, `NMF`, `ComplexHeatmap`, `lme4`/`lmerTest`, `edgeR`/`limma`, `multinichenetr`/`nichenetr`, `data.table`, `tidyverse`, `patchwork`, `ggplot2`, `Matrix`, `jsonlite`, `openxlsx`).

> Please cite: Santos et al. "Altered microglial communication in brains with Alzheimer's Disease pathology". [bioRxiv, 2026](https://www.biorxiv.org/content/10.64898/2026.08.13.744723v1).
