# Filter data for replication
# Loren dos Santos
# Federal University of Parana
# Curitiba, PR, Brazil
#
# Removes the Discovery participants from the three replication datasets
# (CUIMC2, AMP-AD Diversity and MIT myeloid nuclei, annotated by N. Comandante-Lou,
# https://www.biorxiv.org/content/10.1101/2025.02.24.639868v1) and draws a Venn
# diagram of the participants shared between the four cohorts.
#
# Inputs:  ../data/snrna_discovery/myeloid_seurat.Rdata (Discovery)
#          ../data/snrna_replication/{cuimc2,diversity,mit}_microglia.rds
# Output:  the Venn diagram (plot device); the filtered objects stay in the session.
# Usage:   run from Replication/, e.g. Rscript Filter_replication.R

library(readr)
library(Seurat)
library(ggVennDiagram)
library(ggplot2)

load("../data/snrna_discovery/myeloid_seurat.Rdata")

rep_mic_dir = "../data/snrna_replication/"
################################
# CUIMC2 microglia dataset 
################################
cuimc2_mic <- read_rds(paste0(rep_mic_dir, "cuimc2_microglia.rds"))

################################
# Diversity microglia dataset 
################################
diversity_mic <- read_rds(paste0(rep_mic_dir, "diversity_microglia.rds"))

################################
# MIT microglia dataset 
################################
mit_mic <- read_rds(paste0(rep_mic_dir, "mit_microglia.rds"))

######################################################
# Remove discovery projids from the replication datasets
######################################################
ids_to_exclude <- unique(seurat_obj_437p@meta.data$projid)
cuimc2_microglia    <- subset(cuimc2_mic, subset = !(projid %in% ids_to_exclude))
diversity_microglia <- subset(diversity_mic, subset = !(projid %in% ids_to_exclude))
mit_microglia       <- subset(mit_mic, subset = !(projid %in% ids_to_exclude))

######################################################
# Venn diagram: Discovery vs replication cohorts
######################################################

# projid as character in every cohort, so the sets can be compared
ids_discovery <- as.character(unique(seurat_obj_437p@meta.data$projid))
ids_cuimc2    <- as.character(unique(cuimc2_microglia@meta.data$projid))
ids_diversity <- as.character(unique(diversity_microglia@meta.data$projid))
ids_mit       <- as.character(unique(mit_microglia@meta.data$projid))

lista_doadores <- list(
  Discovery = ids_discovery,
  CUIMC2 = ids_cuimc2,
  Diversity = ids_diversity,
  MIT = ids_mit
)

ggVennDiagram(lista_doadores, label_alpha = 0) +
  scale_fill_gradient(low = "#F4FAFE", high = "#4981BF") + 
  labs(
    title = "Sobreposição de Indivíduos (projid) entre Coortes",
    subtitle = "Comparação entre os dados de descoberta (ROSMAP) e os datasets de replicação",
    fill = "Nº de Indivíduos"
  ) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

