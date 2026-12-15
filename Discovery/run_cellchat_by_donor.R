#!/usr/bin/env Rscript
# Per-participant CellChat inference on the Discovery (CUIMC1) myeloid snRNA-seq dataset.
# Run from Discovery/: Rscript run_cellchat_by_donor.R
# Inputs:  ../data/snrna_discovery/myeloid_seurat.Rdata, ../data/phenotypes/snrna_phenotypes.Rdata
# Outputs: ../data/cellchat_by_donor/discovery/

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(tidyverse)
  library(data.table)
})

options(stringsAsFactors = FALSE)

load("../data/snrna_discovery/myeloid_seurat.Rdata")
load("../data/phenotypes/snrna_phenotypes.Rdata")

correct_barcode <- colnames(seurat_obj_437p[["SCT"]])
rownames(seurat_obj_437p@meta.data) <- correct_barcode

pheno_filt <- pheno[, c(
  "projid", "age_bl", "age_death", "msex", "apoe_genotype", "apoe_any4",
  "cogdx", "cogdx_3grp", "cogdx_3gp", "cogng_demog_slope", "cogng_path_slope",
  "tangles_sqrt", "amyloid_sqrt", "gpath", "tdp_cs_6reg",
  "ad_reagan", "ad_dementia_status", "cog_impairment_status"
)]

projids_seurat <- unique(seurat_obj_437p@meta.data$projid)
pheno_437 <- pheno_filt %>% filter(projid %in% projids_seurat)

seurat_obj_437p@meta.data$projid <- as.character(seurat_obj_437p@meta.data$projid)
pheno_437$projid <- as.character(pheno_437$projid)
seurat_obj_437p@meta.data <- seurat_obj_437p@meta.data %>% left_join(pheno_437, by = "projid")
rownames(seurat_obj_437p@meta.data) <- correct_barcode

Idents(seurat_obj_437p) <- "state"

dir2save <- "../data/cellchat_by_donor/discovery"
dir.create(dir2save, showWarnings = FALSE, recursive = TRUE)

for (donor_id in pheno_437$projid) {
  # Donors where CellChat fails (e.g. too few nuclei) are skipped
  tryCatch({
    seurat_donor <- subset(seurat_obj_437p, subset = projid == donor_id)

    cellchat_donor <- createCellChat(object = seurat_donor, group.by = "state", assay = "SCT")
    cellchat_donor@DB <- CellChatDB.human

    cellchat_donor <- subsetData(cellchat_donor)
    cellchat_donor <- identifyOverExpressedGenes(cellchat_donor)
    cellchat_donor <- identifyOverExpressedInteractions(cellchat_donor)
    cellchat_donor <- smoothData(cellchat_donor, adj = PPI.human)

    cellchat_donor <- computeCommunProb(cellchat_donor, type = "truncatedMean", trim = 0.1)
    cellchat_donor <- filterCommunication(cellchat_donor, min.cells = 10)
    cellchat_donor <- computeCommunProbPathway(cellchat_donor)
    cellchat_donor <- aggregateNet(cellchat_donor)

    df.net <- subsetCommunication(cellchat_donor) %>% mutate(projid = donor_id)
    df.netP <- subsetCommunication(cellchat_donor, slot.name = "netP") %>% mutate(projid = donor_id)
    df.weights <- as.data.frame(cellchat_donor@net$weight) %>%
      rownames_to_column(var = "source") %>%
      pivot_longer(-source, names_to = "target", values_to = "weight") %>%
      mutate(projid = donor_id)
    df.count <- as.data.frame(cellchat_donor@net$count) %>%
      rownames_to_column(var = "source") %>%
      pivot_longer(-source, names_to = "target", values_to = "count") %>%
      mutate(projid = donor_id)

    saveRDS(cellchat_donor, file = file.path(dir2save, paste0("cellchat_", donor_id, ".RDS")))
    fwrite(df.net, file = file.path(dir2save, paste0("df_net_LR_", donor_id, ".tsv.gz")), sep = "\t")
    fwrite(df.netP, file = file.path(dir2save, paste0("df_net_pathway_", donor_id, ".tsv.gz")), sep = "\t")
    fwrite(df.weights, file = file.path(dir2save, paste0("df_weights_", donor_id, ".tsv.gz")), sep = "\t")
    fwrite(df.count, file = file.path(dir2save, paste0("df_count_", donor_id, ".tsv.gz")), sep = "\t")
  }, error = function(e) NULL)
}
