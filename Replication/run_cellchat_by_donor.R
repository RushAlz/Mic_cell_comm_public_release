#!/usr/bin/env Rscript
# Per-participant CellChat inference on a replication myeloid snRNA-seq dataset.
# Run from Replication/:
#   Rscript run_cellchat_by_donor.R cuimc2
#   Rscript run_cellchat_by_donor.R mit
#   Rscript run_cellchat_by_donor.R diversity
#
# Inputs:  ../data/snrna_replication/<cohort>_microglia.rds, ../data/discovery_participants.txt
# Outputs: ../data/cellchat_by_donor/replication/<output_subdir>/

args <- commandArgs(trailingOnly = TRUE)
cohorts <- list(
  cuimc2    = list(rds = "cuimc2_microglia.rds",    out = "cellchat_by_donor_cuimc2filt"),
  mit       = list(rds = "mit_microglia.rds",       out = "cellchat_by_donor_MIT2filt"),
  diversity = list(rds = "diversity_microglia.rds", out = "cellchat_by_donor_diversity2filt")
)
if (length(args) < 1 || !(args[1] %in% names(cohorts))) {
  stop("Usage: Rscript run_cellchat_by_donor.R <cuimc2|mit|diversity> [n_threads]")
}
cfg <- cohorts[[args[1]]]
n_threads <- if (length(args) >= 2) as.integer(args[2]) else 8L

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(tidyverse)
  library(data.table)
  library(future)
  library(future.apply)
})

options(stringsAsFactors = FALSE, future.globals.maxSize = +Inf)

ids_to_exclude <- read.table("../data/discovery_participants.txt", header = TRUE)
ids_to_exclude <- sprintf("%08d", ids_to_exclude$projid)

mic_obj <- readr::read_rds(file.path("../data/snrna_replication", cfg$rds))
if (is.numeric(mic_obj@meta.data$projid)) {
  mic_obj@meta.data$projid <- sprintf("%08d", mic_obj@meta.data$projid)
}

# Exclude participants present in the Discovery dataset
cells_to_keep <- rownames(mic_obj@meta.data)[!mic_obj@meta.data$projid %in% ids_to_exclude]
dataset_rep <- subset(mic_obj, cells = cells_to_keep)
Idents(dataset_rep) <- as.character(dataset_rep$predicted.state)

dir2save <- file.path("../data/cellchat_by_donor/replication", cfg$out)
dir.create(dir2save, showWarnings = FALSE, recursive = TRUE)

plan(multicore, workers = n_threads)
projid_list <- unique(dataset_rep@meta.data$projid)

invisible(future_lapply(projid_list, function(donor_id) {
  tryCatch({
    seurat_donor <- subset(dataset_rep, subset = projid == donor_id)

    cellchat_donor <- createCellChat(object = seurat_donor, group.by = "predicted.state", assay = "SCT")
    cellchat_donor@DB <- CellChatDB.human

    cellchat_donor <- subsetData(cellchat_donor)
    cellchat_donor <- identifyOverExpressedGenes(cellchat_donor)
    cellchat_donor <- identifyOverExpressedInteractions(cellchat_donor)
    cellchat_donor <- smoothData(cellchat_donor, adj = PPI.human)

    # Drop states absent in this participant
    levels2drop <- setdiff(levels(cellchat_donor@idents), unique(as.character(cellchat_donor@idents)))
    cellchat_donor@idents <- base::droplevels(cellchat_donor@idents, exclude = levels2drop)

    cellchat_donor <- computeCommunProb(cellchat_donor, type = "truncatedMean", trim = 0.1)
    saveRDS(cellchat_donor, file = file.path(dir2save, paste0("cellchat_", donor_id, "_pre_filt.RDS")))
    cellchat_donor <- aggregateNet(cellchat_donor, thresh = 0.05)
    as.data.frame(cellchat_donor@net$weight) %>%
      rownames_to_column(var = "source") %>%
      pivot_longer(-source, names_to = "target", values_to = "weight") %>%
      mutate(projid = donor_id) %>%
      fwrite(file = file.path(dir2save, paste0("df_weights_pre_filt_", donor_id, ".tsv.gz")), sep = "\t")

    cellchat_donor <- filterCommunication(cellchat_donor, min.cells = 10)
    cellchat_donor <- computeCommunProbPathway(cellchat_donor)
    cellchat_donor <- aggregateNet(cellchat_donor, thresh = 0.05)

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
  NULL
}, future.seed = TRUE))

plan(sequential)
