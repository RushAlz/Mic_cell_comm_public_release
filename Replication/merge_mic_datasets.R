# Merge microglia datasets
# Katia Lopes
# Mar 21st, 2026
#
# Merges the myeloid nuclei of the four cohorts (Discovery CUIMC1, CUIMC2,
# AMP-AD Diversity and MIT, without the Discovery participants in the replication
# datasets), integrates them with Harmony by cohort and clusters the result.
#
# Inputs:  ../data/discovery_participants.txt (Discovery participants)
#          ../data/snrna_discovery/myeloid_seurat.Rdata
#          ../data/snrna_replication/{diversity,mit,cuimc2}_microglia.rds
# Output:  ../data/microglia_integrated_4cohorts.rds
# Usage:   run from Replication/, e.g. Rscript merge_mic_datasets.R

library(CellChat)
library(Seurat)
library(tidyverse)
options(stringsAsFactors = FALSE)

rep_mic_dir = "../data/snrna_replication/" 
work_dir = "../data/"

# Get the IDs from the Discovery dataset 
ids_to_exclude <- read.table(paste0(work_dir, "discovery_participants.txt"), header = T)
ids_to_exclude$projid <- sprintf("%08d", ids_to_exclude$projid) # Add leading zeros
ids_to_exclude <- ids_to_exclude$projid

################################
# AMP-AD Diversity 
################################
diversity_mic <- readr::read_rds(paste0(rep_mic_dir, "diversity_microglia.rds"))
if (is.numeric(diversity_mic@meta.data$projid)){
  diversity_mic@meta.data$projid = sprintf("%08d", diversity_mic@meta.data$projid) # Add leading zeros  
}

# Keep only participants that are not in the Discovery dataset
cells_to_keep <- rownames(diversity_mic@meta.data)[!diversity_mic@meta.data$projid %in% ids_to_exclude]
diversity <- subset(diversity_mic, cells = cells_to_keep)
Idents(diversity) <- "predicted.state"
Idents(diversity) <- as.character(Idents(diversity))

################################
# MIT
################################
mit_mic <- readr::read_rds(paste0(rep_mic_dir, "mit_microglia.rds"))
if (is.numeric(mit_mic@meta.data$projid)){
  mit_mic@meta.data$projid = sprintf("%08d", mit_mic@meta.data$projid) # Add leading zeros  
}

# Keep only participants that are not in the Discovery dataset
cells_to_keep <- rownames(mit_mic@meta.data)[!mit_mic@meta.data$projid %in% ids_to_exclude]
mit <- subset(mit_mic, cells = cells_to_keep)
Idents(mit) <- "predicted.state"
Idents(mit) <- as.character(Idents(mit))

################################
# CUIMC-1 (Discovery)
################################
load("../data/snrna_discovery/myeloid_seurat.Rdata")
cuimc1_mic <- seurat_obj_437p

correct_barcode <- colnames(cuimc1_mic[['SCT']])
rownames(cuimc1_mic@meta.data) <- correct_barcode

Idents(cuimc1_mic) <- "state"
Idents(cuimc1_mic) <- as.character(Idents(cuimc1_mic))

################################
# CUIMC-2  
################################
cuimc2_mic <- readr::read_rds(paste0(rep_mic_dir, "cuimc2_microglia.rds"))
if (is.numeric(cuimc2_mic@meta.data$projid)){
  cuimc2_mic@meta.data$projid = sprintf("%08d", cuimc2_mic@meta.data$projid) # Add leading zeros  
}

# Keep only participants that are not in the Discovery dataset
cells_to_keep <- rownames(cuimc2_mic@meta.data)[!cuimc2_mic@meta.data$projid %in% ids_to_exclude]
cuimc2 <- subset(cuimc2_mic, cells = cells_to_keep)
Idents(cuimc2) <- "predicted.state"
Idents(cuimc2) <- as.character(Idents(cuimc2))

# ============================================================
# STEP 1: Label each filtered object by cohort
# ============================================================
diversity$cohort <- "AMP-AD_Diversity"
mit$cohort       <- "MIT"
cuimc1_mic$cohort  <- "CUIMC1_Discovery"
cuimc2$cohort    <- "CUIMC2"

seurat_list <- list(
  Diversity = diversity,
  MIT       = mit,
  CUIMC1    = cuimc1_mic,
  CUIMC2    = cuimc2
)

# ============================================================
# STEP 2: Normalize and find variable features per object
# ============================================================
seurat_list <- lapply(seurat_list, function(obj) {
  DefaultAssay(obj) <- "SCT"
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  return(obj)
})

# ============================================================
# STEP 3: Merge all 4 objects into one Seurat object
# ============================================================
# Cell names are already harmonized across cohorts, so the objects can be merged directly
merged_mic <- merge(
  x          = seurat_list[["Diversity"]],
  y          = c(seurat_list[["MIT"]], seurat_list[["CUIMC1"]], seurat_list[["CUIMC2"]]),
  merge.data = TRUE
)

# Keep the leading zeros of projid after the merge
if (is.numeric(merged_mic@meta.data$projid)) {
  merged_mic@meta.data$projid <- sprintf("%08d", merged_mic@meta.data$projid)
}

# ============================================================
# STEP 4: Standard preprocessing on merged object
# ============================================================
DefaultAssay(merged_mic) <- "RNA"

merged_mic <- NormalizeData(merged_mic, verbose = FALSE)
merged_mic <- FindVariableFeatures(merged_mic, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
merged_mic <- ScaleData(merged_mic, features = rownames(merged_mic), verbose = FALSE)
merged_mic <- RunPCA(merged_mic, npcs = 30, verbose = FALSE)

# ============================================================
# STEP 5: Harmony batch correction (by cohort)
# ============================================================
# Corrects cohort-level batch effects while keeping the microglia state
# variation across participants
library(harmony)

merged_mic <- RunHarmony(
  object        = merged_mic,
  group.by.vars = "cohort",     # batch = cohort of origin
  reduction     = "pca",
  dims.use      = 1:20,
  assay.use     = "RNA",
  verbose       = TRUE
)

# ============================================================
# STEP 6: Clustering and UMAP using Harmony embedding
# ============================================================
n_dims <- 20

merged_mic <- FindNeighbors(merged_mic, reduction = "harmony", dims = 1:n_dims, verbose = FALSE)
merged_mic <- FindClusters(merged_mic,  resolution = 0.4, verbose = FALSE)
merged_mic <- RunUMAP(merged_mic,       reduction = "harmony", dims = 1:n_dims, verbose = FALSE)

# ============================================================
# STEP 7: Save integrated object
# ============================================================
saveRDS(merged_mic, file = paste0(work_dir, "microglia_integrated_4cohorts.rds"))

