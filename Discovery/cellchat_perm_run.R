#!/usr/bin/env Rscript
## ============================================================
## cellchat_perm_run.R
## One matched CellChat run for the AD vs CT comparison: the same number of
## donors per group (donor_match) and, optionally, the same number of nuclei
## per cell state (cell_match), so that the differences are not driven by
## group size.
##
## Input:  ../data/discovery_results/cellchat_perm/input.RData (seurat_obj_437p, md_all)
## Output: <outdir>/perm_seed<seed>.RData
##
## Usage: Rscript cellchat_perm_run.R <seed> <n_donors> <donor_match> <cell_match> <workers> <outdir>
## Example: Rscript cellchat_perm_run.R 42 100 TRUE FALSE 4 /path/to/outdir
## ============================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(future)
})

## 0. command-line arguments
args <- commandArgs(trailingOnly = TRUE)

SEED        <- as.integer(args[1])
N_DONORS    <- as.integer(args[2])
DONOR_MATCH <- as.logical(args[3])
CELL_MATCH  <- as.logical(args[4])
N_WORKERS   <- as.integer(args[5])
OUTDIR      <- as.character(args[6])

## 1. fixed parameters
WORK_DIR      <- "../data/discovery_results/cellchat_perm/"
INPUT_RDATA   <- file.path(WORK_DIR, "input.RData")  # must contain: seurat_obj_437p, md_all
STATE_COL     <- "state"
ASSAY         <- "SCT"
MIN_CELLS     <- 10
CC_TYPE       <- "truncatedMean"
CC_TRIM       <- 0.1
DB            <- CellChatDB.human

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

## 2. load input data
load(INPUT_RDATA)   # loads: seurat_obj_437p, md_all

## 3. matched sampler
make_matched_sample <- function(md          = md_all,
                                donor_match = DONOR_MATCH,
                                cell_match  = CELL_MATCH,
                                min_state_n = MIN_CELLS,
                                n_donors    = N_DONORS,
                                seed_i      = SEED) {
  grps <- levels(md$.grp)
  dtab <- unique(md[, c(".donor", ".grp")])

  keep <- unlist(lapply(grps, function(g) {
    d <- dtab$.donor[dtab$.grp == g]
    if (donor_match) { set.seed(seed_i); sample(d, n_donors) } else d
  }))
  
  md_sub        <- md[md$.donor %in% keep, ]
  md_sub$.state <- droplevels(md_sub$.state)
  
  ct      <- table(md_sub$.grp, md_sub$.state)
  ok      <- colnames(ct)[apply(ct, 2, min) >= min_state_n]
  dropped <- setdiff(colnames(ct), ok)
  ct      <- ct[, ok, drop = FALSE]
  md_sub  <- md_sub[md_sub$.state %in% ok, ]
  
  if (cell_match) {
    p    <- colSums(ct) / sum(ct)
    tgt0 <- p * min(rowSums(ct))
    f    <- min(1, min(sweep(ct, 2, tgt0, "/")))
    tgt0 <- floor(tgt0 * f)
    tgt  <- setNames(replicate(length(grps), tgt0, simplify = FALSE), grps)
    cells <- lapply(grps, function(g) {
      unlist(lapply(names(tgt[[g]]), function(k) {
        pool <- md_sub$.barcode[md_sub$.grp == g & md_sub$.state == k]
        n    <- min(tgt[[g]][k], length(pool))
        if (n > 0) { set.seed(seed_i*2); sample(pool, n) } else character(0)
      }), use.names = FALSE)
    })
  } else {
    cells <- lapply(grps, function(g) {
      unlist(lapply(ok, function(k) {
        pool <- md_sub$.barcode[md_sub$.grp == g & md_sub$.state == k]
        if (length(pool) > 0) pool else character(0)
      }), use.names = FALSE)
    })
  }
  names(cells) <- grps

  list(cells = cells, n_donors = n_donors, dropped_states = dropped,
       states_kept = ok)
}

## 4. CellChat runner
run_cellchat <- function(obj) {
  obj@meta.data$samples <- obj@meta.data$projid
  cc      <- createCellChat(object = obj, group.by = STATE_COL, assay = ASSAY)
  cc@DB   <- DB
  cc      <- subsetData(cc)
  cc      <- identifyOverExpressedGenes(cc)
  cc      <- identifyOverExpressedInteractions(cc)
  cc      <- smoothData(cc, adj = PPI.human)
  cc      <- computeCommunProb(cc, type = CC_TYPE, trim = CC_TRIM)
  cc      <- filterCommunication(cc, min.cells = MIN_CELLS)
  cc      <- aggregateNet(cc)
  
  list(
    cellchat_obj = cc,
    count        = sum(cc@net$count),
    weight       = sum(cc@net$weight),
    n_states     = nrow(cc@net$count),
    n_lr_sig     = nrow(subsetCommunication(cc)),
    count_mat    = cc@net$count,
    weight_mat   = cc@net$weight
  )
}

## 5. sample and run
sampler <- make_matched_sample()

if (N_WORKERS > 1) {
  future::plan("multicore", workers = N_WORKERS)
  options(future.globals.maxSize = 4 * 1024^3)
} else {
  future::plan("sequential")
}

obj_AD  <- subset(seurat_obj_437p, cells = sampler$cells$AD)
res_AD  <- run_cellchat(obj_AD)

obj_CT  <- subset(seurat_obj_437p, cells = sampler$cells$CT)
res_CT  <- run_cellchat(obj_CT)

future::plan("sequential")

## 6. summary table
summary_df <- data.frame(
  seed          = SEED,
  n_donors      = N_DONORS,
  group         = c("AD", "CT"),
  n_cells       = c(length(sampler$cells$AD), length(sampler$cells$CT)),
  n_states      = c(res_AD$n_states,  res_CT$n_states),
  n_interactions = c(res_AD$count,    res_CT$count),
  total_strength = c(res_AD$weight,   res_CT$weight),
  n_lr_sig      = c(res_AD$n_lr_sig,  res_CT$n_lr_sig)
)

## 7. save
out_file <- file.path(OUTDIR, sprintf("perm_seed%04d.RData", SEED))
save(res_AD, res_CT, sampler, summary_df,
     SEED, N_DONORS, N_WORKERS,
     file = out_file)