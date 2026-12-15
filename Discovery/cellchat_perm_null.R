#!/usr/bin/env Rscript
## ============================================================
## cellchat_perm_null.R
## One null-distribution CellChat run for the AD vs CT permutation test.
## A label column is shuffled before the matched sampling, which breaks the
## AD/CT association while keeping the donor and cell-state structure.
##
## Input:  ../data/discovery_results/cellchat_perm/input.RData (seurat_obj_437p, md_all)
## Output: <outdir>/null_seed<seed>_<shuffle_col>.RData
##
## Usage:
##   Rscript cellchat_perm_null.R <seed> <n_donors> <donor_match> <cell_match> \
##                                 <workers> <outdir> <shuffle_col>
## Example:
##   Rscript cellchat_perm_null.R 42 100 TRUE FALSE 16 /path/to/outdir group
##
## shuffle_col options:
##   "group"  -- shuffle AD/CT labels at the donor level (primary null)
##   "state"  -- shuffle cell-state labels at the CELL level
##   "both"   -- shuffle both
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
SHUFFLE_COL <- as.character(args[7])

## 1. fixed parameters
WORK_DIR    <- "../data/discovery_results/cellchat_perm/"
INPUT_RDATA <- file.path(WORK_DIR, "input.RData")  # seurat_obj_437p, md_all
STATE_COL   <- "state"
ASSAY       <- "SCT"
MIN_CELLS   <- 10
CC_TYPE     <- "truncatedMean"
CC_TRIM     <- 0.1
DB          <- CellChatDB.human

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

## 2. load input data
load(INPUT_RDATA)   # loads: seurat_obj_437p, md_all

## 3. label shuffler
## Group shuffle (primary null): reassign AD/CT at the donor level. The number
## of donors per group and the cell-state structure stay the same; only which
## donors are AD or CT changes.
##
## State shuffle (secondary check): reassign cell-state labels among the cells
## of each donor, to test whether the cell-state composition drives the result.

shuffle_labels <- function(md, shuffle_col, seed_i) {
  set.seed(seed_i)
  md_out <- md
  
  if (shuffle_col %in% c("group", "both")) {
    dtab       <- unique(md_out[, c(".donor", ".grp")])
    dtab$.grp  <- sample(dtab$.grp)
    md_out     <- md_out %>%
      select(-.grp) %>%
      left_join(dtab, by = ".donor")
  }
  
  if (shuffle_col %in% c("state", "both")) {
    ## shuffle within donor so each donor retains its own cell count
    md_out <- md_out %>%
      group_by(.donor) %>%
      mutate(.state = sample(.state)) %>%
      ungroup()
  }
  
  md_out$.state <- droplevels(factor(md_out$.state))
  md_out$.grp   <- factor(md_out$.grp, levels = levels(md$.grp))
  md_out
}

## 4. matched sampler
make_matched_sample <- function(md,
                                donor_match = DONOR_MATCH,
                                cell_match  = CELL_MATCH,
                                min_state_n = MIN_CELLS,
                                n_donors    = N_DONORS,
                                seed_i      = SEED) {
  grps <- levels(md$.grp)
  dtab <- unique(md[, c(".donor", ".grp")])
  
  if (n_donors > min(table(dtab$.grp))) {
    md_sub <- md  # fewer donors than requested: keep all
  } else {
    keep <- unlist(lapply(grps, function(g) {
      d <- dtab$.donor[dtab$.grp == g]
      if (donor_match) { set.seed(seed_i); sample(d, n_donors) } else d
    }))
    
    md_sub        <- md[md$.donor %in% keep, ]
    md_sub$.state <- droplevels(md_sub$.state)
  }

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
        if (n > 0) { set.seed(seed_i * 2); sample(pool, n) } else character(0)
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

## 5. CellChat runner
run_cellchat <- function(obj) {
  obj@meta.data$samples <- obj@meta.data$projid
  cc <- createCellChat(object = obj, group.by = STATE_COL, assay = ASSAY)
  cc@DB <- DB
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- smoothData(cc, adj = PPI.human)
  cc <- computeCommunProb(cc, type = CC_TYPE, trim = CC_TRIM)
  cc <- filterCommunication(cc, min.cells = MIN_CELLS)
  cc <- aggregateNet(cc)
  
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

## 6. shuffle, sample and run
md_shuffled <- shuffle_labels(md_all, shuffle_col = SHUFFLE_COL, seed_i = SEED)

sampler <- make_matched_sample(md = md_shuffled)

future::plan("multicore", workers = N_WORKERS)
options(future.globals.maxSize = 6 * 1024^3)

obj_AD <- subset(seurat_obj_437p, cells = sampler$cells$AD)
res_AD <- run_cellchat(obj_AD)

obj_CT <- subset(seurat_obj_437p, cells = sampler$cells$CT)
res_CT <- run_cellchat(obj_CT)

future::plan("sequential")

## 7. summary table
summary_df <- data.frame(
  seed           = SEED,
  n_donors       = N_DONORS,
  shuffle_col    = SHUFFLE_COL,
  group          = c("AD", "CT"),
  n_cells        = c(length(sampler$cells$AD), length(sampler$cells$CT)),
  n_states       = c(res_AD$n_states,  res_CT$n_states),
  n_interactions = c(res_AD$count,     res_CT$count),
  total_strength = c(res_AD$weight,    res_CT$weight),
  n_lr_sig       = c(res_AD$n_lr_sig,  res_CT$n_lr_sig)
)

## 8. save
out_file <- file.path(OUTDIR, sprintf("null_seed%04d_%s.RData", SEED, SHUFFLE_COL))
save(res_AD, res_CT, sampler, summary_df, md_shuffled,
     SEED, N_DONORS, N_WORKERS, SHUFFLE_COL,
     file = out_file)