#!/usr/bin/env Rscript
# Donor pseudobulk DE and NicheNet ligand activity for the states of the paper's key cell pairs: every
# sender -> receiver pair whose donor-level CellChat interaction strength was associated (FDR < 0.05, combined
# cohorts, NIA-Reagan refit, Supplementary Table 23; data/key_cell_pairs.tsv from 03_make_key_cell_pairs.R) with
# one of the outcomes in config.yaml. The comparison with CellChat's interactions is in 05_compare_cellchat.R.
# Modes (all adjusted for covariates), each testing the key pairs of its outcome:
#   tau            tangles: High vs Low tertile, MultiNicheNet DE (edgeR) and ligand-activity modules
#   ad             pathological AD (adnc): AD vs CT, same modules
#   <outcome>_grp  the other outcomes as high vs low groups (mnn_contrasts in config.yaml), same modules
#   <outcome>      continuous outcomes (tangles, amyloid, hs, caa): edgeR ~ outcome + covariates (the paper's
#                  donor-level model)
#   tangles_min10  tangles with >= 10 nuclei per donor (robustness)
#   <mode>_nucadj  any mode above with log(1 + nuclei of the tested state in the donor) as an extra covariate
#                  (does the DE track cell abundance?); writes key_pairs_<mode>_nucadj/
# Usage: Rscript 04_key_pairs.R <mode> [config.yaml]

suppressPackageStartupMessages({ library(dplyr); library(SingleCellExperiment); library(multinichenetr) })
args <- commandArgs(TRUE)
cfg <- yaml::read_yaml(fileEncoding = "UTF-8", if (length(args) >= 2) args[2] else "config.yaml")
continuous_outcomes <- names(Filter(function(o) o$family == "gaussian", cfg$outcomes))
group_modes <- names(cfg$mnn_contrasts)  # MultiNicheNet group contrasts
nucadj <- grepl("_nucadj$", args[1])
mode <- sub("_nucadj$", "", args[1])
outcome_key <- if (mode %in% group_modes) cfg$mnn_contrasts[[mode]]$outcome else
  switch(mode, tangles_min10 = "tangles", mode)
oc <- cfg$outcomes[[outcome_key]]
continuous <- !mode %in% group_modes
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "lib_pseudobulk.R"))
out_dir <- file.path(cfg$output_dir, paste0("key_pairs_", mode, if (nucadj) "_nucadj"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(x, f) write.table(x, file.path(out_dir, f), sep = "\t", quote = FALSE, row.names = FALSE)
covariates <- unlist(cfg$covariates)
# Per-contrast thresholds (mnn_contrasts: min_cells, min_donors_per_group) override the global ones
spec <- if (mode %in% group_modes) cfg$mnn_contrasts[[mode]] else list()
mc <- if (mode == "tangles_min10") 10 else as.numeric(if (is.null(spec$min_cells)) cfg$min_cells else spec$min_cells)
min_donors <- as.numeric(if (is.null(spec$min_donors_per_group)) cfg$min_donors_per_group else spec$min_donors_per_group)

# High/Low group of each nucleus's donor: tertiles of the outcome across donors (middle left out), or the
# outcome values listed as low and high in mnn_contrasts
outcome_groups <- function(sce, col, spec) {
  v <- sce[[col]]
  if (identical(spec$split, "tertile")) {
    q <- quantile(unique(data.frame(d = sce$sample_id, v = v))$v, c(1/3, 2/3), na.rm = TRUE)
    ifelse(v <= q[1], "Low", ifelse(v > q[2], "High", NA))
  } else ifelse(v %in% unlist(spec$low), "Low", ifelse(v %in% unlist(spec$high), "High", NA))
}

# --- Key cell pairs for this outcome
kp <- read.delim(cfg$key_pairs) %>% filter(outcome == oc$label) %>%
  mutate(sender = make.names(sender), receiver = make.names(receiver))

# --- Donors and groups; states need enough donors with >= mc nuclei.
# filters on the metadata; one subset of sce at the end (each subset copies the counts).
sce <- readRDS(file.path(cfg$output_dir, "sce_microglia.rds"))
cd <- as.data.frame(colData(sce), optional = TRUE)
keep <- cd$celltype %in% union(kp$sender, kp$receiver)
if (nucadj) {
  # log nuclei of the tested state in the donor (one value per donor and state)
  cd$log_nuclei <- log1p(ave(seq_len(nrow(cd)), cd$celltype, cd$sample_id, FUN = length))
  covariates <- c(covariates, "log_nuclei")
}
if (continuous) {
  vars <- c(oc$column, covariates)
  keep <- keep & complete.cases(cd[, vars])
  n_ds <- cd[keep, ] %>% dplyr::count(celltype, sample_id) %>%
    group_by(celltype) %>% summarise(donors = sum(n >= mc), .groups = "drop")
  eligible <- n_ds$celltype[n_ds$donors >= 20]  # 5 model coefficients: ask for >= 20 donors
} else {
  groups <- if (mode == "ad") c("AD", "CT") else c("High", "Low")
  # groups (and tertile cut-points) over the nuclei of the key states
  cd$group <- NA_character_
  cd$group[keep] <- if (mode == "tau") as.character(cd$tau_group[keep]) else if (mode == "ad") cd$ad_group[keep] else
    outcome_groups(cd[keep, ], oc$column, cfg$mnn_contrasts[[mode]])
  keep <- keep & cd$group %in% groups & complete.cases(cd[, covariates, drop = FALSE])
  n_ds <- cd[keep, ] %>% dplyr::count(celltype, group, sample_id) %>%
    group_by(celltype, group) %>% summarise(donors = sum(n >= mc), .groups = "drop")
  eligible <- n_ds %>% group_by(celltype) %>%
    summarise(ok = n() == 2 && all(donors >= min_donors), .groups = "drop") %>% filter(ok) %>% pull(celltype)
}
kp <- kp %>% mutate(analysed = sender %in% eligible & receiver %in% eligible)
write_tsv(kp, "key_pairs.tsv")
keep <- keep & cd$celltype %in% eligible
sce <- sce[, keep]
if (nucadj) sce$log_nuclei <- cd$log_nuclei[keep]
if (!continuous) sce$group <- cd$group[keep]
rm(cd)

# --- Pseudobulk DE per state: gene, cluster_id, logFC, p_val, p_adj, contrast
# Expressed genes per state, MultiNicheNet's rule: non-zero in >= 5% of nuclei in at least min_sample_prop
# of the donors of the smallest group. In the tertile contrast that is half of one tertile, about 1/6 of the
# donors; the continuous models have one group of all donors, so use 0.5/3 to test the same gene set
# (0.5 would require half of all donors and drop many lower-expressed genes)
if (continuous) sce$group <- "all"
set.seed(1)
frq <- get_frac_exprs(sce = sce, sample_id = "sample_id", celltype_id = "celltype", group_id = "group",
                      min_cells = mc, fraction_cutoff = 0.05, min_sample_prop = if (continuous) 0.5 / 3 else 0.5)
if (continuous) {
  expressed <- frq$expressed_df %>% filter(expressed)
  de <- bind_rows(lapply(eligible, function(st)
    edger_coef(pseudobulk(sce, st, vars, mc), vars, oc$column, genes = expressed$gene[expressed$celltype == st]) %>%
      mutate(cluster_id = st, contrast = outcome_key)))
} else {
  de <- get_DE_info(sce = sce, sample_id = "sample_id", group_id = "group", celltype_id = "celltype",
                    batches = NA, covariates = covariates, expressed_df = frq$expressed_df, min_cells = mc,
                    contrasts_oi = sprintf("'%s-%s','%s-%s'", groups[1], groups[2], groups[2], groups[1])
                    )$celltype_de$de_output_tidy %>%
    filter(contrast == paste0(groups[1], "-", groups[2]))
}
rm(frq)
de <- de %>% select(gene, cluster_id, logFC, p_val, p_adj, contrast)
write_tsv(de, "celltype_de.tsv")
# Free the nuclei-level data before ligand activity: its FORK workers copy the parent's memory
rm(sce); invisible(gc())

# --- NicheNet ligand activity on each receiver's DE genes (up and down separately)
ltm <- readRDS(file.path(cfg$nichenet_dir, "ligand_target_matrix_human.rds"))
receivers <- unique(kp$receiver[kp$analysed])
# Group contrasts: MultiNicheNet defaults (|logFC| >= 0.5, P < 0.05). Continuous outcomes: logFC is per unit
# of the outcome, so no fold-change cut-off (P < 0.05 only).
lfc_thr <- if (continuous) 0 else 0.5
activities <- function(rec) get_ligand_activities_targets_DEgenes(
  receiver_de = de %>% filter(cluster_id %in% rec), receivers_oi = rec, ligand_target_matrix = ltm,
  logFC_threshold = lfc_thr, p_val_threshold = 0.05, p_val_adj = FALSE, top_n_target = 250,
  n.cores = min(as.numeric(cfg$n_cores), length(rec)))$ligand_activities %>%
  ungroup() %>% distinct(receiver, direction = direction_regulation, ligand, activity)
# MultiNicheNet errors when a receiver has no DE genes (e.g. hippocampal sclerosis, few affected donors):
# then score receivers one at a time and skip those without DE genes
la <- tryCatch(activities(receivers), error = function(e)
  bind_rows(lapply(receivers, function(rec) tryCatch(activities(rec), error = function(e) NULL))))
if (!nrow(la)) la <- data.frame(receiver = character(), direction = character(), ligand = character(), activity = numeric())
write_tsv(la, "ligand_activities.tsv")
