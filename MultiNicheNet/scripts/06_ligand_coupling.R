#!/usr/bin/env Rscript
# Two checks of whether the sender's CellChat ligands relate to the receiver's response, beyond the count of
# CellChat ligands in the top 10% of NicheNet activity. For each MultiNicheNet contrast (mnn_contrasts) and
# each analysed key pair, in the direction of the pair's association with the trait:
#   permutation  NicheNet ranking of the CellChat ligands against random sets of the same number of sender
#                ligands with matched sender expression (deciles of log-CPM); one-sided P for the number in the
#                top 10% and for the mean percentile, per key pair and pooled over the key pairs of a contrast
#   coupling     donors as the unit, no prior knowledge: does the sender's ligand expression track the
#                receiver's response at the same trait level? Partial correlation of ligand log-CPM in the
#                sender with the receiver's response score, adjusted for the trait value, the covariates and
#                the log library sizes of both pseudobulks. Response score: mean z-score (across donors) of
#                the receiver's genes DE with the trait (P < 0.05, |logFC| >= 0.5, in the pair's direction;
#                sign flipped for a negative association). CellChat ligands vs all other NicheNet ligands
#                expressed in the sender.
#   ambient RNA  transcripts of neurons and oligodendrocytes reach microglial nuclei as ambient RNA, so donors
#                with more of it show them in every state and unrelated genes co-vary. Per donor and state,
#                ambient scores = mean z-score of the marker genes in config.yaml (ambient_markers). The coupling
#                model adjusts for the scores of both states, and drops response genes that track the
#                receiver's scores (Spearman > ambient_cor).
# Usage: Rscript 06_ligand_coupling.R [config.yaml]

suppressPackageStartupMessages({ library(dplyr); library(SingleCellExperiment) })
cfg <- yaml::read_yaml(fileEncoding = "UTF-8", if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "config.yaml")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "lib_pseudobulk.R"))
out_dir <- file.path(cfg$output_dir, "coupling")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(x, f) write.table(x, file.path(out_dir, f), sep = "\t", quote = FALSE, row.names = FALSE)
covariates <- unlist(cfg$covariates)
N_PERM <- 10000; P <- 0.05; LFC <- 0.5; TOP <- 0.9
set.seed(1)

mnn_modes <- names(cfg$mnn_contrasts)
kd <- function(m, f) read.delim(file.path(cfg$output_dir, paste0("key_pairs_", m), f))
binom <- sapply(Filter(function(o) o$family == "binomial", cfg$outcomes), `[[`, "label")
kp_dir <- read.delim(cfg$key_pairs) %>% mutate(sender = make.names(sender), receiver = make.names(receiver)) %>%
  transmute(outcome, sender, receiver, up = ifelse(outcome %in% binom, estimate > 1, estimate > 0))
# CellChat ligands of each key pair (expressed in the sender, receptor expressed in the receiver; from 05_compare_cellchat.R)
cc <- read.delim(file.path(cfg$output_dir, "compare_cellchat", "lr_pairs_evidence.tsv")) %>%
  filter(cellchat, mode %in% mnn_modes) %>% distinct(mode, sender, receiver, ligand)
pairs <- bind_rows(lapply(mnn_modes, function(m) kd(m, "key_pairs.tsv") %>% filter(analysed) %>% mutate(mode = m))) %>%
  inner_join(kp_dir, by = c("outcome", "sender", "receiver")) %>% select(mode, outcome, sender, receiver, up)

# --- Donor pseudobulks (log-CPM) of every state in the key pairs
sce <- readRDS(file.path(cfg$output_dir, "sce_microglia.rds"))
traits <- unique(sapply(cfg$mnn_contrasts[mnn_modes], function(g) cfg$outcomes[[g$outcome]]$column))
pheno <- as.data.frame(colData(sce)) %>% distinct(sample_id, .keep_all = TRUE) %>%
  select(sample_id, all_of(c(traits, covariates)))
pb <- lapply(setNames(nm = unique(c(pairs$sender, pairs$receiver))), function(st) {
  p <- pseudobulk(sce, st, "celltype", cfg$min_cells)  # a complete column: no donor dropped for missing values
  colnames(p$counts) <- p$donors$sample_id
  y <- edgeR::normLibSizes(edgeR::DGEList(p$counts))
  list(logcpm = edgeR::cpm(y, log = TRUE, prior.count = 1), loglib = setNames(log(y$samples$lib.size), colnames(p$counts)))
})
rm(sce); invisible(gc())
# Ambient scores per state and donor, and each gene's correlation with them (ambient-like genes)
amb_cut <- as.numeric(cfg$ambient_cor)
for (st in names(pb)) {
  lc <- pb[[st]]$logcpm
  pb[[st]]$amb <- sapply(cfg$ambient_markers, function(g) {
    g <- intersect(unlist(g), rownames(lc)[apply(lc, 1, sd) > 0])
    if (length(g) < 2) return(rep(0, ncol(lc)))
    colMeans(t(scale(t(lc[g, , drop = FALSE]))))
  })
  r <- suppressWarnings(cor(t(lc), pb[[st]]$amb, method = "spearman"))
  pb[[st]]$amb_r <- apply(r, 1, function(x) max(x, na.rm = TRUE))
}

# Partial correlation of y with each column of X given Z (lm with intercept), t and P
partial_cor <- function(y, X, Z) {
  Q <- qr(cbind(1, Z)); ry <- qr.resid(Q, y); rX <- qr.resid(Q, X)
  r <- as.vector(crossprod(rX, ry) / sqrt(colSums(rX^2) * sum(ry^2)))
  df <- length(y) - Q$rank - 1
  t <- r * sqrt(df / (1 - r^2))
  data.frame(estimate = r, t = t, p = 2 * pt(-abs(t), df), n_donors = length(y))
}

perm <- list(); coup <- list(); null_store <- list()
for (i in seq_len(nrow(pairs))) {
  m <- pairs$mode[i]; s <- pairs$sender[i]; r <- pairs$receiver[i]; up <- pairs$up[i]
  trait <- cfg$outcomes[[cfg$mnn_contrasts[[m]]$outcome]]$column
  de <- kd(m, "celltype_de.tsv"); la <- kd(m, "ligand_activities.tsv")
  sender_ligands <- intersect(unique(la$ligand), intersect(de$gene[de$cluster_id == s], rownames(pb[[s]]$logcpm)))
  ccl <- intersect(cc$ligand[cc$mode == m & cc$sender == s & cc$receiver == r], sender_ligands)
  if (length(ccl) < 2) next
  # Sender expression of each ligand (mean log-CPM over donors), for matching
  expr <- rowMeans(pb[[s]]$logcpm[sender_ligands, , drop = FALSE])
  bins <- as.integer(cut(rank(expr, ties.method = "first"), 10))
  names(bins) <- sender_ligands

  # Permutation of the NicheNet ranking
  act <- la[la$receiver == r & la$direction == ifelse(up, "up", "down") & la$ligand %in% sender_ligands, ] %>%
    arrange(-activity) %>% mutate(percentile = 1 - (row_number() - 1) / n())
  pct <- setNames(act$percentile, act$ligand)
  ranked <- intersect(ccl, names(pct))
  if (length(ranked) >= 2) {
    pool <- split(names(pct), bins[names(pct)])
    need <- table(bins[ranked])
    draws <- replicate(N_PERM, unlist(lapply(names(need), function(b) sample(pool[[b]], need[[b]]))))
    null_top <- colSums(matrix(pct[draws] >= TOP, nrow = length(ranked)))
    null_mean <- colMeans(matrix(pct[draws], nrow = length(ranked)))
    obs_top <- sum(pct[ranked] >= TOP); obs_mean <- mean(pct[ranked])
    perm[[length(perm) + 1]] <- data.frame(mode = m, sender = s, receiver = r, n_ligands = length(ranked),
      top10 = obs_top, expected_top10 = mean(null_top), p_top10 = (1 + sum(null_top >= obs_top)) / (1 + N_PERM),
      mean_percentile = obs_mean, expected_mean = mean(null_mean), p_mean = (1 + sum(null_mean >= obs_mean)) / (1 + N_PERM))
    null_store[[length(null_store) + 1]] <- list(mode = m, top = null_top, mean = null_mean * length(ranked),
                                                 obs_top = obs_top, obs_sum = obs_mean * length(ranked), n = length(ranked))
  }

  # Donor-level coupling
  rg <- de %>% filter(cluster_id == r, p_val < P, abs(logFC) >= LFC, sign(logFC) == ifelse(up, 1, -1)) %>% pull(gene)
  rg <- intersect(rg, rownames(pb[[r]]$logcpm))
  rg <- rg[!(pb[[r]]$amb_r[rg] > amb_cut) %in% TRUE]  # drop ambient-like response genes
  if (length(rg) < 5) next
  donors <- intersect(colnames(pb[[s]]$logcpm), colnames(pb[[r]]$logcpm))
  ph <- pheno[match(donors, pheno$sample_id), c(trait, covariates)]
  ok <- complete.cases(ph)
  donors <- donors[ok]
  ph <- ph[ok, , drop = FALSE]
  if (length(donors) < 20) next
  ph[[trait]] <- as.numeric(if (is.logical(ph[[trait]])) ph[[trait]] else as.character(ph[[trait]]))
  score <- colMeans(t(scale(t(pb[[r]]$logcpm[rg, donors, drop = FALSE]))), na.rm = TRUE) * ifelse(up, 1, -1)
  amb <- cbind(pb[[s]]$amb[match(donors, colnames(pb[[s]]$logcpm)), , drop = FALSE],
               pb[[r]]$amb[match(donors, colnames(pb[[r]]$logcpm)), , drop = FALSE])
  colnames(amb) <- c(paste0("s_", colnames(pb[[s]]$amb)), paste0("r_", colnames(pb[[r]]$amb)))
  Z <- cbind(model.matrix(~ ., ph)[, -1, drop = FALSE], lib_s = pb[[s]]$loglib[donors], lib_r = pb[[r]]$loglib[donors],
             amb[, apply(amb, 2, sd) > 0, drop = FALSE])
  X <- t(pb[[s]]$logcpm[sender_ligands, donors, drop = FALSE])
  X <- X[, apply(X, 2, sd) > 0, drop = FALSE]
  coup[[length(coup) + 1]] <- partial_cor(score, X, Z) %>%
    mutate(mode = m, sender = s, receiver = r, ligand = colnames(X), cellchat = ligand %in% ccl, n_response_genes = length(rg),
           ambient_like = (pb[[s]]$amb_r[ligand] > amb_cut) %in% TRUE,
           .before = 1)
}
perm <- bind_rows(perm); coup <- bind_rows(coup)

# Pooled over the key pairs of each contrast: sums of the per-pair statistics against the summed null draws
pooled <- bind_rows(lapply(split(null_store, sapply(null_store, `[[`, "mode")), function(L) {
  nt <- Reduce(`+`, lapply(L, `[[`, "top"))
  nm <- Reduce(`+`, lapply(L, `[[`, "mean"))
  n <- sum(sapply(L, `[[`, "n"))
  ot <- sum(sapply(L, `[[`, "obs_top"))
  om <- sum(sapply(L, `[[`, "obs_sum"))
  data.frame(mode = L[[1]]$mode, sender = "All", receiver = "All", n_ligands = n, top10 = ot, expected_top10 = mean(nt),
             p_top10 = (1 + sum(nt >= ot)) / (1 + N_PERM), mean_percentile = om / n, expected_mean = mean(nm) / n,
             p_mean = (1 + sum(nm >= om)) / (1 + N_PERM))
}))
write_tsv(bind_rows(pooled, perm), "nichenet_permutation.tsv")
write_tsv(coup, "ligand_coupling.tsv")

# Receiver specificity: a CellChat ligand's coupling to the receivers CellChat pairs it with vs its other
# key-pair receivers. Signaling predicts on > off; shared pathology-associated transcription predicts similar on and off.
spec <- coup %>% group_by(mode, sender, ligand) %>% filter(any(cellchat), any(!cellchat)) %>%
  summarise(on = mean(estimate[cellchat]), off = mean(estimate[!cellchat]), .groups = "drop") %>%
  group_by(mode) %>% filter(n() >= 5) %>%
  summarise(n_ligands = n(), mean_on = mean(on), mean_off = mean(off),
            p_paired_wilcoxon = wilcox.test(on, off, paired = TRUE)$p.value, .groups = "drop")
write_tsv(spec, "ligand_coupling_specificity.tsv")
