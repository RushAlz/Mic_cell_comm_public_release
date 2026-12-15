#!/usr/bin/env Rscript
# Compare CellChat's interactions with the MultiNicheNet evidence, systematically over the key cell pairs,
# from the outputs of 04_key_pairs.R.
# Unit: gene-level L-R pair (sender, receiver, ligand gene, receptor subunit) with the ligand tested in
# the sender and the receptor in the receiver. CellChat pairs = genes of the pair's significant CellChat
# interactions; background = all other NicheNet L-R pairs expressed in the same two states.
# Evidence per L-R pair and contrast (the paper's associations are all positive, so "up with disease"):
#  (i)  DE: ligand up in the sender and/or receptor up in the receiver (P < 0.05, logFC > 0);
#  (ii) activity: ligand in the top 10% of sender ligands for NicheNet activity on the receiver's
#       genes up with disease.
# Is CellChat's selection supported more often than background pairs? Per cell pair (Fisher) and pooled
# across cell pairs (Cochran-Mantel-Haenszel).
# Usage: Rscript 05_compare_cellchat.R [config.yaml]

suppressPackageStartupMessages({ library(dplyr) })
cfg <- yaml::read_yaml(fileEncoding = "UTF-8", if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "config.yaml")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "lib_pseudobulk.R"))
out_dir <- file.path(cfg$output_dir, "compare_cellchat")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(x, f) write.table(x, file.path(out_dir, f), sep = "\t", quote = FALSE, row.names = FALSE)
rd <- function(...) read.delim(file.path(cfg$output_dir, ...), check.names = FALSE)
lr_network <- readRDS(file.path(cfg$nichenet_dir, "lr_network_human.rds")) %>% distinct(ligand, receptor)
P <- 0.05; TOP <- 0.9
MODES <- names(analysis_modes(cfg))

# Gene-level L-R pairs of each cell pair's significant CellChat interactions (all-cell network)
cc_sig <- read.delim(cfg$cellchat_interactions) %>% filter(pval < 0.05) %>%
  mutate(sender = make.names(sender), receiver = make.names(receiver))
cc_set <- cc_sig %>% select(sender, receiver, interaction_name) %>%
  inner_join(cellchat_gene_pairs(cfg$cellchat_lr_genes, unique(cc_sig$interaction_name)),
             by = "interaction_name", relationship = "many-to-many")

gene_pairs <- function(mode) {
  d <- paste0("key_pairs_", mode)
  kp <- rd(d, "key_pairs.tsv") %>% filter(analysed)
  de <- rd(d, "celltype_de.tsv")
  la <- rd(d, "ligand_activities.tsv") %>% filter(direction == "up")
  bind_rows(lapply(seq_len(nrow(kp)), function(i) {
    s <- kp$sender[i]; r <- kp$receiver[i]
    g_s <- de$gene[de$cluster_id == s]; g_r <- de$gene[de$cluster_id == r]
    cc_i <- cc_set %>% filter(sender == s, receiver == r)
    # Ligand activity percentile among the NicheNet ligands tested in the sender
    act <- la %>% filter(receiver == r, ligand %in% g_s) %>% arrange(-activity) %>%
      mutate(activity_percentile = 1 - (row_number() - 1) / n()) %>% select(ligand, activity, activity_percentile)
    bind_rows(lr_network, distinct(cc_i, ligand, receptor)) %>% distinct() %>%
      filter(ligand %in% g_s, receptor %in% g_r) %>%
      left_join(cc_i %>% group_by(ligand, receptor) %>%
                  summarise(interaction_name = paste(interaction_name, collapse = ";"), .groups = "drop"),
                by = c("ligand", "receptor")) %>%
      mutate(mode = mode, sender = s, receiver = r, outcome = kp$outcome[i], paper_fdr = kp$fdr[i],
             cellchat = !is.na(interaction_name)) %>%
      left_join(de %>% filter(cluster_id == s) %>% select(ligand = gene, ligand_logFC = logFC, ligand_p_val = p_val), by = "ligand") %>%
      left_join(de %>% filter(cluster_id == r) %>% select(receptor = gene, receptor_logFC = logFC, receptor_p_val = p_val), by = "receptor") %>%
      left_join(act, by = "ligand") %>%
      mutate(ligand_up = ligand_p_val < P & ligand_logFC > 0, receptor_up = receptor_p_val < P & receptor_logFC > 0,
             de_support = ligand_up | receptor_up, activity_support = coalesce(activity_percentile >= TOP, FALSE),
             evidence = case_when(de_support & activity_support ~ "DE + activity", de_support ~ "DE only",
                                  activity_support ~ "activity only", TRUE ~ "none"))
  }))
}

gp <- bind_rows(lapply(MODES, gene_pairs))
write_tsv(gp, "lr_pairs_evidence.tsv")

# Per cell pair and contrast: CellChat pairs vs background, for each kind of support
fisher_or <- function(x, y) {
  t <- table(factor(x, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE)))
  f <- fisher.test(t)
  c(odds_ratio = unname(f$estimate), p = f$p.value)
}
summ <- gp %>% group_by(mode, outcome, sender, receiver, paper_fdr) %>%
  summarise(n_cellchat = sum(cellchat), n_background = sum(!cellchat),
            ligand_up_cellchat = mean(ligand_up[cellchat], na.rm = TRUE), ligand_up_background = mean(ligand_up[!cellchat], na.rm = TRUE),
            receptor_up_cellchat = mean(receptor_up[cellchat], na.rm = TRUE), receptor_up_background = mean(receptor_up[!cellchat], na.rm = TRUE),
            de_support_cellchat = mean(de_support[cellchat], na.rm = TRUE), de_support_background = mean(de_support[!cellchat], na.rm = TRUE),
            de_or = fisher_or(cellchat, de_support)[1], de_p = fisher_or(cellchat, de_support)[2],
            activity_support_cellchat = mean(activity_support[cellchat]), activity_support_background = mean(activity_support[!cellchat]),
            activity_or = fisher_or(cellchat, activity_support)[1], activity_p = fisher_or(cellchat, activity_support)[2],
            any_support_cellchat = mean(evidence[cellchat] != "none"), .groups = "drop") %>%
  arrange(mode, paper_fdr)
write_tsv(summ, "cell_pair_summary.tsv")

# Overall, per contrast: CellChat vs background pooled over cell pairs (Cochran-Mantel-Haenszel across pairs)
# Returns odds ratio, P, CI low, CI high; cell pairs without both CellChat and background pairs are dropped
cmh <- function(d, y) {
  t <- table(factor(d$cellchat, c(TRUE, FALSE)), factor(d[[y]], c(TRUE, FALSE)), paste(d$sender, d$receiver))
  t <- t[, , apply(t, 3, function(x) all(rowSums(x) > 0)), drop = FALSE]
  if (dim(t)[3] < 2) return(rep(NA, 4))
  m <- mantelhaen.test(t)
  c(unname(m$estimate), m$p.value, m$conf.int)
}
overall <- gp %>% group_by(mode) %>% group_modify(~ {
  bind_rows(lapply(c("ligand_up", "receptor_up", "de_support", "activity_support"), function(y) {
    d <- .x %>% filter(!is.na(.data[[y]]))
    o <- cmh(d, y)
    data.frame(support = y, cellchat = mean(d[[y]][d$cellchat]), background = mean(d[[y]][!d$cellchat]),
               common_odds_ratio = o[1], ci_low = o[3], ci_high = o[4], p_cmh = o[2], n_cell_pairs = n_distinct(paste(d$sender, d$receiver)))
  }))
}) %>% ungroup()
write_tsv(overall, "overall.tsv")

# Support score of each CellChat pair per outcome. One point each for ligand up,
# receptor up and activity, per contrast of that outcome (tangles: tertile + continuous, max 6; others max 3).
score <- gp %>% filter(cellchat, mode != "tangles_min10") %>%  # min10 is a sensitivity check
  mutate(group = outcome,
         points = ligand_up %in% TRUE + receptor_up %in% TRUE + activity_support) %>%
  group_by(group, sender, receiver, interaction_name, ligand, receptor) %>%
  summarise(score = sum(points), max_score = 3 * n(), contrasts = paste(sort(mode), collapse = ","),
            ligand_logFC = paste(sprintf("%s:%.2f", mode, ligand_logFC), collapse = " "),
            ligand_p = min(ligand_p_val, na.rm = TRUE), receptor_logFC = paste(sprintf("%s:%.2f", mode, receptor_logFC), collapse = " "),
            receptor_p = min(receptor_p_val, na.rm = TRUE), best_activity_percentile = max(activity_percentile), .groups = "drop") %>%
  arrange(group, -score / max_score, ligand_p * receptor_p)
write_tsv(score, "cellchat_pairs_ranked.tsv")
