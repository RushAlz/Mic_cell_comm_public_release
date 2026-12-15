#!/usr/bin/env Rscript
# Does the donor-level DE of the key-pair ligands/receptors hold when cell abundance is a covariate? For each
# mode of 04_key_pairs.R, its DE vs the same DE with log(1 + nuclei of the tested state in the donor) added
# (<mode>_nucadj). Genes: ligand genes in the sender and receptor genes in the receiver of
# the significant CellChat interactions of each analysed key pair (as in 05_compare_cellchat.R); one row per
# mode x state x gene. Significant: P < 0.05 (05's criterion; "up" = also logFC > 0, the direction of the
# paper's associations); FDR < 0.05 counted too.
# Usage: Rscript 07_nuclei_covariate.R [config.yaml]

suppressPackageStartupMessages({ library(dplyr) })
cfg <- yaml::read_yaml(fileEncoding = "UTF-8", if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "config.yaml")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "lib_pseudobulk.R"))
out_dir <- file.path(cfg$output_dir, "nuclei_covariate")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(x, f) write.table(x, file.path(out_dir, f), sep = "\t", quote = FALSE, row.names = FALSE)
rd <- function(...) read.delim(file.path(cfg$output_dir, ...), check.names = FALSE)
P <- 0.05
MODES <- unlist(analysis_modes(cfg))

cc_sig <- read.delim(cfg$cellchat_interactions) %>% filter(pval < 0.05) %>%
  mutate(sender = make.names(sender), receiver = make.names(receiver))
cc_genes <- cc_sig %>% distinct(sender, receiver, interaction_name) %>%
  inner_join(cellchat_gene_pairs(cfg$cellchat_lr_genes, unique(cc_sig$interaction_name)),
             by = "interaction_name", relationship = "many-to-many")

de <- function(m) rd(paste0("key_pairs_", m), "celltype_de.tsv") %>% select(state = cluster_id, gene, logFC, p_val, p_adj)
tab <- bind_rows(lapply(names(MODES), function(m) {
  kp <- rd(paste0("key_pairs_", m), "key_pairs.tsv") %>% filter(analysed) %>% distinct(sender, receiver)
  g <- cc_genes %>% semi_join(kp, by = c("sender", "receiver"))
  genes <- distinct(bind_rows(distinct(g, state = sender, gene = ligand), distinct(g, state = receiver, gene = receptor)))
  # full_join: a state whose adjusted model fails (one more coefficient, few donors) still shows as NA
  full_join(inner_join(genes, de(m), by = c("state", "gene")),
            inner_join(genes, de(paste0(m, "_nucadj")), by = c("state", "gene")),
            by = c("state", "gene"), suffix = c("", "_nucadj")) %>%
    mutate(mode = m, .before = 1)
}))
write_tsv(tab, "lr_genes_de.tsv")

counts <- function(d) summarise(d,
  n_genes = n(), n_tested_both = sum(!is.na(p_val) & !is.na(p_val_nucadj)),
  n_p05 = sum(p_val < P, na.rm = TRUE), n_p05_nucadj = sum(p_val_nucadj < P, na.rm = TRUE),
  n_p05_kept = sum(p_val < P & p_val_nucadj < P & sign(logFC) == sign(logFC_nucadj), na.rm = TRUE),
  n_up = sum(p_val < P & logFC > 0, na.rm = TRUE), n_up_nucadj = sum(p_val_nucadj < P & logFC_nucadj > 0, na.rm = TRUE),
  n_up_kept = sum(p_val < P & logFC > 0 & p_val_nucadj < P & logFC_nucadj > 0, na.rm = TRUE),
  n_fdr05 = sum(p_adj < P, na.rm = TRUE), n_fdr05_nucadj = sum(p_adj_nucadj < P, na.rm = TRUE),
  logFC_cor = suppressWarnings(cor(logFC, logFC_nucadj, use = "complete.obs")), .groups = "drop")
summ <- bind_rows(counts(group_by(tab, mode)), counts(group_by(mutate(tab, mode = "all"), mode)))
summ <- summ %>% mutate(mode_label = c(MODES, all = "All modes (gene tests pooled)")[mode], .after = mode)
write_tsv(summ, "summary.tsv")
