#!/usr/bin/env Rscript
# Download the NicheNet v2 human networks used by MultiNicheNet (as in the multinichenetr vignette)
# and save them with symbol-converted, syntactically valid gene names.
# Usage: Rscript 01_get_nichenet_networks.R [config.yaml]

suppressPackageStartupMessages({ library(dplyr); library(nichenetr) })
cfg <- yaml::read_yaml(fileEncoding = "UTF-8", if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "config.yaml")
dir.create(cfg$nichenet_dir, showWarnings = FALSE, recursive = TRUE)
out_lr  <- file.path(cfg$nichenet_dir, "lr_network_human.rds")
out_ltm <- file.path(cfg$nichenet_dir, "ligand_target_matrix_human.rds")
options(timeout = 3600)
fetch <- function(url) { f <- file.path(cfg$nichenet_dir, basename(url)); download.file(url, f, mode = "wb"); readRDS(f) }

lr_network <- fetch("https://zenodo.org/record/10229222/files/lr_network_human_allInfo_30112033.rds") %>%
  mutate(ligand = convert_alias_to_symbols(ligand, organism = "human"),
         receptor = convert_alias_to_symbols(receptor, organism = "human")) %>%
  mutate(ligand = make.names(ligand), receptor = make.names(receptor)) %>%
  distinct(ligand, receptor)

ligand_target_matrix <- fetch("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds")
colnames(ligand_target_matrix) <- make.names(convert_alias_to_symbols(colnames(ligand_target_matrix), organism = "human"))
rownames(ligand_target_matrix) <- make.names(convert_alias_to_symbols(rownames(ligand_target_matrix), organism = "human"))

lr_network <- lr_network %>% filter(ligand %in% colnames(ligand_target_matrix))
ligand_target_matrix <- ligand_target_matrix[, unique(lr_network$ligand)]

saveRDS(lr_network, out_lr)
saveRDS(ligand_target_matrix, out_ltm)
