#!/usr/bin/env Rscript
# Build the SingleCellExperiment for MultiNicheNet from the discovery microglia object, add donor
# phenotypes (outcomes, covariates) and tabulate nuclei per donor x state.
# Usage: Rscript 02_prepare_sce.R [config.yaml]

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(SingleCellExperiment); library(multinichenetr)
})
cfg <- yaml::read_yaml(fileEncoding = "UTF-8", if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "config.yaml")
covariates <- unlist(cfg$covariates)
dir.create(cfg$output_dir, showWarnings = FALSE, recursive = TRUE)
norm_id <- function(x) sprintf("%08d", as.integer(as.character(x)))
first_of_class <- function(file, cls) {
  env <- new.env(); load(file, envir = env)
  Filter(function(x) inherits(x, cls), mget(ls(env), envir = env))[[1]]
}

# --- Nuclei: counts and states
obj <- first_of_class(cfg$mic_object, "Seurat")
assay <- if ("RNA" %in% SeuratObject::Assays(obj)) "RNA" else "SCT"
counts <- LayerData(obj, assay = assay, layer = "counts")
md <- obj@meta.data
if (!all(colnames(counts) %in% rownames(md))) rownames(md) <- colnames(counts)  # cells are in the same order
md <- md[colnames(counts), ]
keep <- !is.na(md[[cfg$state_col]])
counts <- counts[, keep]; md <- md[keep, ]
rm(obj); invisible(gc())

# --- Donor phenotypes: all outcomes and covariates from the basic phenotype file
oc <- sapply(cfg$outcomes, `[[`, "column")
# Pathological AD = dichotomized NIA-Reagan (the paper's AD vs control grouping): the paper's ad_reagan
# (pheno_reagan, discovery) where present, else NIA-Reagan score 1-2 from the basic phenotypes
add_reagan <- function(pb, file) {
  pb$ad_reagan <- ifelse(is.na(pb$niareagansc), NA_integer_, as.integer(pb$niareagansc %in% 1:2))
  e <- new.env(); load(file, envir = e)
  v <- as.integer(as.logical(e$pheno$ad_reagan))[match(norm_id(pb$projid), norm_id(e$pheno$projid))]
  pb$ad_reagan <- ifelse(is.na(v), pb$ad_reagan, v)
  pb
}
pb <- add_reagan(readRDS(cfg$pheno_basic), cfg$pheno_reagan)
pheno <- pb[, c("projid", unname(oc), covariates)] %>% mutate(projid = norm_id(projid))

donors <- data.frame(projid = unique(norm_id(md[[cfg$donor_col]]))) %>% left_join(pheno, by = "projid")

# Groups for the MultiNicheNet contrasts: tau tertiles (middle left out) and pathological AD
tau <- donors[[oc[["tangles"]]]]
tert <- quantile(tau, c(1/3, 2/3), na.rm = TRUE)
donors$tau_group <- cut(tau, c(-Inf, tert, Inf), labels = c("Low", "Mid", "High"))
donors$ad_group <- c("CT", "AD")[donors[[oc[["adnc"]]]] + 1]

# --- SingleCellExperiment with syntactically valid names (multinichenetr requirement)
cd <- data.frame(sample_id = paste0("D", norm_id(md[[cfg$donor_col]])),
                 projid = norm_id(md[[cfg$donor_col]]),
                 celltype = make.names(as.character(md[[cfg$state_col]])),
                 row.names = colnames(counts))
cd <- cbind(cd, donors[match(cd$projid, donors$projid), setdiff(names(donors), "projid")])
sce <- SingleCellExperiment(assays = list(counts = counts), colData = cd)
sce <- alias_to_symbol_SCE(sce, "human") %>% makenames_SCE()
# Keep only genes with a count in some nucleus, as a sparse matrix: no step can use the others (expressed-gene rules,
# DE and ligand activity need counts), and the object is loaded by 04 and 08
if (!inherits(counts(sce), "dgCMatrix")) counts(sce) <- as(counts(sce), "CsparseMatrix")
nz <- Matrix::rowSums(counts(sce) != 0) > 0
sce <- sce[nz, ]
saveRDS(sce, file.path(cfg$output_dir, "sce_microglia.rds"))

# --- Nuclei per donor x state, and per-state summary
n_ds <- as.data.frame(table(sample_id = cd$sample_id, celltype = cd$celltype), stringsAsFactors = FALSE) %>%
  left_join(distinct(cd, sample_id, tau_group, ad_group), by = "sample_id")
write.table(n_ds, file.path(cfg$output_dir, "nuclei_per_donor_state.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

summ <- n_ds %>% group_by(celltype) %>% summarise(
  nuclei = sum(Freq),
  donors_any = sum(Freq > 0),
  donors_min5 = sum(Freq >= 5), donors_min10 = sum(Freq >= 10),
  median_per_donor = median(Freq[Freq > 0]),
  max_donor_share = max(Freq) / sum(Freq),
  AD_donors_min = sum(Freq >= cfg$min_cells & ad_group %in% "AD"),
  CT_donors_min = sum(Freq >= cfg$min_cells & ad_group %in% "CT"),
  AD_nuclei_share = sum(Freq[ad_group %in% "AD"]) / sum(Freq),
  tauHigh_donors_min = sum(Freq >= cfg$min_cells & tau_group %in% "High"),
  tauLow_donors_min = sum(Freq >= cfg$min_cells & tau_group %in% "Low"),
  .groups = "drop") %>% arrange(nuclei)
names(summ) <- sub("_min$", paste0("_min", cfg$min_cells), names(summ))
write.table(summ, file.path(cfg$output_dir, "state_donor_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
