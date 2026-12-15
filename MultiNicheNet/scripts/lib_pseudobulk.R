# Helpers shared by the MultiNicheNet scripts: donor pseudobulks, an edgeR QL test of one (continuous)
# covariate adjusted for the others, CellChat interactions as gene pairs, and the analysis modes.

# Sum counts per donor for one state; donors with >= min_cells nuclei and complete `vars`
pseudobulk <- function(sce, state, vars, min_cells) {
  s <- sce[, sce$celltype == state]
  n <- table(s$sample_id)
  donors <- names(n)[n >= min_cells]
  cd <- as.data.frame(SummarizedExperiment::colData(s)) %>% dplyr::distinct(sample_id, .keep_all = TRUE)
  cd <- cd[match(donors, cd$sample_id), c("sample_id", vars)]
  cd <- cd[complete.cases(cd), ]
  s <- s[, s$sample_id %in% cd$sample_id]
  f <- factor(s$sample_id, levels = cd$sample_id)
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1, dims = c(length(f), nlevels(f)))
  list(counts = as.matrix(SingleCellExperiment::counts(s) %*% ind), donors = cd, n_nuclei = as.vector(table(f)))
}

# edgeR quasi-likelihood test of `coef` in ~ vars, on `genes` (default: edgeR's filterByExpr, which keeps
# few genes with the small pseudobulks of rare states, so pass MultiNicheNet's expressed genes instead)
edger_coef <- function(pb, vars, coef, genes = NULL) {
  design <- model.matrix(reformulate(vars), data = pb$donors)
  y <- edgeR::DGEList(pb$counts)
  keep <- if (is.null(genes)) edgeR::filterByExpr(y, design) else rownames(y) %in% genes
  y <- edgeR::normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  y <- edgeR::estimateDisp(y, design)
  tt <- edgeR::topTags(edgeR::glmQLFTest(edgeR::glmQLFit(y, design), coef = coef), n = Inf)$table
  data.frame(gene = rownames(tt), logFC = tt$logFC, logCPM = tt$logCPM, p_val = tt$PValue, p_adj = tt$FDR)
}

# CellChat interaction names -> gene-level (ligand gene, receptor subunit) pairs, syntactic names
cellchat_gene_pairs <- function(lr_genes_file, interactions) {
  read.delim(lr_genes_file) %>% dplyr::filter(interaction_name %in% interactions) %>%
    tidyr::separate_rows(ligand_genes, sep = ";") %>% tidyr::separate_rows(receptor_genes, sep = ";") %>%
    dplyr::transmute(interaction_name, ligand = make.names(ligand_genes), receptor = make.names(receptor_genes))
}

# Modes of 04_key_pairs.R with display names: MultiNicheNet group contrasts, one edgeR model per continuous
# outcome, and the tangles robustness check. Outcome of each mode: outcome_of_mode().
analysis_modes <- function(cfg) {
  cont <- Filter(function(o) o$family == "gaussian", cfg$outcomes)
  grp <- cfg$mnn_contrasts[setdiff(names(cfg$mnn_contrasts), c("tau", "ad"))]
  c(tau = paste(cfg$outcomes$tangles$name, "tertile (MultiNicheNet)"),
    ad = paste(cfg$outcomes$adnc$name, "vs control (MultiNicheNet)"),
    sapply(grp, function(g) sprintf("%s, %s (MultiNicheNet)", cfg$outcomes[[g$outcome]]$name, g$label)),
    setNames(paste(sapply(cont, `[[`, "name"), "(continuous)"), names(cont)),
    tangles_min10 = paste(cfg$outcomes$tangles$name, "(continuous, >= 10 nuclei)"))
}
outcome_of_mode <- function(mode) ifelse(mode == "tau" | mode == "tangles_min10", "tangles",
                                         ifelse(mode == "ad", "adnc", sub("_grp$", "", mode)))  # <outcome>_grp: group contrast
