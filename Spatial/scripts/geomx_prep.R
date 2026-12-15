#!/usr/bin/env Rscript
# GeoMx Whole Transcriptome Atlas processing and plaque-proximity contrasts for GSE306381
# (Figure 7d, Supplementary Figure S23d, Supplementary Table 26).
# Parses DCC and PKC files once, computes depth-matched log2 CPM contrasts and expression-matched nulls
# (results/geomx_plaque/gse306381_*.csv), and exports paired-donor inputs (work/geomx_prep/) for
# scripts/geomx_limma.R and scripts/geomx_stress.R.
#
# Usage, from Spatial/: Rscript scripts/geomx_prep.R

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(dplyr)
})
source("scripts/scipy_tests.R")

geo_dir  <- "work/gse306381"
degs_csv <- "data/green2024/degs.csv.gz"
out_pre  <- "results/geomx_plaque/gse306381"
prep_dir <- "work/geomx_prep"
dir.create(dirname(out_pre), showWarnings = FALSE, recursive = TRUE)
dir.create(prep_dir, showWarnings = FALSE, recursive = TRUE)

set.seed(0)
NNULL <- 1000L
NSIG  <- 20L
CORE  <- c("C1QA", "C1QB", "C1QC", "CSF1R", "TYROBP", "AIF1", "P2RY12", "CX3CR1")
PAIRS <- list(
  "SPP1-ITGA5+ITGB1"      = c("SPP1", "ITGA5+ITGB1"),
  "TGFB1-ACVR1B+TGFBR2"   = c("TGFB1", "ACVR1B+TGFBR2"),
  "C3-ITGAM+ITGB2"        = c("C3", "ITGAM+ITGB2"),
  "C3-ITGAX+ITGB2"        = c("C3", "ITGAX+ITGB2"),
  "Mic.12~Mic.13"         = c("CPM", "PTPRG+SPP1+TREM2"),
  "Mic.2-5~Mic.13"        = c("CX3CR1+P2RY12", "PTPRG+SPP1+TREM2"),
  "APOE-TREM2"            = c("APOE", "TREM2"),
  "SPP1-CD44"             = c("SPP1", "CD44"),
  "C3-ITGB2"              = c("C3", "ITGB2"),
  "C3-ITGAX"              = c("C3", "ITGAX"),
  "C3-C3AR1"              = c("C3", "C3AR1"),
  "C3-ITGAM"              = c("C3", "ITGAM"),
  "TGFB1-TGFBR2"          = c("TGFB1", "TGFBR2"),
  "NAMPT-ITGA5"           = c("NAMPT", "ITGA5"),
  "MIF-CD74"              = c("MIF", "CD74"),
  "MIF-CD44"              = c("MIF", "CD44")
)
OTHER <- list(
  astrocyte       = c("GFAP", "AQP4", "ALDH1L1", "SLC1A2"),
  neuron          = c("SNAP25", "SYT1", "NRGN", "RBFOX3"),
  oligodendrocyte = c("MBP", "PLP1", "MOBP"),
  endothelial     = c("CLDN5", "FLT1", "VWF")
)

# 1. Parse PKC probe-to-gene map and DCC counts
pkc_file <- Sys.glob(file.path(geo_dir, "*.pkc.gz"))[1]
pkc <- fromJSON(gzfile(pkc_file), simplifyDataFrame = FALSE)
rts_list <- lapply(pkc$Targets, function(t) {
  ids <- vapply(t$Probes, function(p) p$RTS_ID, character(1))
  data.frame(rts = ids, gene = t$DisplayName, cls = t$CodeClass, stringsAsFactors = FALSE)
})
rts_df <- rbindlist(rts_list)

dcc_files <- sort(Sys.glob(file.path(geo_dir, "raw", "*.dcc.gz")))
aligned <- integer(length(dcc_files))
counts_list <- vector("list", length(dcc_files))
gsms <- character(length(dcc_files))

for (i in seq_along(dcc_files)) {
  txt <- readLines(gzfile(dcc_files[i]), warn = FALSE)
  gsms[i] <- strsplit(basename(dcc_files[i]), "_")[[1]][1]
  al_line <- grep("^Aligned,", txt, value = TRUE)[1]
  aligned[i] <- as.integer(sub("^Aligned,", "", al_line))
  s1 <- which(txt == "<Code_Summary>")[1] + 1L
  s2 <- which(txt == "</Code_Summary>")[1] - 1L
  cs <- strsplit(txt[s1:s2], ",")
  counts_list[[i]] <- setNames(as.integer(vapply(cs, `[`, "", 2)), vapply(cs, `[`, "", 1))
}
names(aligned) <- gsms
all_rts <- sort(unique(unlist(lapply(counts_list, names))))
P <- matrix(0L, nrow = length(all_rts), ncol = length(gsms), dimnames = list(all_rts, gsms))
for (i in seq_along(gsms)) P[names(counts_list[[i]]), i] <- counts_list[[i]]

m_rts <- match(rownames(P), rts_df$rts)
cls_vec <- rts_df$cls[m_rts]
gene_vec <- rts_df$gene[m_rts]
neg <- P[which(cls_vec == "Negative01"), , drop = FALSE]
endog <- which(cls_vec == "Endogenous01")
X <- rowsum(P[endog, , drop = FALSE], group = gene_vec[endog])

# Parse GEO series matrix metadata
sm_lines <- grep("^!Sample_", readLines(gzfile(file.path(geo_dir, "GSE306381_series_matrix.txt.gz")), warn = FALSE), value = TRUE)
meta_cols <- list()
for (ln in sm_lines) {
  parts <- gsub('^"|"$', "", strsplit(ln, "\t")[[1]])
  key <- parts[1]; vals <- parts[-1]
  if (key == "!Sample_geo_accession") {
    meta_cols$gsm <- vals
  } else if (key == "!Sample_characteristics_ch1") {
    cname <- sub(":.*$", "", vals[1])
    meta_cols[[cname]] <- sub("^[^:]+: ", "", vals)
  }
}
M <- as.data.frame(meta_cols, stringsAsFactors = FALSE)
rownames(M) <- M$gsm; M$gsm <- NULL
donor_key <- apply(M[, c("age", "braak", "apoe", "pmd", "ph", "weight", "group")], 1, paste, collapse = "|")
M$donor <- sprintf("D%02d", as.integer(factor(donor_key, levels = unique(donor_key))) - 1L)
M$aligned <- aligned[rownames(M)]
M$gene_counts <- colSums(X[, rownames(M), drop = FALSE])
M$area <- as.numeric(M$area)
M$braak <- as.integer(M$braak)
neg_sub <- pmax(neg[, rownames(M), drop = FALSE], 1)
M$neg_geomean <- exp(colMeans(log(neg_sub)))
M$loq <- M$neg_geomean * exp(apply(log(neg_sub), 2, sd))^2
M$qc <- M$aligned >= 20000 & M$gene_counts >= 1000
write.csv(M, paste0(out_pre, "_aoi_meta.csv"))

M <- M[M$qc, , drop = FALSE]
X <- X[, rownames(M), drop = FALSE]

# 2. Expression, detection, and binomial depth-matching
lib_sz <- colSums(X)
cpm <- log2(1 + sweep(X, 2, lib_sz, "/") * 1e6)
q3_fac <- pmax(apply(X, 2, quantile, 0.75), 1)
q3 <- log2(1 + sweep(X, 2, q3_fac, "/") * mean(q3_fac))
det <- rowMeans(sweep(X, 2, M$loq, ">"))
DET <- names(det)[det >= 0.5]

# Depth matching: each AOI is binomially thinned to the median library size of its donor's P AOIs (or the donor's
# smallest AOI without P AOIs); smaller AOIs are kept. The published draws (numpy) are shipped in geomx_thinned/ and
# read below, so the depth-matched results match the paper. thin_counts() makes a new draw (e.g. for another dataset).
read_thinned <- function(file, X_mat) {
  Xt <- as.matrix(read.csv(file, row.names = 1, check.names = FALSE))
  if (!all(rownames(X_mat) %in% rownames(Xt)) || !all(colnames(X_mat) %in% colnames(Xt))) stop(file, " does not cover the counts")
  Xt[rownames(X_mat), colnames(X_mat), drop = FALSE]
}
thin_counts <- function(X_mat, M_df, seed) {
  set.seed(seed)
  Xt <- X_mat
  l_sz <- colSums(X_mat)
  for (dn in unique(M_df$donor)) {
    g <- rownames(M_df)[M_df$donor == dn]
    p_aois <- g[M_df[g, "treatment"] == "P"]
    tgt <- if (length(p_aois) > 0) median(l_sz[p_aois]) else min(l_sz[g])
    for (a in g) {
      if (l_sz[a] > tgt) Xt[, a] <- rbinom(nrow(X_mat), size = as.integer(X_mat[, a]), prob = tgt / l_sz[a])
    }
  }
  Xt
}

Xt <- read_thinned("geomx_thinned/gse306381_counts_thinned_all_aois.csv.gz", X)
cpm_t <- log2(1 + sweep(Xt, 2, colSums(Xt), "/") * 1e6)

# Summed complexes/marker sets (log2(1 + sum of linear CPM))
CX <- list(
  "ITGAM+ITGB2"      = c("ITGAM", "ITGB2"),
  "ITGAX+ITGB2"      = c("ITGAX", "ITGB2"),
  "ACVR1B+TGFBR2"    = c("ACVR1B", "TGFBR2"),
  "ITGA5+ITGB1"      = c("ITGA5", "ITGB1"),
  "PTPRG+SPP1+TREM2" = c("PTPRG", "SPP1", "TREM2"),
  "CX3CR1+P2RY12"    = c("CX3CR1", "P2RY12")
)
add_cx <- function(E) {
  add <- do.call(rbind, lapply(names(CX), function(nm) log2(1 + colSums(2^E[CX[[nm]], , drop = FALSE] - 1))))
  rownames(add) <- names(CX)
  rbind(E, add)
}
cpm <- add_cx(cpm); cpm_t <- add_cx(cpm_t); q3 <- add_cx(q3)

# Green et al. 2024 state signatures
degs <- fread(degs_csv)
best <- degs %>%
  filter(cell.type == "microglia", avg_log2FC > 0.4, p_val_adj < 0.05, pct.1 >= 0.15) %>%
  arrange(desc(avg_log2FC)) %>%
  distinct(gene, .keep_all = TRUE) %>%
  filter(gene %in% rownames(X), !(gene %in% CORE))

SIG <- list()
for (s in unique(best$state)) {
  gs <- best$gene[best$state == s]
  if (length(gs) >= 3) SIG[[paste("sig", s)]] <- head(gs, NSIG)
}
SIG[["sig microglial core"]] <- CORE
for (k in names(OTHER)) SIG[[paste("sig", k)]] <- OTHER[[k]]
MICG <- sort(intersect(best$gene, DET))
fwrite(data.frame(
  set = names(SIG),
  genes = vapply(SIG, paste, "", collapse = ", "),
  genes_detected = vapply(SIG, function(v) paste(intersect(v, DET), collapse = ", "), "")
), paste0(out_pre, "_signatures.csv"))
SIGD <- lapply(SIG, intersect, DET)

score_sigs <- function(E, sig = SIGD) {
  Z <- t(scale(t(E)))
  keep <- names(sig)[lengths(sig) >= 2]
  mat <- do.call(rbind, lapply(keep, function(k) colMeans(Z[intersect(sig[[k]], rownames(Z)), , drop = FALSE], na.rm = TRUE)))
  rownames(mat) <- keep
  mat
}

donor_means <- function(E) {
  df <- as.data.frame(t(E))
  df$donor <- M[rownames(df), "donor"]
  df$treatment <- M[rownames(df), "treatment"]
  df %>% group_by(donor, treatment) %>% summarise(across(everything(), mean), .groups = "drop")
}

full_donors <- names(Filter(function(tr) all(c("P", "PP", "A") %in% tr), split(M$treatment, M$donor)))

run_contrasts <- function(E, label) {
  dm <- donor_means(E)
  rows <- list()
  for (pair in list(c("P", "A"), c("PP", "A"), c("P", "PP"))) {
    a <- dm %>% filter(treatment == pair[1], donor %in% full_donors) %>% arrange(donor)
    b <- dm %>% filter(treatment == pair[2], donor %in% full_donors) %>% arrange(donor)
    for (g in rownames(E)) {
      v <- a[[g]] - b[[g]]
      v <- v[!is.na(v)]
      if (length(v) < 5 || all(v == 0)) next
      rows[[length(rows) + 1L]] <- data.frame(
        set = label, feature = g, contrast = paste(pair[1], "vs", pair[2]),
        n_donors = length(v), mean_diff = mean(v),
        donors_up = paste0(sum(v > 0), "/", length(v)),
        p = scipy_wilcoxon(v), stringsAsFactors = FALSE
      )
    }
  }
  R <- rbindlist(rows)
  R[, fdr := p.adjust(p, "BH"), by = contrast]
  R
}

genes_test <- sort(unique(c(unlist(PAIRS), CORE, unlist(OTHER), unlist(CX))))
genes_in <- intersect(genes_test, rownames(cpm))
fwrite(data.frame(
  gene = genes_test,
  detected_share = round(det[genes_test], 3),
  mean_counts = round(ifelse(genes_test %in% rownames(X), rowMeans(X[intersect(genes_test, rownames(X)), , drop = FALSE])[genes_test], NA), 1),
  mean_log2cpm = round(ifelse(genes_test %in% rownames(cpm), rowMeans(cpm[intersect(genes_test, rownames(cpm)), , drop = FALSE])[genes_test], NA), 2)
), paste0(out_pre, "_gene_detection.csv"))

RES <- rbindlist(list(
  run_contrasts(cpm[genes_in, , drop = FALSE], "gene (log2 CPM)"),
  run_contrasts(cpm_t[genes_in, , drop = FALSE], "gene (log2 CPM, depth-matched)"),
  run_contrasts(q3[genes_in, , drop = FALSE], "gene (log2 Q3)"),
  run_contrasts(score_sigs(cpm), "signature (log2 CPM)"),
  run_contrasts(score_sigs(cpm_t), "signature (log2 CPM, depth-matched)")
))
RES$detected_share <- det[RES$feature]
fwrite(RES, paste0(out_pre, "_contrasts.csv"))

grp_map <- M %>% group_by(donor) %>% summarise(group = first(group), .groups = "drop")
fwrite(donor_means(cpm_t[genes_in, , drop = FALSE]) %>% left_join(grp_map, by = "donor"),
       paste0(out_pre, "_donor_means_depthmatched.csv"))

# 3. Pair and signature scores vs expression-matched random genes
Z_det <- t(scale(t(cpm_t[DET, , drop = FALSE])))
dz <- donor_means(Z_det)
diff_mat <- lapply(c(P = "P", PP = "PP"), function(tr) {
  a <- dz %>% filter(treatment == tr, donor %in% full_donors) %>% arrange(donor)
  b <- dz %>% filter(treatment == "A", donor %in% full_donors) %>% arrange(donor)
  as.matrix(a[, DET, drop = FALSE]) - as.matrix(b[, DET, drop = FALSE])
})
dec <- cut(rowMeans(cpm_t[DET, , drop = FALSE]), breaks = unique(quantile(rowMeans(cpm_t[DET, , drop = FALSE]), seq(0, 1, 0.1))),
           include.lowest = TRUE, labels = FALSE)
names(dec) <- DET

SETS <- c(
  setNames(PAIRS, paste("pair", names(PAIRS))),
  setNames(as.list(sort(unique(unlist(PAIRS)))), paste("gene", sort(unique(unlist(PAIRS))))),
  SIGD
)
prows <- list()
for (nm in names(SETS)) {
  gs <- SETS[[nm]]
  miss <- setdiff(gs, DET)
  if ((startsWith(nm, "pair ") || startsWith(nm, "gene ")) && length(miss) > 0 || length(gs) - length(miss) < 1) {
    prows[[length(prows) + 1L]] <- data.frame(set = nm, note = paste("not detected in >= 50% of AOIs:", paste(miss, collapse = ", ")), stringsAsFactors = FALSE)
    next
  }
  gs <- intersect(gs, DET)
  for (nl_name in c("all detected genes", "microglia-enriched genes")) {
    pool <- if (nl_name == "all detected genes") DET else MICG
    cand <- lapply(gs, function(g) pool[dec[pool] == dec[[g]]])
    if (min(lengths(cand)) < 10) next
    draws <- lapply(cand, function(c_) sample(c_, NNULL, replace = TRUE))
    for (tr in c("P", "PP")) {
      obs <- rowMeans(diff_mat[[tr]][, gs, drop = FALSE])
      nul <- Reduce(`+`, lapply(draws, function(d_) diff_mat[[tr]][, d_, drop = FALSE])) / length(gs)
      ex <- obs - rowMeans(nul)
      nul_m <- colMeans(nul)
      prows[[length(prows) + 1L]] <- data.frame(
        set = nm, n_genes = length(gs), null = nl_name, contrast = paste(tr, "vs A"),
        n_donors = length(obs), set_diff = mean(obs), null_diff = mean(nul),
        z = (mean(obs) - mean(nul_m)) / sqrt(mean((nul_m - mean(nul_m))^2)),
        donors_above_null = paste0(sum(ex > 0), "/", length(ex)),
        p = scipy_wilcoxon(ex), stringsAsFactors = FALSE
      )
    }
  }
}
PR <- rbindlist(prows, fill = TRUE)
PR[!is.na(p), fdr := p.adjust(p, "BH"), by = .(null, contrast)]
fwrite(PR, paste0(out_pre, "_vs_null.csv"))

# 4. Group comparisons (AD vs CU-AP for P-A; AD vs Non-AD for A)
dm_all <- donor_means(rbind(score_sigs(cpm), cpm[genes_in, , drop = FALSE])) %>% left_join(grp_map, by = "donor")
grows <- list()
for (k in c(rownames(score_sigs(cpm)), genes_in)) {
  p_df <- dm_all %>% filter(treatment == "P") %>% select(donor, group, P = all_of(k))
  a_df <- dm_all %>% filter(treatment == "A") %>% select(donor, group, A = all_of(k))
  pa <- inner_join(p_df, a_df, by = c("donor", "group")) %>% mutate(diff = P - A)
  a_ad <- pa$diff[pa$group == "AD"]; a_cu <- pa$diff[pa$group == "CU-AP"]
  A_ad <- a_df$A[a_df$group == "AD"]; A_non <- a_df$A[a_df$group == "Non-AD"]
  grows[[length(grows) + 1L]] <- data.frame(
    feature = k, PminusA_AD = mean(a_ad), PminusA_CUAP = mean(a_cu),
    p_PminusA = if (length(a_cu) > 2) scipy_mannwhitneyu(a_ad, a_cu) else NA_real_,
    A_AD = mean(A_ad), A_nonAD = mean(A_non),
    p_A = if (length(A_non) > 2) scipy_mannwhitneyu(A_ad, A_non) else NA_real_,
    stringsAsFactors = FALSE
  )
}
fwrite(rbindlist(grows), paste0(out_pre, "_groups.csv"))

# 5. Export paired-donor inputs for scripts/geomx_limma.R and scripts/geomx_stress.R
M_pair <- M[M$donor %in% full_donors, , drop = FALSE]
X_pair <- X[, rownames(M_pair), drop = FALSE]
Xt_pair <- read_thinned("geomx_thinned/gse306381_counts_thinned_paired_donors.csv.gz", X_pair)
det_pair <- rowMeans(sweep(X_pair, 2, M_pair$loq, ">"))

write.csv(M_pair[, c("donor", "group", "treatment", "area", "Sex", "age", "braak", "apoe", "slide", "batch")],
          file.path(prep_dir, "meta.csv"))
write.csv(X_pair, gzfile(file.path(prep_dir, "counts.csv.gz")))
write.csv(Xt_pair, gzfile(file.path(prep_dir, "counts_thinned.csv.gz")))
write.csv(data.frame(det = det_pair, row.names = names(det_pair)), file.path(prep_dir, "detection.csv"))

# Green et al. 2024 state signatures (top 50 per state)
d50 <- degs %>% filter(cell.type == "microglia", p_val_adj < 0.05, avg_log2FC > 0.25) %>% arrange(desc(avg_log2FC))
top50 <- lapply(split(d50$gene, d50$state), head, 50)
sig_list <- c(
  setNames(top50[paste0("Mic.", 1:16)], paste0("Mic.", 1:16)),
  list("Mic.12-13 (lipid-associated)" = sort(unique(c(top50[["Mic.12"]], top50[["Mic.13"]]))),
       "Mic.2-5 (homeostatic)"        = sort(unique(unlist(top50[paste0("Mic.", 2:5)]))))
)
fwrite(rbindlist(lapply(names(sig_list), function(k) data.frame(set = k, gene = sig_list[[k]]))),
       file.path(prep_dir, "signatures.csv"))
fwrite(data.frame(gene = sort(unique(d50$gene))), file.path(prep_dir, "microglia_deg_pool.csv"))

invisible(file.copy("negative_controls/cellchat_lr_in_panel.csv", file.path(prep_dir, "lr46.csv"), overwrite = TRUE))
cc_mic <- rbindlist(list(
  fread("../output/tables/supp_table09_cellchat_AD.tsv")[, cond := "AD"],
  fread("../output/tables/supp_table10_cellchat_CT.tsv")[, cond := "CT"]
)) %>%
  filter(startsWith(source, "Mic."), startsWith(target, "Mic.")) %>%
  mutate(
    L = gsub("[() ]", "", sub(" - .*$", "", interaction_name_2)),
    R = gsub("[() ]", "", sub("^.* - ", "", interaction_name_2))
  ) %>%
  select(source, target, cond, prob, interaction_name_2, L, R)
fwrite(cc_mic, file.path(prep_dir, "cellchat_mic.csv.gz"))
