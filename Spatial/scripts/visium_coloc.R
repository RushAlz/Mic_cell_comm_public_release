# Visium neighbourhood co-localization and co-regulation baseline helpers (Figure 7b-c, Supplementary Table 25).
# Sourced by Spatial/spatial.Rmd from Spatial/: source("scripts/visium_coloc.R").

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(parallel)
})
source("scripts/scipy_tests.R")

CORE_GENES <- c("C1QA", "C1QB", "C1QC", "CSF1R", "TYROBP", "AIF1")

FIG7B_PAIRS <- list(
  "SPP1-CD44"      = list(L = "SPP1",                   R = "CD44"),
  "C3-ITGB2"       = list(L = "C3",                     R = "ITGB2"),
  "C3-C3AR1"       = list(L = "C3",                     R = "C3AR1"),
  "C3-ITGAX"       = list(L = "C3",                     R = "ITGAX"),
  "APOE-TREM2"     = list(L = "APOE",                   R = "TREM2"),
  "TGFB1-TGFBR2"   = list(L = "TGFB1",                  R = "TGFBR2"),
  "NAMPT-ITGA5"    = list(L = "NAMPT",                  R = "ITGA5"),
  "Mic.11~Mic.15"  = list(L = c("HSPH1", "DNAJB1", "NLRP1"), R = c("CD83", "CCL3", "CCL4")),
  "Mic.12~Mic.13"  = list(L = "CPM",                    R = c("PTPRG", "SPP1", "TREM2")),
  "Mic.2-5~Mic.13" = list(L = c("CX3CR1", "P2RY12"),    R = c("PTPRG", "SPP1", "TREM2"))
)

DAM_NONLR <- list(
  c("TREM2", "CD68"), c("SPP1", "APOC1"), c("ITGAX", "CD68"), c("C3AR1", "CD68"),
  c("ITGB2", "CD68"), c("TREM2", "APOC1"), c("SPP1", "CD68"), c("C3", "CD68"),
  c("C3", "APOC1"),   c("ITGAX", "APOC1"), c("TREM2", "CTSD"), c("SPP1", "CTSB"),
  c("C3", "CTSS"),    c("ITGB2", "CTSS")
)

# Map Visium spot barcodes to hex-grid array (row, col) coordinates
load_spatial_coords <- function(spots, work_dir = "work") {
  c_df <- fread(file.path(work_dir, "barcode_coords.csv"))
  bc <- sub("^.*_[A-D]1_", "", spots)
  idx <- match(bc, c_df$bc)
  data.frame(spot = spots, row = c_df$row[idx], col = c_df$col[idx], stringsAsFactors = FALSE)
}

# Microglia-enriched genes (the null pool): microglia carry >= min_share of the expected expression summed over the spots
# of the listed sections present in the counts (published microglia abundance x the state profile), and the gene
# reaches 0.05 in at least one myeloid state. Only the spot names of the count files are read.
get_microglia_enriched_genes <- function(work_dir = "work", res_dir = "results", sections = "sections.tsv", min_share = 0.5) {
  ref <- as.matrix(read.csv(file.path(work_dir, "reference", "micSplit.csv"), row.names = 1, check.names = FALSE))
  states <- grep("^(Mic\\.|Macrophage|Monocyte)", colnames(ref), value = TRUE)
  ts <- as.matrix(read.csv(file.path(res_dir, "cellsubtypeSignatures.csv.gz"), row.names = 1, check.names = FALSE))
  maj <- gsub("[0-9]+", "", colnames(ts))
  M <- sapply(unique(maj), function(k) rowMeans(ts[, maj == k, drop = FALSE]))
  pub <- as.data.frame(fread(file.path(res_dir, "spot_major_celltypes_published.tsv.gz")))
  rownames(pub) <- pub[[1]]
  oth <- setdiff(colnames(pub)[-1], c("Mic", "sample_section"))
  secs <- fread(sections)
  f1 <- file.path(work_dir, "sub", sprintf("%s_%s_noMT_spatial_counts_matrix.csv", secs[[1]][1], secs[[2]][1]))
  genes <- Reduce(intersect, list(rownames(ref), rownames(M), head(fread(f1, select = 1)[[1]], 1000)))
  hs_max <- apply(ref[genes, states, drop = FALSE], 1, max)
  W_tot <- 0; B_tot <- 0
  for (i in seq_len(nrow(secs))) {
    sn <- paste0(secs[[1]][i], "_", secs[[2]][i])
    spots <- names(fread(file.path(work_dir, "sub", paste0(sn, "_noMT_spatial_counts_matrix.csv")), nrows = 0))[-1]
    p <- pub[pub$sample_section == sn, , drop = FALSE]
    p <- p[rownames(p) %in% spots, , drop = FALSE]
    W_tot <- W_tot + sum(p$Mic)
    B_tot <- B_tot + as.numeric(colSums(as.matrix(p[, oth, drop = FALSE])) %*% t(M[genes, oth, drop = FALSE]))
  }
  share <- W_tot * hs_max / (W_tot * hs_max + B_tot)
  genes[!is.na(share) & share >= min_share & hs_max >= 0.05]
}

# Main cell type per gene from the single-nucleus reference
get_gene_cell_types <- function(work_dir = "work") {
  ref <- as.matrix(read.csv(file.path(work_dir, "reference", "micStatesClean.csv"), row.names = 1, check.names = FALSE))
  grp <- vapply(colnames(ref), function(c) {
    if (grepl("^(Mic\\.|Macrophages|Monocytes)", c)) return("myeloid")
    if (startsWith(c, "Ast")) return("astrocyte")
    if (startsWith(c, "End") || startsWith(c, "Per")) return("vascular")
    if (startsWith(c, "Ex"))  return("excitatory")
    if (startsWith(c, "In"))  return("inhibitory")
    if (startsWith(c, "Oli")) return("oligodendrocyte")
    if (startsWith(c, "Opc")) return("OPC")
    "other"
  }, character(1))
  avg <- sapply(sort(unique(grp), method = "radix"), function(k) rowMeans(ref[, grp == k, drop = FALSE]))
  setNames(colnames(avg)[max.col(avg, ties.method = "first")], rownames(avg))
}

# Sparse 7-spot hex-grid neighbourhood adjacency matrix (distance <= 1.01 in scaled hex coordinates)
build_nb_matrix <- function(pts) {
  d <- as.matrix(dist(pts))
  idx <- which(d <= 1.01, arr.ind = TRUE)
  sparseMatrix(i = idx[, 1], j = idx[, 2], x = 1, dims = c(nrow(pts), nrow(pts)))
}

# Load counts (spots x genes), UMI, layer and hex coordinates for one Visium section
load_section_counts <- function(ds, sec, meta_avey, mm_miyoshi, mx_miyoshi, mgenes,
                                extra_genes = character(), work_dir = "work", only_mk = FALSE) {
  if (ds == "Avey et al. 2025") {
    sp <- strsplit(sec, "/")[[1]]
    s <- sp[1]; n <- sp[2]
    read_sub <- function(sub) {
      dt <- fread(file.path(work_dir, sub, sprintf("%s_%s_noMT_spatial_counts_matrix.csv", s, n)))
      g <- dt[[1]]; mat <- t(as.matrix(dt[, -1, with = FALSE])); colnames(mat) <- g; mat
    }
    A <- read_sub("sub_mk")
    if (only_mk) Y <- A else {
      B <- read_sub("sub")
      spots <- intersect(rownames(A), rownames(B))
      Y <- cbind(A[spots, , drop = FALSE], B[spots, setdiff(colnames(B), colnames(A)), drop = FALSE])
    }

    miss <- setdiff(extra_genes, colnames(Y))
    full_rds <- file.path(work_dir, "full", sprintf("%s_%s.rds", s, n))
    if (length(miss) > 0) {
      if (!file.exists(full_rds)) stop(full_rds, " is missing: genes outside work/sub and work/sub_mk need the full counts (extract_full_counts_run)")
      fm <- readRDS(full_rds)
      keep_g <- intersect(miss, rownames(fm))
      if (length(keep_g) > 0) {
        key <- function(ix) sub("^.*_([A-D]1_)", "\\1", ix)
        m_idx <- match(key(rownames(Y)), key(colnames(fm)))
        Fmat <- matrix(0, nrow = nrow(Y), ncol = length(keep_g), dimnames = list(rownames(Y), keep_g))
        ok_m <- !is.na(m_idx)
        Fmat[ok_m, ] <- as.matrix(t(fm[keep_g, m_idx[ok_m], drop = FALSE]))
        Y <- cbind(Y, Fmat)
      }
    }
    xy <- load_spatial_coords(rownames(Y), work_dir)
    ok_xy <- !is.na(xy$row) & !is.na(xy$col)
    Y <- Y[ok_xy, , drop = FALSE]; xy <- xy[ok_xy, ]
    m_i <- match(rownames(Y), meta_avey$barcode)
    umi <- as.numeric(meta_avey$nUMI[m_i])
    ok <- is.finite(umi) & umi > 0
    Y <- Y[ok, , drop = FALSE]; xy <- xy[ok, ]; umi <- umi[ok]
    lay <- meta_avey$layer[m_i[ok]]; lay[is.na(lay)] <- "NA"
    pts <- cbind(xy$col * 0.5, xy$row * sqrt(3) / 2)
    return(list(Y = Y, umi = umi, lay = lay, pts = pts))
  }

  # Miyoshi et al. 2024
  ii <- which(mm_miyoshi$Sample == sec)
  m <- mm_miyoshi[ii, ]
  Y <- as.matrix(t(mx_miyoshi[, ii, drop = FALSE]))
  colnames(Y) <- mgenes
  lay <- as.character(m$annotation); lay[is.na(lay)] <- "NA"
  pts <- cbind(m$arr_col * 0.5, m$arr_row * sqrt(3) / 2)
  list(Y = Y, umi = as.numeric(m$nCount_Spatial), lay = lay, pts = pts)
}

# Null samplers of one section. like(): a random microglia-enriched gene from the expression decile of each gene (genes
# outside the pool by their rank in it). like_ct(): one of the 20 genes of the same main cell type closest in mean
# expression (positions as numpy searchsorted, left side).
make_samplers <- function(gmeans, pool_g, ct_map = NULL) {
  pool_v <- gmeans[pool_g]
  dec <- cut(pool_v, breaks = unique(quantile(pool_v, seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE)
  names(dec) <- pool_g
  members <- split(pool_g, dec)
  sv <- sort(pool_v)
  like <- function(gs) vapply(gs, function(g) {
    d <- if (g %in% pool_g) dec[[g]] else min(9, max(0, floor(sum(sv < gmeans[[g]]) * 10 / length(sv)))) + 1
    sample(members[[as.character(d)]], 1L)
  }, character(1), USE.NAMES = FALSE)
  like_ct <- NULL
  if (!is.null(ct_map)) {
    pos <- gmeans[gmeans > 0 & !(names(gmeans) %in% CORE_GENES)]
    gtype <- ifelse(names(pos) %in% names(ct_map), ct_map[names(pos)], "untyped")
    tpool <- lapply(split(pos, gtype), sort)
    like_ct <- function(gs) vapply(gs, function(g) {
      p_ <- tpool[[if (g %in% names(ct_map)) ct_map[[g]] else "untyped"]]
      k <- sum(p_ < gmeans[[g]])
      w <- setdiff(names(p_)[seq(max(0, k - 10) + 1, min(length(p_), k + 10))], g)
      sample(w, 1L)
    }, character(1), USE.NAMES = FALSE)
  }
  list(like = like, like_ct = like_ct)
}

# Runs fun over the jobs on n_cores forked workers (like Pool(8)); stops with the first failing section's error
run_jobs <- function(jobs, fun, n_cores) {
  res <- mclapply(jobs, fun, mc.cores = n_cores, mc.preschedule = FALSE)
  bad <- which(vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1)))
  if (length(bad)) stop("section ", jobs[[bad[1]]]$sec, " failed: ", if (is.null(res[[bad[1]]])) "worker died" else as.character(res[[bad[1]]]))
  res
}

# Build orthonormal basis U for covariates: intercept, microglial core score, log neighbourhood UMI, and layer
make_residualizer <- function(agg, aumi, lay) {
  sc_vec <- function(gs) {
    gs <- intersect(gs, colnames(agg))
    log1p(1e4 * rowSums(agg[, gs, drop = FALSE]) / aumi)
  }
  lay_mm <- if (length(unique(lay)) > 1) model.matrix(~ 0 + factor(lay)) else matrix(1, nrow(agg), 1)
  Z <- cbind(1, sc_vec(CORE_GENES), log(aumi), lay_mm)
  sv <- svd(Z)
  U <- sv$u[, sv$d > sv$d[1] * 1e-10, drop = FALSE]
  cache <- new.env(parent = emptyenv())

  res_fn <- function(gs) {
    key <- paste(sort(gs), collapse = "+")
    if (!exists(key, envir = cache, inherits = FALSE)) {
      r <- rank(sc_vec(gs), ties.method = "average")
      r <- r - as.numeric(U %*% crossprod(U, r))
      r <- (r - mean(r)) / sqrt(mean((r - mean(r))^2))
      assign(key, r, envir = cache)
    }
    get(key, envir = cache, inherits = FALSE)
  }
  list(sc = sc_vec, res = res_fn, cor = function(a, b) mean(res_fn(a) * res_fn(b)))
}

# Run neighbourhood co-localization across all 77 Avey + 39 Miyoshi sections
run_coloc_all_pairs <- function(out_prefix, lr_master = NULL, only_pairs = NULL,
                                n_null = 300L, n_cores = 8L, work_dir = "work") {
  pairs <- list()
  for (nm in names(FIG7B_PAIRS)) pairs[[paste0("fig7b||", nm)]] <- c(list(kind = "fig7b", name = nm), FIG7B_PAIRS[[nm]])

  ext <- !is.null(lr_master) && nzchar(lr_master)
  if (ext) {
    lr <- fread(lr_master)
    setnames(lr, c("ligand_genes", "receptor_genes"), c("L", "R"))
    for (i in seq_len(nrow(lr))) {
      pairs[[paste0("cellchat||", lr$interaction_name[i])]] <- list(
        kind = "cellchat", name = lr$interaction_name[i],
        L = strsplit(lr$L[i], "\\+")[[1]], R = strsplit(lr$R[i], "\\+")[[1]]
      )
    }
  } else {
    lr <- fread("negative_controls/cellchat_lr_in_panel.csv")
    for (i in seq_len(nrow(lr))) {
      nm <- paste0(lr$L[i], "-", lr$R[i])
      pairs[[paste0("cellchat||", nm)]] <- list(
        kind = "cellchat", name = nm,
        L = strsplit(lr$L[i], "\\+")[[1]], R = strsplit(lr$R[i], "\\+")[[1]]
      )
    }
  }

  # Non-cognate controls: random ligand x receptor combinations of the L-R list that are not CellChat partners and share
  # no gene. The 200 of the extended run are the published draw (numpy default_rng(1)), shipped as a file; the 60 of
  # the panel run are drawn here.
  if (ext) {
    nc <- fread("negative_controls/noncognate_pairs.csv")
  } else {
    set.seed(1)
    cog <- paste(lr$L, lr$R, sep = "||")
    Ls <- sort(unique(lr$L)); Rs <- sort(unique(lr$R))
    nc <- list()
    while (length(nc) < 60) {
      a <- sample(Ls, 1); b <- sample(Rs, 1)
      if (paste(a, b, sep = "||") %in% cog || length(intersect(strsplit(a, "\\+")[[1]], strsplit(b, "\\+")[[1]]))) next
      nc[[length(nc) + 1L]] <- data.table(name = paste0(a, "-", b), L = a, R = b)
    }
    nc <- unique(rbindlist(nc))
  }
  for (i in seq_len(nrow(nc))) {
    pairs[[paste0("noncognate||", nc$name[i])]] <- list(kind = "noncognate", name = nc$name[i],
                                                        L = strsplit(nc$L[i], "\\+")[[1]], R = strsplit(nc$R[i], "\\+")[[1]])
  }
  for (p in DAM_NONLR) {
    pairs[[paste0("DAM_nonLR||", p[1], "~", p[2])]] <- list(kind = "DAM_nonLR", name = paste0(p[1], "~", p[2]), L = p[1], R = p[2])
  }

  extra_genes <- sort(unique(unlist(lapply(pairs, function(p) c(p$L, p$R)))))
  if (!is.null(only_pairs)) {
    pairs <- Filter(function(p) p$name %in% only_pairs, pairs)
  }

  micg <- get_microglia_enriched_genes(work_dir)
  ct_map <- if (ext) get_gene_cell_types(work_dir) else NULL
  meta_avey <- fread(file.path(work_dir, "spot_layers.csv.gz"))

  m_dir <- file.path(work_dir, "miyoshi2024")
  mpre <- if (ext) "counts_lr" else "counts_sel"
  mx <- readMM(file.path(m_dir, paste0(mpre, ".mtx")))
  mgenes <- readLines(file.path(m_dir, paste0(mpre, "_genes.txt")), warn = FALSE)
  mspots <- readLines(file.path(m_dir, "counts_sel_spots.txt"), warn = FALSE)
  mm <- fread(file.path(m_dir, "spots_meta.csv.gz"))
  mm <- mm[match(mspots, mm$spot), ]

  secs <- fread("sections.tsv")
  dxs <- fread(file.path(m_dir, "adds_patient_data.tsv"))
  m_samples <- unique(mm$Sample)
  jobs <- c(
    lapply(seq_len(nrow(secs)), function(i) list(ds = "Avey et al. 2025", sec = paste0(secs[[1]][i], "/", secs[[2]][i]), donor = secs[[1]][i], dx = "", seed = 1000L + i)),
    lapply(seq_along(m_samples), function(i) {
      smp <- m_samples[i]
      dx <- dxs$Diagnosis[match(smp, dxs$Seq.ID)]
      list(ds = "Miyoshi et al. 2024", sec = smp, donor = smp, dx = ifelse(is.na(dx), "", dx), seed = 2000L + i)
    })
  )

  test_one <- function(job) {
    dat <- load_section_counts(job$ds, job$sec, meta_avey, mm, mx, mgenes, if (ext) extra_genes else character(), work_dir)
    nb <- build_nb_matrix(dat$pts)
    agg <- as.matrix(nb %*% dat$Y)
    aumi <- as.numeric(nb %*% dat$umi)
    rz <- make_residualizer(agg, aumi, dat$lay)

    gmeans <- colMeans(dat$Y)
    pool_g <- names(gmeans)[names(gmeans) %in% micg & !(names(gmeans) %in% CORE_GENES) & gmeans > 0]
    smp <- make_samplers(gmeans, pool_g, ct_map)
    like <- smp$like; like_ct <- smp$like_ct
    set.seed(job$seed)

    rows <- list()
    for (p in pairs) {
      fa <- intersect(p$L, colnames(dat$Y))
      fb <- intersect(p$R, colnames(dat$Y))
      if (!length(fa) || !length(fb)) next
      r_obs <- rz$cor(fa, fb)
      nl <- numeric(n_null)
      for (i in seq_len(n_null)) {
        a_ <- like(fa); b_ <- like(fb)
        while (length(intersect(a_, b_)) > 0) b_ <- like(fb)
        nl[i] <- rz$cor(a_, b_)
      }
      nl_sd <- sqrt(mean((nl - mean(nl))^2))
      row <- data.frame(
        dataset = job$ds, section = job$sec, donor = job$donor, diagnosis = job$dx,
        pair = p$name, kind = p$kind, ligand = paste(p$L, collapse = "+"), receptor = paste(p$R, collapse = "+"),
        ligand_used = paste(fa, collapse = "+"), receptor_used = paste(fb, collapse = "+"),
        r = r_obs, null_mean = mean(nl), null_sd = nl_sd,
        percentile = mean(nl < r_obs), z = (r_obs - mean(nl)) / nl_sd, stringsAsFactors = FALSE
      )
      if (ext && length(intersect(fa, fb)) == 0) {
        nc <- numeric(n_null)
        for (i in seq_len(n_null)) {
          a_ <- like_ct(fa); b_ <- like_ct(fb)
          while (length(intersect(a_, b_)) > 0) b_ <- like_ct(fb)
          nc[i] <- rz$cor(a_, b_)
        }
        nc_sd <- sqrt(mean((nc - mean(nc))^2))
        row$ligand_type <- paste(ifelse(fa %in% names(ct_map), ct_map[fa], "untyped"), collapse = "+")
        row$receptor_type <- paste(ifelse(fb %in% names(ct_map), ct_map[fb], "untyped"), collapse = "+")
        row$null_ct_mean <- mean(nc); row$null_ct_sd <- nc_sd; row$z_ct <- (r_obs - mean(nc)) / nc_sd
      } else if (ext) {
        row$ligand_type <- NA_character_; row$receptor_type <- NA_character_
        row$null_ct_mean <- NA_real_; row$null_ct_sd <- NA_real_; row$z_ct <- NA_real_
      }
      rows[[length(rows) + 1L]] <- row
    }
    rbindlist(rows, fill = TRUE)
  }

  R <- rbindlist(run_jobs(jobs, test_one, n_cores), fill = TRUE)
  dir.create(dirname(out_prefix), showWarnings = FALSE, recursive = TRUE)
  fwrite(R, paste0(out_prefix, "_sections.csv"))

  # Summarize per dataset, kind, pair
  has_ct <- "z_ct" %in% names(R)
  S <- R %>%
    group_by(dataset, kind, pair) %>%
    group_modify(function(g, key) {
      d <- g %>% group_by(donor) %>% summarise(z = mean(z), z_ct = if (has_ct) mean(z_ct) else NA_real_, .groups = "drop")
      p_d <- scipy_wilcoxon(d$z)
      out <- tibble(
        ligand = g$ligand[1], receptor = g$receptor[1],
        genes_used = paste0(g$ligand_used[1], " | ", g$receptor_used[1]),
        r_median = median(g$r, na.rm = TRUE),
        z_median_sections = median(g$z, na.rm = TRUE),
        sections_above = paste0(sum(g$z > 0, na.rm = TRUE), "/", nrow(g)),
        z_median_donors = median(d$z, na.rm = TRUE),
        donors_above = paste0(sum(d$z > 0, na.rm = TRUE), "/", nrow(d)),
        p_donors = p_d
      )
      if (has_ct && !all(is.na(g$z_ct))) {
        out$ligand_type <- g$ligand_type[1]; out$receptor_type <- g$receptor_type[1]
        out$z_ct_median_sections <- median(g$z_ct, na.rm = TRUE)
        out$sections_above_ct <- paste0(sum(g$z_ct > 0, na.rm = TRUE), "/", nrow(g))
        out$donors_above_ct <- paste0(sum(d$z_ct > 0, na.rm = TRUE), "/", nrow(d))
        out$p_donors_ct <- scipy_wilcoxon(d$z_ct)
      }
      out
    }) %>%
    ungroup() %>%
    group_by(dataset, kind) %>%
    mutate(fdr = p.adjust(p_donors, "BH"),
           fdr_ct = if ("p_donors_ct" %in% names(.)) p.adjust(p_donors_ct, "BH") else NULL) %>%
    ungroup()
  S <- S[order(match(paste(S$dataset, S$kind, S$pair), unique(paste(R$dataset, R$kind, R$pair)))), ]
  fwrite(S, paste0(out_prefix, "_summary.csv"))
  invisible(list(sections = R, summary = S))
}

# Export spot-level neighbourhood scores and unadjusted expression for Figure 7c example section
export_coloc_maps <- function(out_csv, sec = "B17078/3",
                              pairs = list(c("C3", "ITGB2"), c("SPP1", "CD44"), c("APOE", "TREM2"), c("C3", "ITGAX")),
                              work_dir = "work") {
  meta_avey <- fread(file.path(work_dir, "spot_layers.csv.gz"))
  dat <- load_section_counts("Avey et al. 2025", sec, meta_avey, NULL, NULL, NULL, work_dir = work_dir, only_mk = TRUE)
  nb <- build_nb_matrix(dat$pts)
  agg <- as.matrix(nb %*% dat$Y); aumi <- as.numeric(nb %*% dat$umi)
  rz <- make_residualizer(agg, aumi, dat$lay)

  O <- data.frame(section = sec, x = dat$pts[, 1], y = -dat$pts[, 2], layer = dat$lay, stringsAsFactors = FALSE)
  for (p in pairs) {
    a <- rz$res(p[1]); b <- rz$res(p[2])
    O[[p[1]]] <- a; O[[p[2]]] <- b
    O[[paste0("both_", p[1], "_", p[2])]] <- (a > quantile(a, 0.8)) & (b > quantile(b, 0.8))
  }
  for (g in unique(unlist(pairs))) {
    O[[paste0("expr_", g)]] <- log1p(1e4 * dat$Y[, g] / dat$umi)
  }
  fwrite(O, out_csv)
}

# Export observed r and 300 null draws for one section (Figure 7c histograms)
export_coloc_null <- function(out_csv, sec, pairs, n_null = 300L, work_dir = "work") {
  meta_avey <- fread(file.path(work_dir, "spot_layers.csv.gz"))
  extra_g <- unique(unlist(strsplit(pairs, "-")))
  dat <- load_section_counts("Avey et al. 2025", sec, meta_avey, NULL, NULL, NULL, extra_genes = extra_g, work_dir = work_dir)
  nb <- build_nb_matrix(dat$pts)
  agg <- as.matrix(nb %*% dat$Y); aumi <- as.numeric(nb %*% dat$umi)
  rz <- make_residualizer(agg, aumi, dat$lay)

  micg <- get_microglia_enriched_genes(work_dir)
  gmeans <- colMeans(dat$Y)
  pool_g <- micg[micg %in% names(gmeans) & !(micg %in% CORE_GENES)]  # genes with zero mean included, as the original
  like <- make_samplers(gmeans, pool_g)$like
  set.seed(0)
  like1 <- function(g) like(g)

  rows <- list()
  for (p in pairs) {
    lr <- strsplit(p, "-")[[1]]
    rows[[length(rows) + 1L]] <- data.frame(pair = p, kind = "observed", r = rz$cor(lr[1], lr[2]), stringsAsFactors = FALSE)
    r_null <- numeric(n_null)
    for (i in seq_len(n_null)) {
      a_ <- like1(lr[1]); b_ <- like1(lr[2])
      while (a_ == b_) b_ <- like1(lr[2])
      r_null[i] <- rz$cor(a_, b_)
    }
    rows[[length(rows) + 1L]] <- data.frame(pair = p, kind = "null", r = r_null, stringsAsFactors = FALSE)
  }
  fwrite(rbindlist(rows), out_csv)
}

# Co-regulation baseline using Lopes et al. 2025 microglial co-expression modules
run_module_baseline <- function(out_prefix, n_null = 300L, n_cores = 8L, work_dir = "work") {
  lr_fig7b <- list(
    "C3-C3AR1"             = list(L = "C3",    R = "C3AR1"),
    "C3-(ITGAM+ITGB2)"     = list(L = "C3",    R = c("ITGAM", "ITGB2")),
    "TGFB1-(ACVR1B+TGFBR2)"= list(L = "TGFB1", R = c("ACVR1B", "TGFBR2")),
    "SPP1-(ITGA5+ITGB1)"   = list(L = "SPP1",  R = c("ITGA5", "ITGB1")),
    "SPP1-CD44"            = list(L = "SPP1",  R = "CD44"),
    "APOE-TREM2"           = list(L = "APOE",  R = "TREM2"),
    "C3-(ITGAX+ITGB2)"     = list(L = "C3",    R = c("ITGAX", "ITGB2"))
  )

  m_dir <- file.path(work_dir, "miyoshi2024")
  mgenes <- readLines(file.path(m_dir, "counts_sel_genes.txt"), warn = FALSE)
  micg <- get_microglia_enriched_genes(work_dir)
  mod_df <- fread("negative_controls/mic_modules_lopes2025.csv") %>%
    distinct(gene_name, .keep_all = TRUE) %>%
    filter(gene_name %in% mgenes)
  mod_map <- setNames(mod_df$module_assignment, mod_df$gene_name)

  mic_mod <- mod_map[names(mod_map) %in% micg & !(names(mod_map) %in% CORE_GENES)]
  mod_sz <- table(mic_mod)
  mic_mod <- mic_mod[mic_mod %in% names(mod_sz)[mod_sz >= 5]]

  set.seed(7)
  pairs <- list()
  add_pair <- function(kind, a, b) {
    k1 <- paste0(kind, "||", a, "~", b); k2 <- paste0(kind, "||", b, "~", a)
    if (a != b && is.null(pairs[[k1]]) && is.null(pairs[[k2]])) {
      pairs[[k1]] <<- list(kind = kind, name = paste0(a, "~", b), L = a, R = b)
    }
  }

  by_mod <- split(names(mic_mod), mic_mod)
  mods <- sort(names(by_mod))
  w <- vapply(mods, function(m) length(by_mod[[m]]) * (length(by_mod[[m]]) - 1) / 2, numeric(1))
  w <- w / sum(w)
  while (sum(vapply(pairs, function(x) x$kind == "same_module", logical(1))) < 500) {
    m <- sample(mods, 1, prob = w)
    ab <- sample(by_mod[[m]], 2)
    add_pair("same_module", ab[1], ab[2])
  }
  mg_names <- names(mic_mod)
  while (sum(vapply(pairs, function(x) x$kind == "diff_module", logical(1))) < 500) {
    ab <- sample(mg_names, 2)
    if (mic_mod[[ab[1]]] != mic_mod[[ab[2]]]) add_pair("diff_module", ab[1], ab[2])
  }
  for (nm in names(lr_fig7b)) {
    l <- lr_fig7b[[nm]]$L; r <- lr_fig7b[[nm]]$R
    ml <- unique(na.omit(mod_map[l])); mr <- unique(na.omit(mod_map[r]))
    A <- setdiff(names(mic_mod)[mic_mod %in% ml], c(l, r))
    B <- setdiff(names(mic_mod)[mic_mod %in% mr], c(l, r))
    cand <- expand.grid(a = A, b = B, stringsAsFactors = FALSE) %>% filter(a != b)
    if (nrow(cand) > 0) {
      take <- sample(seq_len(nrow(cand)), min(60L, nrow(cand)))
      for (i in take) add_pair(paste0("lr_modules:", nm), cand$a[i], cand$b[i])
    }
    pairs[[paste0("fig7b||", nm)]] <- list(kind = "fig7b", name = nm, L = l, R = r)
  }

  dir.create(dirname(out_prefix), showWarnings = FALSE, recursive = TRUE)
  fwrite(rbindlist(lapply(pairs, function(p) data.frame(
    kind = p$kind, pair = p$name,
    gene_a = paste(p$L, collapse = "+"), gene_b = paste(p$R, collapse = "+"),
    module_a = paste(ifelse(is.na(mod_map[p$L]), "None", mod_map[p$L]), collapse = "+"),
    module_b = paste(ifelse(is.na(mod_map[p$R]), "None", mod_map[p$R]), collapse = "+"),
    stringsAsFactors = FALSE
  ))), paste0(out_prefix, "_pairs.csv"))

  # Run on the same 77 Avey + 39 Miyoshi sections with both nulls
  ct_map <- get_gene_cell_types(work_dir)
  meta_avey <- fread(file.path(work_dir, "spot_layers.csv.gz"))
  mx <- readMM(file.path(m_dir, "counts_sel.mtx"))
  mspots <- readLines(file.path(m_dir, "counts_sel_spots.txt"), warn = FALSE)
  mm <- fread(file.path(m_dir, "spots_meta.csv.gz"))[match(mspots, fread(file.path(m_dir, "spots_meta.csv.gz"))$spot), ]
  secs <- fread("sections.tsv")
  dxs <- fread(file.path(m_dir, "adds_patient_data.tsv"))
  m_samples <- unique(mm$Sample)
  jobs <- c(
    lapply(seq_len(nrow(secs)), function(i) list(ds = "Avey et al. 2025", sec = paste0(secs[[1]][i], "/", secs[[2]][i]), donor = secs[[1]][i], dx = "", seed = 1000L + i)),
    lapply(seq_along(m_samples), function(i) {
      smp <- m_samples[i]; dx <- dxs$Diagnosis[match(smp, dxs$Seq.ID)]
      list(ds = "Miyoshi et al. 2024", sec = smp, donor = smp, dx = ifelse(is.na(dx), "", dx), seed = 2000L + i)
    })
  )

  test_one <- function(job) {
    dat <- load_section_counts(job$ds, job$sec, meta_avey, mm, mx, mgenes, work_dir = work_dir)
    nb <- build_nb_matrix(dat$pts)
    agg <- as.matrix(nb %*% dat$Y); aumi <- as.numeric(nb %*% dat$umi)
    rz <- make_residualizer(agg, aumi, dat$lay)

    gmeans <- colMeans(dat$Y)
    pool_g <- names(gmeans)[names(gmeans) %in% micg & !(names(gmeans) %in% CORE_GENES) & gmeans > 0]
    smp <- make_samplers(gmeans, pool_g, ct_map)
    like <- smp$like; like_ct <- smp$like_ct
    set.seed(job$seed)

    rows <- list()
    for (p in pairs) {
      fa <- p$L[p$L %in% colnames(dat$Y) & gmeans[p$L] > 0]
      fb <- p$R[p$R %in% colnames(dat$Y) & gmeans[p$R] > 0]
      if (!length(fa) || !length(fb)) next
      r_obs <- rz$cor(fa, fb)
      nl <- numeric(n_null); nc <- numeric(n_null)
      for (i in seq_len(n_null)) {
        a_ <- like(fa); b_ <- like(fb); while (length(intersect(a_, b_)) > 0) b_ <- like(fb); nl[i] <- rz$cor(a_, b_)
        a_ <- like_ct(fa); b_ <- like_ct(fb); while (length(intersect(a_, b_)) > 0) b_ <- like_ct(fb); nc[i] <- rz$cor(a_, b_)
      }
      rows[[length(rows) + 1L]] <- data.frame(
        dataset = job$ds, section = job$sec, donor = job$donor, diagnosis = job$dx,
        kind = p$kind, pair = p$name, gene_a = paste(fa, collapse = "+"), gene_b = paste(fb, collapse = "+"),
        r = r_obs,
        z = (r_obs - mean(nl)) / sqrt(mean((nl - mean(nl))^2)),
        z_ct = (r_obs - mean(nc)) / sqrt(mean((nc - mean(nc))^2)),
        stringsAsFactors = FALSE
      )
    }
    rbindlist(rows)
  }

  R <- rbindlist(run_jobs(jobs, test_one, n_cores))
  fwrite(R, paste0(out_prefix, "_sections.csv"))
  S_don <- R %>% group_by(dataset, kind, pair, donor) %>% summarise(z = mean(z), z_ct = mean(z_ct), .groups = "drop") %>%
    group_by(dataset, kind, pair) %>% summarise(z_donors = median(z), z_ct_donors = median(z_ct), donors = n(), .groups = "drop")
  S_sec <- R %>% group_by(dataset, kind, pair) %>% summarise(z_sections = median(z), z_ct_sections = median(z_ct), .groups = "drop")
  fwrite(left_join(S_don, S_sec, by = c("dataset", "kind", "pair")), paste0(out_prefix, "_summary.csv"))
}
