# Shared setup for generating the figures and tables of the manuscript.
# Sourced by the analysis reports (Discovery/, Replication/, Robustness/, MultiNicheNet/, Spatial/, Cross_pathology/)
# from their own folder: source("../setup.R"). Tables and figures are written to output/ at the repository root.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(data.table)
})
options(stringsAsFactors = FALSE, dplyr.summarise.inform = FALSE, pbapply.pb = "none")
select <- dplyr::select  # MASS/Seurat dependencies mask dplyr::select

# Paths, relative to the repository root or to a folder one level below it (e.g. Discovery/)
repo_dir        <- if (file.exists("setup.R")) "." else ".."
data_dir        <- file.path(repo_dir, "data")
disc_dir        <- paste0(data_dir, "/discovery_results/")
seurat_rdata    <- file.path(data_dir, "snrna_discovery", "myeloid_seurat.Rdata")
pheno_rdata     <- file.path(data_dir, "phenotypes", "snrna_phenotypes.Rdata")
pheno_basic_rds <- file.path(data_dir, "phenotypes", "rosmap_basic_phenotypes.rds")
rep_mic_dir     <- paste0(data_dir, "/snrna_replication/")
regressions_R   <- file.path(repo_dir, "Discovery", "run_regressions_v5_adjcov.R")

fig_out_dir <- file.path(repo_dir, "output", "figures")
tbl_out_dir <- file.path(repo_dir, "output", "tables")
dir.create(fig_out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tbl_out_dir, showWarnings = FALSE, recursive = TRUE)

out_file <- function(name) {
  f <- if (grepl("^(table1|supp_table)", name)) file.path(tbl_out_dir, name) else file.path(fig_out_dir, name)
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)  # e.g. output/figures/data/
  f
}
save_tsv   <- function(df, name) fwrite(as.data.frame(df), out_file(name), sep = "\t")
read_table <- function(name) read.delim(file.path(tbl_out_dir, name), check.names = FALSE)

# cairo needs XQuartz on macOS; there Quartz's PDF device stands in (it also draws the delta, minus and >= signs)
if (Sys.info()[["sysname"]] == "Darwin") {
  cairo_pdf <- function(filename, width = 7, height = 7, ...) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
  }
}

# Plots drawn outside an explicit pdf() (e.g. by CellChat while computing) go to a null device, not Rplots.pdf
if (!interactive() && dev.cur() == 1) pdf(NULL)

# Colours
ad_ct_cols <- c(AD = "#D55E00", CT = "#0072B2")

# Discovery Seurat object with the phenotypes joined
load_seurat_with_pheno <- function() {
  load(seurat_rdata) # seurat_obj_437p
  load(pheno_rdata)  # pheno
  correct_barcode <- colnames(seurat_obj_437p[['SCT']])
  rownames(seurat_obj_437p@meta.data) <- correct_barcode
  pheno_filt <- pheno[, c("projid", "age_bl", "age_death", "msex", "apoe_genotype", "apoe_any4", "cogdx", "cogdx_3grp",
                          "cogdx_3gp", "cogng_demog_slope", "cogng_path_slope", "tangles_sqrt", "amyloid_sqrt", "gpath",
                          "tdp_cs_6reg", "ad_dementia_status", "cog_impairment_status", "ad_reagan")]
  projids_seurat <- unique(seurat_obj_437p@meta.data$projid)
  pheno_437 <- pheno_filt %>% filter(projid %in% projids_seurat)
  seurat_obj_437p@meta.data$projid <- as.character(seurat_obj_437p@meta.data$projid)
  pheno_437$projid <- as.character(pheno_437$projid)
  seurat_obj_437p@meta.data <- seurat_obj_437p@meta.data %>% left_join(pheno_437, by = "projid")
  rownames(seurat_obj_437p@meta.data) <- correct_barcode # left_join drops the row names
  seurat_obj_437p
}


# State colours and order
cellGroups_colorMap = c(
  "Macrophages" = "#E41A1C",
  "Mic.1" = "#377EB8",
  "Mic.10" = "#4DAF4A",
  "Mic.11" = "#984EA3",
  "Mic.12" = "#F29403",
  "Mic.13" = "#F781BF",
  "Mic.14" = "#BC9DCC",
  "Mic.15" = "#A65628",
  "Mic.16" = "#54B0E4",
  "Mic.2" = "#222F75",
  "Mic.3" = "#1B9E77",
  "Mic.4" = "#B2DF8A",
  "Mic.5" = "#E3BE00",
  "Mic.6" = "#FB9A99",
  "Mic.7" = "#E7298A",
  "Mic.8" = "#910241",
  "Mic.9" = "#00CDD1",
  "Monocytes" = "#A6CEE3"
)
# Outcome-group colours, shared by every figure that colours traits by group (Figures 5a and 6, S16, S20)
outcome_group_cols <- c(Vascular = "#1f78b4", Pathology = "#d95f02", Cognition = "#298c8c", Genetics = "#6a3d9a")
# Natural state order (Mic.1, Mic.2, ..., Mic.16, Macrophages, Monocytes), used in every figure
state_levels <- c(paste0("Mic.", 1:16), "Macrophages", "Monocytes")

# Heatmaps in natural state order
natural_order <- function(x) c(intersect(state_levels, x), setdiff(x, state_levels))
# Reorder the state rows and/or columns of a ComplexHeatmap object (e.g. from netVisual_heatmap or
# netAnalysis_signalingRole_heatmap); annotations follow the new order. Row clustering is switched off.
order_states <- function(ht, rows = TRUE, cols = TRUE) {
  cn <- colnames(ht@matrix); rn <- rownames(ht@matrix)
  if (cols && any(cn %in% state_levels)) { ht@column_order <- match(natural_order(cn), cn); ht@column_dend_param$cluster <- FALSE }
  if (rows && any(rn %in% state_levels)) { ht@row_order <- match(natural_order(rn), rn); ht@row_dend_param$cluster <- FALSE }
  ht
}
# NMF pattern heatmaps (as drawn by identifyCommunicationPatterns: cell groups x patterns and pathways x patterns,
# Spectral scale) from the pattern contributions, with the cell groups in natural order
draw_pattern_heatmaps <- function(pat, cell_title = "Cell patterns", sig_title = "Communication patterns") {
  wide <- function(d, r) { m <- tapply(d$Contribution, list(as.character(d[[r]]), as.character(d$Pattern)), sum); m[is.na(m)] <- 0; m }
  cw <- wide(pat$cell, "CellGroup"); cw <- cw[natural_order(rownames(cw)), , drop = FALSE]
  sw <- wide(pat$signaling, "Signaling"); lv <- levels(pat$signaling$Signaling); sw <- sw[lv[lv %in% rownames(sw)], , drop = FALSE]
  col <- circlize::colorRamp2(seq(0, 1, length.out = 11), rev(RColorBrewer::brewer.pal(11, "Spectral")))
  sc <- cellGroups_colorMap[rownames(cw)]
  h1 <- Heatmap(cw, name = "Contribution", col = col, cluster_rows = FALSE, cluster_columns = FALSE, column_title = cell_title,
                row_names_side = "left", row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
                left_annotation = rowAnnotation(state = rownames(cw), col = list(state = sc), show_legend = FALSE,
                                                show_annotation_name = FALSE, simple_anno_size = unit(2, "mm")),
                width = unit(3, "cm"), height = unit(0.42 * nrow(cw), "cm"))
  h2 <- Heatmap(sw, name = "Contribution ", col = col, cluster_rows = FALSE, cluster_columns = FALSE, column_title = sig_title,
                show_heatmap_legend = FALSE, row_names_gp = gpar(fontsize = 6), column_names_gp = gpar(fontsize = 8),
                width = unit(3, "cm"), height = unit(0.21 * nrow(sw), "cm"))
  grid.newpage(); pushViewport(viewport(layout = grid.layout(1, 2)))
  pushViewport(viewport(layout.pos.col = 1)); draw(h1, newpage = FALSE); upViewport()
  pushViewport(viewport(layout.pos.col = 2)); draw(h2, newpage = FALSE); upViewport(); upViewport()
}

# River plots
# NMF pattern names, as in the Results text (the number of each pattern matched to its states).
pattern_names <- list(
  all = list(outgoing = c("Homeostatic-interferon signaling microglia", "Stress-adapted lipid-regulatory microglia",
                          "Activated inflammatory and lipid-associated microglial output", "Peripheral myeloid cell signaling"),
             incoming = c("Homeostatic-reactive redox microglia", "Peripheral monocyte communication",
                          "Stress-responsive surveilling microglia", "Activated inflammatory and lipid-associated myeloid cells")),
  AD  = list(outgoing = c("Homeostatic-interferon", "Stress-adapted lipid-regulatory",
                          "Inflammatory and lipid-associated microglial outgoing", "Monocyte-associated"),
             incoming = c("Homeostatic-reactive redox", "Monocyte-associated", "Stress-interferon-responsive surveillance",
                          "Inflammatory and lipid-associated myeloid")),
  CT  = list(outgoing = c("Homeostatic interferon", "Stress-response", "Homeostatic phagocytosis", "Monocyte-associated",
                          "Reactive-redox and lipid-associated inflammatory", "Reactive-proliferative"),
             incoming = c("Homeostatic-reactive inflammatory redox interferon", "Monocyte-associated",
                          "Stress-responsive proliferative surveillance", "Inflammatory, lipid-associated, and phagocytic myeloid")))
# CellChat's netAnalysis_river for one NMF pattern solution, with the populations, patterns and pathways ordered
# by their main pattern. Returns the plot and the three orders (reused by river_mirrored).
alluvial_wrapper <- function(cellchat_obj, 
                             pattern_name, 
                             slot_name,
                             pattern_color_map = NULL,
                             cellGroup_order = NULL,
                             pattern_order = NULL,
                             signal_order = NULL,
                             cutoff_value) {
  
  res.pattern <- methods::slot(cellchat_obj, slot_name)$pattern[[pattern_name]]
  data1 = res.pattern$pattern$cell
  data2 = res.pattern$pattern$signaling
  
  pat_df <- data1 %>%
    group_by(CellGroup) %>%
    slice_max(Contribution, n = 1, with_ties = T) %>% 
    arrange(Pattern) %>%
    group_by(Pattern) %>%
    arrange(CellGroup, .by_group = T)
  
  if(is.null(cellGroup_order)){
    cellGroup_order = pat_df$CellGroup
  }
  
  if(is.null(pattern_order)){
    pattern_order = pat_df$Pattern
  }
  
  if(is.null(pattern_color_map)){
    pattern_color_map = setNames(
      RColorBrewer::brewer.pal(n = length(unique(pattern_order)), 
                               name = "Set3"), 
      unique(pattern_order))
  }

  cellchat_obj@netP$pattern[[pattern_name]]$pattern$cell$CellGroup <-
    factor(
      cellchat_obj@netP$pattern[[pattern_name]]$pattern$cell$CellGroup,
      levels = cellGroup_order
    )
  
  sig_df <- data2 %>%
    group_by(Signaling) %>%
    slice_max(Contribution, n = 1, with_ties = T) %>% 
    arrange(Pattern) %>%
    group_by(Pattern) %>%
    arrange(desc(Contribution), .by_group = T)  # highest contributor first within each pattern
  
  if(is.null(signal_order)){
    signal_order = sig_df$Signaling
  }
  
  cellchat_obj@netP$pattern[[pattern_name]]$pattern$signaling$Signaling <-
    factor(
      cellchat_obj@netP$pattern[[pattern_name]]$pattern$signaling$Signaling,
      levels = signal_order
    )
  
  return(
    list(
      plot = netAnalysis_river(
        cellchat_obj,
        slot.name = slot_name,
        pattern = pattern_name,
        color.use = cellGroups_colorMap,
        color.use.pattern = pattern_color_map,
        cutoff = cutoff_value,
        font.size = 1.9,
        font.size.title = 12,
        do.order = FALSE  
      ),
      cellGroup_order = cellGroup_order,
      pattern_order = pattern_order,
      signal_order = signal_order
    )
  )
  
}

# Figure 2c: one river plot, outgoing patterns on the left, incoming on the right, myeloid populations in the centre.
# Same data and cutoff as netAnalysis_river (contributions below the cutoff set to 0; orders from alluvial_wrapper).
# Pathways are coloured by their main pattern; a pathway box's opacity is its contribution to that pattern (0.4 to 1).
# heads: the two side headings (e.g. two pattern solutions of one direction side by side); a side's names may be NULL
fig2_title <- theme(plot.title = element_text(size = 9.5, face = "plain", hjust = 0.5, margin = margin(b = 4)))  # river plot title
river_mirrored <- function(out, inc, cell_order, cutoff = 0.4, title = NULL, txt = 2.3, sig_txt = 1.75, wrap = 20,
                           label_gap = 0.0145, heads = c("Outgoing (secreting cells)", "Incoming (target cells)")) {
  cell_order <- as.character(cell_order)  # a factor would index the heights by level number, not by name
  keep <- function(d) d %>% mutate(Contribution = ifelse(Contribution < cutoff, 0, Contribution)) %>% filter(Contribution > 0)
  side <- lapply(list(out = out, inc = inc), function(s) { s$cl <- keep(s$cell); s$sg <- keep(s$signaling); s })
  share <- function(cl) { v <- tapply(cl$Contribution, factor(cl$CellGroup, cell_order), sum); v[is.na(v)] <- 0; v / sum(v) }
  Hc <- (share(side$out$cl) + share(side$inc$cl)) / 2
  cell_order <- cell_order[Hc[cell_order] > 0]
  stack_y <- function(h) { top <- 1 - c(0, cumsum(h))[seq_along(h)]; data.frame(y1 = top, y0 = top - h) }
  sc <- data.frame(name = cell_order, stack_y(Hc[cell_order]))
  place <- function(df, a, a_ord, b, b_ord, sa, sb) {  # flow positions (widths wa, wb) inside both strata, ordered by the other side
    df <- df[order(match(df[[a]], a_ord), match(df[[b]], b_ord)), ]
    df$a1 <- sa$y1[match(df[[a]], sa$name)] - ave(df$wa, df[[a]], FUN = function(v) c(0, cumsum(v))[seq_along(v)]); df$a0 <- df$a1 - df$wa
    df <- df[order(match(df[[b]], b_ord), match(df[[a]], a_ord)), ]
    df$b1 <- sb$y1[match(df[[b]], sb$name)] - ave(df$wb, df[[b]], FUN = function(v) c(0, cumsum(v))[seq_along(v)]); df$b0 <- df$b1 - df$wb
    df
  }
  spread <- function(y, gap, lo = 0, hi = 1) {  # keep order, move apart only as needed (y in top-to-bottom order)
    n <- length(y); for (i in seq_len(n)[-1]) y[i] <- min(y[i], y[i - 1] - gap)
    if (y[n] < lo) { y[n] <- lo; for (i in rev(seq_len(n - 1))) y[i] <- max(y[i], y[i + 1] + gap) }
    pmin(y, hi)
  }
  op <- function(v) 0.2 + 0.8 * (pmin(v, 1) - cutoff) / (1 - cutoff)  # opacity: contribution cutoff..1 -> 0.2..1
  ink <- function(fill) { v <- grDevices::col2rgb(fill); ifelse(0.299 * v[1, ] + 0.587 * v[2, ] + 0.114 * v[3, ] < 140, "white", "black") }
  Wd <- c(cell = 0.5, pat = 0.78, sig = 0.26)
  X <- c(sig_out = 1, pat_out = 2.05, cell = 3.1, pat_in = 4.15, sig_in = 5.2)
  geo <- function(s, sgn) {  # sgn -1: left (outgoing), +1: right (incoming)
    cl <- s$cl %>% mutate(CellGroup = as.character(CellGroup), Pattern = as.character(Pattern)) %>% filter(CellGroup %in% cell_order)
    pats <- intersect(levels(factor(s$cell$Pattern)), unique(cl$Pattern)); cells <- intersect(cell_order, unique(cl$CellGroup))
    hc <- setNames(as.numeric(Hc[cells]), cells)
    ctot <- tapply(cl$Contribution, cl$CellGroup, sum)
    fl1 <- cl %>% mutate(wa = Contribution / as.numeric(ctot[CellGroup]) * hc[CellGroup])  # a population's ribbons fill its box
    f <- 1 / sum(hc)                                     # pattern ends scaled so the column fills the height (1 unless a population is missing)
    fl1$wb <- fl1$wa * f
    kp <- tapply(fl1$wb, factor(fl1$Pattern, pats), sum)  # pattern height: sum of the flows reaching it
    sp <- data.frame(name = pats, stack_y(kp))
    sg <- s$sg %>% mutate(Signaling = as.character(Signaling), Pattern = as.character(Pattern)) %>% filter(Pattern %in% pats)
    sig_order <- intersect(as.character(s$sig_order), unique(sg$Signaling)); hs <- 1 / length(sig_order)  # equal pathway heights
    ptot <- tapply(sg$Contribution, sg$Pattern, sum); stot <- tapply(sg$Contribution, sg$Signaling, sum)
    sg$wa <- sg$Contribution / as.numeric(ptot[sg$Pattern]) * kp[sg$Pattern]  # pattern end: pattern height split by contributions
    sg$wb <- hs * sg$Contribution / as.numeric(stot[sg$Signaling])              # pathway end: box split if two patterns
    ss <- data.frame(name = sig_order, stack_y(rep(hs, length(sig_order))))
    xc <- X[["cell"]] + sgn * Wd[["cell"]] / 2; xp <- X[[if (sgn < 0) "pat_out" else "pat_in"]]; xs <- X[[if (sgn < 0) "sig_out" else "sig_in"]]
    f1 <- place(fl1, "CellGroup", cell_order, "Pattern", pats, sc, sp); f1$xa <- xc; f1$xb <- xp - sgn * Wd[["pat"]] / 2
    f2 <- place(sg, "Pattern", pats, "Signaling", sig_order, sp, ss); f2$xa <- xp + sgn * Wd[["pat"]] / 2; f2$xb <- xs - sgn * Wd[["sig"]] / 2
    cols <- c("Pattern", "a0", "a1", "b0", "b1", "xa", "xb")
    main <- sg %>% group_by(Signaling) %>% slice_max(Contribution, n = 1, with_ties = FALSE) %>% ungroup()
    # pathway labels: same order as the boxes, spread to avoid overlap; elbow leaders from the box edge
    yc <- (ss$y0 + ss$y1) / 2; yl <- spread(yc, label_gap); xe <- xs + sgn * Wd[["sig"]] / 2
    lead <- do.call(rbind, lapply(seq_along(yc), function(i) data.frame(id = i, x = xe + sgn * c(0, 0.05, 0.15, 0.19), y = c(yc[i], yc[i], yl[i], yl[i]))))
    list(fl = rbind(f1[, cols], f2[, cols]) %>% mutate(fill = unname(s$cols[Pattern])),
         bx = rbind(transform(sp, x = xp, w = Wd[["pat"]], fill = unname(s$cols[name]), alpha = 1),
                    transform(ss, x = xs, w = Wd[["sig"]], fill = unname(s$cols[main$Pattern[match(name, main$Signaling)]]),
                              alpha = op(main$Contribution[match(name, main$Signaling)]))),
         plab = data.frame(x = xp, y = (sp$y0 + sp$y1) / 2, colour = ink(s$cols[sp$name]),
                           lab = if (is.null(s$names)) sp$name else
                             paste0(sp$name, "\n", sapply(s$names[match(sp$name, paste("Pattern", seq_along(s$names)))], function(z) paste(strwrap(z, wrap), collapse = "\n")))),
         slab = data.frame(x = xe + sgn * 0.21, y = yl, name = ss$name), lead = lead, hj = if (sgn < 0) 1 else 0)
  }
  L <- geo(side$out, -1); R <- geo(side$inc, 1)
  fl <- rbind(L$fl, R$fl)
  ribbon <- function(i) {
    t <- seq(0, 1, length.out = 40); s <- t * t * (3 - 2 * t); r <- fl[i, ]; x <- r$xa + (r$xb - r$xa) * t
    data.frame(id = i, fill = r$fill, x = c(x, rev(x)), y = c(r$a1 + (r$b1 - r$a1) * s, rev(r$a0 + (r$b0 - r$a0) * s)))
  }
  rb <- do.call(rbind, lapply(seq_len(nrow(fl)), ribbon))
  bx <- rbind(transform(sc, x = X[["cell"]], w = Wd[["cell"]], fill = unname(cellGroups_colorMap[name]), alpha = 1), L$bx, R$bx)
  key <- data.frame(v = c(cutoff, (cutoff + 1) / 2, 1)); key$x <- X[["sig_in"]] - 0.306 + (seq_len(3) - 1) * 0.3
  ky <- -0.0495  # opacity key row
  ggplot() +
    geom_polygon(data = rb, aes(x, y, group = id), fill = rb$fill, alpha = 0.45, colour = NA) +
    geom_rect(data = bx, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y0, ymax = y1), fill = bx$fill, alpha = bx$alpha, colour = "white", linewidth = 0.2) +
    geom_rect(data = key, aes(xmin = x - 0.05, xmax = x + 0.05, ymin = ky - 0.008, ymax = ky + 0.008), fill = "grey35", alpha = op(key$v)) +  # opacity key
    geom_text(data = key, aes(x + 0.07, ky, label = format(v, nsmall = 1)), size = sig_txt, hjust = 0) +
    annotate("text", x = key$x[1] - 0.09, y = ky, label = "Pathway contribution", size = sig_txt, hjust = 1) +
    geom_text(data = sc, aes(X[["cell"]], (y0 + y1) / 2, label = name), size = txt, colour = ink(cellGroups_colorMap[sc$name])) +
    geom_text(data = L$plab, aes(x, y, label = lab), size = txt, lineheight = 0.9, colour = L$plab$colour) +
    geom_text(data = R$plab, aes(x, y, label = lab), size = txt, lineheight = 0.9, colour = R$plab$colour) +
    geom_path(data = L$lead, aes(x, y, group = id), linewidth = 0.15, colour = "grey50") +
    geom_path(data = R$lead, aes(x, y, group = id), linewidth = 0.15, colour = "grey50") +
    geom_text(data = L$slab, aes(x, y, label = name), size = sig_txt, hjust = 1) +
    geom_text(data = R$slab, aes(x, y, label = name), size = sig_txt, hjust = 0) +
    annotate("text", x = X, y = -0.0157, label = c("Signaling pathways", "Patterns", "Myeloid populations", "Patterns", "Signaling pathways"),
             size = txt + 0.6, colour = "grey30") +
    annotate("text", x = c(mean(X[c("sig_out", "pat_out")]), mean(X[c("pat_in", "sig_in")])), y = 1.0235, size = (txt + 1) * 0.9, fontface = "bold",
             label = heads) +
    coord_cartesian(xlim = c(X[["sig_out"]] - 0.72, X[["sig_in"]] + 0.72), ylim = c(-0.095, 1.05) - 0.0213, expand = FALSE, clip = "off") +
    labs(title = title) + theme_void() + fig2_title
}

# fig5_lr: Figure 5b for the links of the associations of a (links_5b of the fig5 chunk, with their group). Left: log2(AD/CT) of each
# L-R pair's communication probability summed over all links (the ranking of lr_top; colour = the change; diamond =
# inferred only in AD, square = only in CT). Right: the same change within each group of links (colour) and the number of significant
# links behind it, AD + CT (size); no dot = no link in that group.
fig5_lr <- function(comm, lr_top, pseudo, links, text_size = 8.8) {
  lev <- lr_top %>% arrange(log2fc) %>% pull(interaction_name_2)
  top <- lr_top %>% mutate(pair = factor(interaction_name_2, lev),
                           inferred = ifelse(CT == 0, "AD only", ifelse(AD == 0, "CT only", "AD and CT")))
  g <- comm %>% filter(interaction_name %in% lr_top$interaction_name) %>%
    inner_join(links, by = c("source", "target")) %>%
    group_by(interaction_name_2, group) %>%
    summarise(AD = sum(prob.original[dataset == "AD"]), CT = sum(prob.original[dataset == "CT"]), n = n(), .groups = "drop") %>%
    mutate(log2fc = log2((AD + pseudo) / (CT + pseudo)), pair = factor(interaction_name_2, lev),
           group = factor(group, levels(links$group)))
  lim <- max(abs(c(g$log2fc, top$log2fc)))
  fill_lr <- scale_fill_gradient2(low = "#2a78d6", mid = "white", high = "#CB454A", limits = c(-lim, lim), name = "log2(AD / CT)",
                                  guide = guide_colourbar(display = "rectangles"))  # one legend for both parts; a raster bar is drawn upside down by the quartz PDF device
  th <- theme_bw(base_size = 11) + theme(axis.text = element_text(size = text_size), panel.grid.minor = element_blank(),
                                         legend.title = element_text(size = 10, face = "bold"), legend.text = element_text(size = 10))
  a <- ggplot(top, aes(log2fc, pair)) + geom_vline(xintercept = 0, colour = "grey50") +
    geom_segment(aes(x = 0, xend = log2fc, yend = pair), colour = "grey75") +
    geom_point(aes(shape = inferred, fill = log2fc), size = 4.6, colour = "grey30") + fill_lr +
    scale_shape_manual(values = c("AD only" = 23, "AD and CT" = 21, "CT only" = 22), name = "Inferred in") +
    guides(shape = guide_legend(override.aes = list(fill = "grey85"))) +
    labs(x = sprintf("log2(AD / CT), all %d cell pairs", nrow(links)), y = NULL) + th
  b <- ggplot(g, aes(group, pair)) + geom_point(aes(size = n, fill = log2fc), shape = 21, colour = "grey30") + fill_lr +
    scale_size_area(max_size = 7.5, name = "Significant links\n(AD + CT)") + scale_y_discrete(drop = FALSE) +
    labs(x = "Links of the associations in a", y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  a + b + plot_layout(widths = c(1, 1), guides = "collect")
}

# e: replicated associations (discovery FDR < 0.05, P < 0.05 in the same direction in >= 1 cohort) by cohort; colour =
# signed -log10 P in the cohort (sign: same (+) or opposite (-) direction as in discovery); dot = replicated there
fig6_heatmap <- function(comps, text_size = 8.8, x_size = 7) {
  d <- bind_rows(lapply(names(comps), function(k) as.data.frame(comps[[k]]) %>% mutate(cohort = k))) %>% filter(disc_signif) %>%
    group_by(assoc_key) %>% filter(any(replicated)) %>% ungroup() %>%
    mutate(pair = gsub("_", " → ", predictor), z = sign(coef_disc_plot) * signlogP_repl,  # > 0: same direction as discovery
           trait = recode(outcome_label, "Pathological AD" = "Path. AD", "PHFtau tangle density" = "Tangles", "Amyloid-β load" = "Amyloid",
                          "Global AD burden" = "Global AD", "Cerebral amyloid angiopathy" = "CAA"))
  traits <- c("Global AD", "Path. AD", "Amyloid", "Tangles", "CAA")  # trait order of the columns
  d$trait <- factor(d$trait, traits)
  ord <- d %>% group_by(trait, pair) %>% summarise(n = sum(replicated), m = mean(z), .groups = "drop") %>% arrange(trait, -n, -m)
  d <- d %>% mutate(x = factor(paste(trait, pair), paste(ord$trait, ord$pair)), cohort = factor(cohort, c("Diversity", "MIT", "CUIMC2")))
  lim <- max(abs(d$z), na.rm = TRUE)
  ggplot(d, aes(x, cohort, fill = z)) + geom_tile(colour = "white", linewidth = 0.4) +
    geom_point(data = d %>% filter(replicated), size = 1.1, colour = "black", show.legend = FALSE) +
    facet_grid(~ trait, scales = "free_x", space = "free_x") +
    scale_x_discrete(labels = setNames(d$pair, d$x)) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = expression(bold("Signed" ~ -log[10] ~ bolditalic(P) ~ "(+, same direction)")),
                         guide = guide_colourbar(display = "rectangles", theme = theme(legend.title.position = "left",  # title vertical, beside the bar
                           legend.title = element_text(angle = 90, hjust = 0.5, vjust = 1), legend.key.height = unit(60, "pt"),
                           legend.key.width = unit(6, "pt")))) +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = x_size), axis.text.y = element_text(size = text_size),  # as Figure 5a's columns
          panel.grid = element_blank(), panel.spacing = unit(2, "pt"), strip.background = element_rect(fill = "grey90", colour = NA),
          strip.text = element_text(size = text_size - 0.8, margin = margin(2, 0, 2, 0)), legend.title = element_text(size = 9, face = "bold"),
          legend.text = element_text(size = text_size - 1), legend.margin = margin(0, 0, 0, 2), legend.box.spacing = unit(4, "pt"))
}

# Bar values of a netAnalysis_signalingRole_heatmap (not in its matrix), saved for Supplementary Figures
# S4, S11 and S14: panel, kind (row = pathway, col = state), i (pathways in heatmap order, states in natural order), name, value
# (top: total strength per state; right: CellChat's -1/log(row sum)). Written by the supp_fig04 chunk (Discovery/cellchat_discovery_allcells.Rmd) and the supp_fig11 and supp_fig14 chunks (Discovery/cellchat_discovery_ADvsCT.Rmd).
role_bars <- function(ht, panel) {
  top <- as.vector(ht@top_annotation@anno_list[[1]]@fun@var_env$value)  # stored as a one-column matrix
  right <- as.vector(ht@right_annotation@anno_list[[1]]@fun@var_env$value)
  m <- ht@matrix
  names(top) <- colnames(m); names(right) <- rownames(m)
  st <- natural_order(colnames(m))
  rbind(data.frame(panel = panel, kind = "row", i = seq_along(right), name = names(right), value = unname(right)),
        data.frame(panel = panel, kind = "col", i = seq_along(st), name = st, value = unname(top[st])))
}
