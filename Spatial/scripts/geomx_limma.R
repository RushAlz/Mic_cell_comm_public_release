# Donor-level (pseudobulk) limma-voom of plaque-contacting (P), periplaque (PP) and plaque-free (A) IBA1+ AOIs,
# GSE306381, 27 donors with all three AOI types. Paired design: ~ donor + type.
# Gene sets: camera (competitive, inter-gene correlation estimated), fry (self-contained) and an expression-matched
# random-set null on the moderated t. L-R pairs: pair score = mean t of ligand and receptor (subunits averaged) vs
# random expression-matched pairs and vs non-cognate L x R combinations.
# Usage, from Spatial/: Rscript scripts/geomx_limma.R <tag>  (e.g. lenient_clean)
#   main: universe = pseudobulk count > summed negative-probe LOQ (geomean x geoSD^2) in >= 50% of donor x type samples
#   thinned: main universe, depth-thinned counts; lenient: universe = count > summed negative-probe geomean in >= 50%
#   *_clean: ribosomal and mitochondrial genes and canonical markers of neighbouring cell types dropped from the state
#   signatures. The analysis of the paper uses lenient_clean (results/lenient_clean/).
suppressMessages({library(limma); library(edgeR)})
args <- commandArgs(TRUE); tag <- if (length(args) >= 1) args[1] else "lenient_clean"; TH <- grepl("thinned", tag)
set.seed(42); NNULL <- 10000
O <- file.path("results/geomx_limma", tag); dir.create(O, recursive = TRUE, showWarnings = FALSE)
M <- read.csv("work/geomx_prep/meta.csv", row.names = 1)
X <- as.matrix(read.csv(paste0("work/geomx_prep/", if (TH) "counts_thinned" else "counts", ".csv.gz"), row.names = 1, check.names = FALSE))[, rownames(M)]
AM <- read.csv("results/geomx_plaque/gse306381_aoi_meta.csv", row.names = 1)[rownames(M), ]
loq <- if (grepl("lenient", tag)) AM$neg_geomean else AM$loq

# pseudobulk: sum AOIs per donor x type
key <- paste(M$donor, M$treatment, sep = "|")
PB <- t(rowsum(t(X), key)); LQ <- tapply(loq, key, sum)[colnames(PB)]
S <- data.frame(row.names = colnames(PB), donor = sub("\\|.*", "", colnames(PB)), type = factor(sub(".*\\|", "", colnames(PB)), c("A", "PP", "P")))
S$group <- M$group[match(S$donor, M$donor)]
# universe: pseudobulk count above summed negative-probe LOQ in >= 50% of the 81 donor x type samples
detpb <- rowMeans(sweep(PB, 2, LQ, ">"))
U <- names(detpb)[detpb >= 0.5]
if (TH) U <- readRDS(file.path("results/geomx_limma", if (grepl("lenient", tag)) "lenient_clean" else "main", "universe.rds"))$U  # same genes as the run on unthinned counts (run it first)
y <- DGEList(PB[U, ]); y <- calcNormFactors(y, method = "TMM")
des <- model.matrix(~ 0 + factor(S$donor) + S$type); colnames(des) <- c(levels(factor(S$donor)), "PP", "P")
v <- voom(y, des); fit <- lmFit(v, des)
ct <- makeContrasts(P_vs_A = P, PP_vs_A = PP, P_vs_PP = P - PP, levels = des)
f2 <- eBayes(contrasts.fit(fit, ct))
tt <- lapply(colnames(ct), function(k) { r <- topTable(f2, k, n = Inf, sort.by = "none"); r$gene <- rownames(r); r$contrast <- k; r })
names(tt) <- colnames(ct)
# donors higher in the first type (per-donor difference of voom E)
dE <- function(a, b) { ea <- sapply(split(colnames(v), S$donor), function(s) v$E[, s[S[s, "type"] == a]]); eb <- sapply(split(colnames(v), S$donor), function(s) v$E[, s[S[s, "type"] == b]]); ea - eb }
DD <- list(P_vs_A = dE("P", "A"), PP_vs_A = dE("PP", "A"), P_vs_PP = dE("P", "PP"))
for (k in names(tt)) tt[[k]]$donors_up <- rowSums(DD[[k]] > 0)[tt[[k]]$gene]
G <- do.call(rbind, tt); write.csv(G, file.path(O, "genes_all_contrasts.csv"), row.names = FALSE)

ave <- fit$Amean; bin <- cut(rank(ave), 10, labels = FALSE); names(bin) <- names(ave)
pool <- read.csv("work/geomx_prep/microglia_deg_pool.csv")$gene; pool <- intersect(pool, U)
# expression-matched null for a set: mean t of NNULL random sets with the same expression-decile composition
matched_null <- function(gs, tvec, from = U) {
  b <- table(bin[gs]); fb <- split(from, bin[from])
  replicate(NNULL, mean(tvec[unlist(lapply(names(b), function(i) sample(fb[[i]], b[[i]], replace = length(fb[[i]]) < b[[i]])))]))
}
null_dd <- function(gs, D, from = U) {  # per donor: set mean difference minus matched random-set mean difference
  b <- table(bin[gs]); fb <- split(from, bin[from])
  nm <- rowMeans(replicate(500, colMeans(D[unlist(lapply(names(b), function(i) sample(fb[[i]], b[[i]], replace = length(fb[[i]]) < b[[i]]))), , drop = FALSE])))
  colMeans(D[gs, , drop = FALSE]) - nm
}

# ---- (b) state signatures ----
sig <- read.csv("work/geomx_prep/signatures.csv")
# *_clean: drop ribosomal/mitochondrial genes and canonical markers of neighbouring cell types from the state signatures
NONMIC <- c("GFAP", "AQP4", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1", "SPARCL1", "CLU", "MT3", "SNAP25", "SYT1", "NRGN", "RBFOX3", "CAMK2A",
            "CAMK2N1", "CALM1", "CALM2", "CALM3", "CHN1", "UCHL1", "MBP", "PLP1", "MOBP", "CRYAB", "PTGDS", "CLDN5", "FLT1", "VWF")
if (grepl("clean", tag)) sig <- sig[!grepl("^RP[SL]|^MT-", sig$gene) & !sig$gene %in% NONMIC, ]
SL <- lapply(split(sig$gene, sig$set), intersect, U)
pre <- c("Mic.12", "Mic.13", "Mic.12-13 (lipid-associated)", "Mic.15", "Mic.11", "Mic.2-5 (homeostatic)")
res <- list()
for (k in names(tt)) {
  idx <- ids2indices(SL, U)
  cam <- camera(v, idx, des, contrast = ct[, k], inter.gene.cor = NA)
  fr <- fry(v, idx, des, contrast = ct[, k])
  tv <- setNames(tt[[k]]$t, tt[[k]]$gene)
  for (s in names(SL)) {
    gs <- SL[[s]]; n0 <- sum(sig$set == s)
    if (length(gs) < 3) { res[[length(res) + 1]] <- data.frame(contrast = k, set = s, n_sig = n0, n_tested = length(gs)); next }
    obs <- mean(tv[gs]); nu <- matched_null(gs, tv); nu2 <- matched_null(gs, tv, pool)
    dd <- null_dd(gs, DD[[k]])
    res[[length(res) + 1]] <- data.frame(contrast = k, set = s, n_sig = n0, n_tested = length(gs),
      mean_logFC = mean(tt[[k]][gs, "logFC"]), mean_t = obs,
      z_null_all = (obs - mean(nu)) / sd(nu), p_null_all = (1 + sum(abs(nu - mean(nu)) >= abs(obs - mean(nu)))) / (NNULL + 1),
      z_null_micpool = (obs - mean(nu2)) / sd(nu2), p_null_micpool = (1 + sum(abs(nu2 - mean(nu2)) >= abs(obs - mean(nu2)))) / (NNULL + 1),
      donors_above_null = sum(dd > 0), p_donor_wilcox = wilcox.test(dd)$p.value,
      camera_dir = cam[s, "Direction"], camera_p = cam[s, "PValue"], camera_cor = cam[s, "Correlation"],
      fry_dir = fr[s, "Direction"], fry_p = fr[s, "PValue"],
      preplanned = s %in% pre & k %in% c("P_vs_A", "PP_vs_A"))
  }
}
R <- do.call(rbind, lapply(res, function(d) { for (c in setdiff(names(res[[which.max(sapply(res, ncol))]]), names(d))) d[[c]] <- NA; d }))
R$fdr_null_all <- NA; R$fdr_camera <- NA
for (k in unique(R$contrast)) { i <- R$contrast == k & !is.na(R$mean_t); R$fdr_null_all[i] <- p.adjust(R$p_null_all[i], "BH"); R$fdr_camera[i] <- p.adjust(R$camera_p[i], "BH") }
R$fdr_preplanned_null <- NA; i <- R$preplanned %in% TRUE; R$fdr_preplanned_null[i] <- p.adjust(R$p_null_all[i], "BH")
write.csv(R, file.path(O, "signatures.csv"), row.names = FALSE)

# ---- (a) 46 L-R pairs ----
lr <- read.csv("work/geomx_prep/lr46.csv")
sp <- function(x) strsplit(x, "\\+")[[1]]
part <- function(x, tv) { g <- intersect(sp(x), U); if (length(g) < length(sp(x))) NA else mean(tv[g]) }  # all subunits must be in universe
LRres <- list(); NC <- list()
for (k in names(tt)) {
  tv <- setNames(tt[[k]]$t, tt[[k]]$gene); lf <- setNames(tt[[k]]$logFC, tt[[k]]$gene)
  tl <- sapply(lr$L, part, tv); tr <- sapply(lr$R, part, tv)
  # random matched pairs: ligand and receptor (first subunit's decile) drawn from their deciles
  fb <- split(U, bin[U])
  for (i in seq_len(nrow(lr))) {
    sc <- mean(c(tl[i], tr[i])); pv <- NA; z <- NA; ddn <- NA
    if (!is.na(sc)) {
      bl <- bin[sp(lr$L[i])[1]]; br <- bin[sp(lr$R[i])[1]]
      nu <- (tv[sample(fb[[bl]], NNULL, TRUE)] + tv[sample(fb[[br]], NNULL, TRUE)]) / 2
      z <- (sc - mean(nu)) / sd(nu); pv <- (1 + sum(abs(nu - mean(nu)) >= abs(sc - mean(nu)))) / (NNULL + 1)
      gs <- c(sp(lr$L[i]), sp(lr$R[i])); ddn <- sum(colMeans(DD[[k]][gs, , drop = FALSE]) > 0)
    }
    LRres[[length(LRres) + 1]] <- data.frame(contrast = k, pair = lr$name[i], L = lr$L[i], R = lr$R[i],
      L_in_universe = !is.na(tl[i]), R_in_universe = !is.na(tr[i]),
      L_logFC = if (is.na(tl[i])) NA else mean(lf[sp(lr$L[i])]), R_logFC = if (is.na(tr[i])) NA else mean(lf[sp(lr$R[i])]),
      L_t = tl[i], R_t = tr[i], pair_score = sc, z_vs_matched_pairs = z, p_vs_matched_pairs = pv, donors_pair_up = ddn)
  }
  ok <- which(!is.na(tl)); okr <- which(!is.na(tr))
  cog <- unique(paste(lr$L[ok][ok %in% okr], lr$R[ok][ok %in% okr]))
  comb <- expand.grid(L = unique(lr$L[ok]), R = unique(lr$R[okr]), stringsAsFactors = FALSE)
  comb$score <- (tl[match(comb$L, lr$L)] + tr[match(comb$R, lr$R)]) / 2; comb$cognate <- paste(comb$L, comb$R) %in% cog
  NC[[k]] <- data.frame(contrast = k, n_cognate = sum(comb$cognate), n_noncognate = sum(!comb$cognate),
    median_cognate = median(comb$score[comb$cognate]), median_noncognate = median(comb$score[!comb$cognate]),
    p_wilcox = if (sum(comb$cognate) > 1) wilcox.test(comb$score[comb$cognate], comb$score[!comb$cognate])$p.value else NA)
}
LR <- do.call(rbind, LRres); LR$fdr <- NA
for (k in unique(LR$contrast)) { i <- LR$contrast == k & !is.na(LR$p_vs_matched_pairs); LR$fdr[i] <- p.adjust(LR$p_vs_matched_pairs[i], "BH") }
write.csv(LR, file.path(O, "lr46_pairs.csv"), row.names = FALSE); write.csv(do.call(rbind, NC), file.path(O, "lr46_cognate_vs_noncognate.csv"), row.names = FALSE)

# ---- (c) CellChat microglia->microglia: ligands sent by each state, receptors received by each state (AD and CT) ----
cc <- read.csv("work/geomx_prep/cellchat_mic.csv.gz")
CS <- list()
for (cond in c("AD", "CT")) { x <- cc[cc$cond == cond, ]
  for (s in unique(c(x$source, x$target))) {
    CS[[paste(cond, s, "sends (ligands)")]] <- unique(unlist(lapply(x$L[x$source == s], sp)))
    CS[[paste(cond, s, "receives (receptors)")]] <- unique(unlist(lapply(x$R[x$target == s], sp))) } }
CS[["all CellChat microglial ligands"]] <- unique(unlist(lapply(cc$L, sp))); CS[["all CellChat microglial receptors"]] <- unique(unlist(lapply(cc$R, sp)))
CSU <- lapply(CS, intersect, U)
cres <- list()
for (k in c("P_vs_A", "PP_vs_A")) { tv <- setNames(tt[[k]]$t, tt[[k]]$gene)
  cam <- camera(v, ids2indices(CSU[lengths(CSU) >= 3], U), des, contrast = ct[, k], inter.gene.cor = NA)
  for (s in names(CSU)) { gs <- CSU[[s]]; if (length(gs) < 3) next
    nu <- matched_null(gs, tv); obs <- mean(tv[gs])
    cres[[length(cres) + 1]] <- data.frame(contrast = k, set = s, n_genes = length(CS[[s]]), n_tested = length(gs), genes_tested = paste(sort(gs), collapse = ","),
      mean_t = obs, z_null = (obs - mean(nu)) / sd(nu), p_null = (1 + sum(abs(nu - mean(nu)) >= abs(obs - mean(nu)))) / (NNULL + 1),
      camera_dir = cam[s, "Direction"], camera_p = cam[s, "PValue"]) } }
C <- do.call(rbind, cres); C$fdr_null <- ave(C$p_null, C$contrast, FUN = function(p) p.adjust(p, "BH"))
write.csv(C, file.path(O, "cellchat_state_sets.csv"), row.names = FALSE)

# ---- (d) AD vs CU-AP: does the P - A (and PP - A) change differ by group? ----
S$P_AD <- (S$type == "P" & S$group == "AD") * 1; S$P_CU <- (S$type == "P" & S$group == "CU-AP") * 1
S$PP_AD <- (S$type == "PP" & S$group == "AD") * 1; S$PP_CU <- (S$type == "PP" & S$group == "CU-AP") * 1
des2 <- cbind(model.matrix(~ 0 + factor(S$donor)), as.matrix(S[, c("PP_AD", "PP_CU", "P_AD", "P_CU")])); colnames(des2)[1:27] <- levels(factor(S$donor))
v2 <- voom(y, des2); fit2 <- lmFit(v2, des2)
ct2 <- makeContrasts(PA_AD = P_AD, PA_CU = P_CU, PA_AD_minus_CU = P_AD - P_CU, PPA_AD_minus_CU = PP_AD - PP_CU, levels = des2)
f3 <- eBayes(contrasts.fit(fit2, ct2))
gx <- do.call(rbind, lapply(colnames(ct2), function(k) { r <- topTable(f3, k, n = Inf, sort.by = "none"); r$gene <- rownames(r); r$contrast <- k; r }))
write.csv(gx, file.path(O, "groups_genes.csv"), row.names = FALSE)
gres <- list()
for (k in colnames(ct2)) { tv <- setNames(topTable(f3, k, n = Inf, sort.by = "none")$t, rownames(v2))
  cam <- camera(v2, ids2indices(SL[lengths(SL) >= 3], U), des2, contrast = ct2[, k], inter.gene.cor = NA)
  for (s in names(SL)[lengths(SL) >= 3]) { gs <- SL[[s]]; nu <- matched_null(gs, tv); obs <- mean(tv[gs])
    gres[[length(gres) + 1]] <- data.frame(contrast = k, set = s, n_tested = length(gs), mean_t = obs, z_null = (obs - mean(nu)) / sd(nu),
      p_null = (1 + sum(abs(nu - mean(nu)) >= abs(obs - mean(nu)))) / (NNULL + 1), camera_dir = cam[s, "Direction"], camera_p = cam[s, "PValue"]) } }
GR <- do.call(rbind, gres); GR$fdr_null <- ave(GR$p_null, GR$contrast, FUN = function(p) p.adjust(p, "BH"))
write.csv(GR, file.path(O, "groups_signatures.csv"), row.names = FALSE)
saveRDS(list(U = U, detpb = detpb, n_universe = length(U)), file.path(O, "universe.rds"))
