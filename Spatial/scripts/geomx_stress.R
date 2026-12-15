# Stress test of the P-vs-A rise of the Green et al. 2024 Mic.12/13/15 programs in plaque-contacting microglia
# (GSE306381 GeoMx, 27 donors, 240 AOIs; Supplementary Figure S23d).
# 1 AOI-level limma-voom, donor as block (duplicateCorrelation), purity covariates; 2 purity-matched P/A pairs within donor;
# 3 per-donor shift vs pathology; 4 specificity (non-microglial programs, all Green states as reference).
# Inputs from work/geomx_prep/ and results/geomx_limma/lenient_clean/universe.rds; outputs in results/geomx_stress/.
# Usage, from Spatial/: Rscript scripts/geomx_stress.R
suppressMessages({library(limma); library(edgeR); library(clue)})
set.seed(7)
G1 <- "work/geomx_prep"
O <- "results/geomx_stress"
dir.create(O, recursive = TRUE, showWarnings = FALSE)
M <- read.csv(file.path(G1, "meta.csv"), row.names = 1)
X <- as.matrix(read.csv(file.path(G1, "counts.csv.gz"), row.names = 1, check.names = FALSE))[, rownames(M)]
U <- readRDS("results/geomx_limma/lenient_clean/universe.rds")$U
M <- M[M$treatment %in% c("A", "P"), ]; X <- X[, rownames(M)]
M$type <- factor(M$treatment, c("A", "P"))
y <- calcNormFactors(DGEList(X[U, ]), "TMM"); lc <- cpm(y, log = TRUE, prior.count = 1)

# contamination markers (canonical; only those in the universe are used) -- computed on all universe genes before voom
MK <- list(oligo = c("MBP", "PLP1", "MOBP", "MOG", "MAG", "ST18", "CNP", "ERMN", "TF", "CLDN11"),
           astro = c("GFAP", "AQP4", "SLC1A2", "SLC1A3", "GJA1", "ALDH1L1", "SPARCL1", "ALDOC"),
           neuron = c("SNAP25", "SYT1", "RBFOX3", "NRGN", "GAP43", "STMN2", "SYN1", "VSNL1"),
           endo = c("CLDN5", "FLT1", "VWF", "PECAM1", "ABCB1", "CD34"))
MK <- lapply(MK, intersect, U)
zs <- t(scale(t(lc)))
for (k in names(MK)) M[[k]] <- colMeans(zs[MK[[k]], , drop = FALSE])
M$contam <- rowMeans(scale(M[, names(MK)]))
M$log_area <- log2(M$area); M$log_lib <- log2(colSums(X))

# AOI-level covariate gaps P - A (within donor, donor means), effect in SD units
cv <- c(names(MK), "contam", "log_area", "log_lib")
gap <- t(sapply(cv, function(k) { d <- tapply(M[[k]], list(M$donor, M$type), mean); x <- d[, "P"] - d[, "A"]
  tt <- t.test(x); c(diff = mean(x), lo = tt$conf.int[1], hi = tt$conf.int[2], donors_P_lower = sum(x < 0), p = tt$p.value) }))
write.csv(gap, file.path(O, "covariate_gaps_P_minus_A.csv"))

# gene sets: Green states (clean), plus non-microglial programs; marker genes used as covariates removed from every set
sig <- read.csv(file.path(G1, "signatures.csv"))
NONMIC <- c("GFAP", "AQP4", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1", "SPARCL1", "CLU", "MT3", "SNAP25", "SYT1", "NRGN", "RBFOX3", "CAMK2A",
            "CAMK2N1", "CALM1", "CALM2", "CALM3", "CHN1", "UCHL1", "MBP", "PLP1", "MOBP", "CRYAB", "PTGDS", "CLDN5", "FLT1", "VWF")
sig <- sig[!grepl("^RP[SL]|^MT-", sig$gene) & !sig$gene %in% NONMIC, ]
SL <- split(sig$gene, sig$set)
other <- list(  # non-microglial programs (Habib 2020 DAA / Liddelow-type reactive astro, OL, OPC, neuron, endothelial, BAM)
  "Astro reactive" = c("VIM", "CD44", "SERPINA3", "C3", "CHI3L1", "OSMR", "S100B", "MT1X", "MT2A", "CTSB", "GSN", "STAT3", "SERPING1", "C4B", "TIMP1", "LCN2", "CP", "AEBP1"),
  "Astro homeostatic (other)" = c("SLC4A4", "GLUL", "ATP1A2", "NTRK2", "SLC14A1", "GPM6B", "ATP1B2", "MLC1", "NDRG2", "FGFR3", "ETNPPL", "BMPR1B"),
  "Oligodendrocyte (other)" = c("SCD", "QDPR", "CNTN2", "ENPP2", "PLLP", "OPALIN", "KLK6", "TMEM144", "TF", "CNP", "MOG", "MAG", "ERMN", "SEPTIN4", "APOD", "CLDN11", "ST18"),
  "OPC" = c("PDGFRA", "VCAN", "OLIG1", "OLIG2", "PCDH15", "CSPG4", "SOX6", "LHFPL3", "MEGF11", "GPR17"),
  "Neuron (other)" = c("STMN2", "GAP43", "SYN1", "VSNL1", "SCG2", "NEFL", "NEFM", "SYP", "GABRA1", "RBFOX1", "MEG3", "TUBB2A", "SNCG", "BEX1"),
  "Endothelial/pericyte" = c("PECAM1", "ABCB1", "CD34", "ESAM", "SLC2A1", "ITM2A", "PDGFRB", "RGS5", "ACTA2", "MYL9", "COL4A1", "IFITM1"),
  "BAM/macrophage" = c("MRC1", "LYVE1", "F13A1", "CD163", "SIGLEC1", "MS4A6A", "STAB1", "COLEC12", "CD14", "FCGR3A"))
for (k in names(other)) SL[[paste0("[nonMic] ", k)]] <- other[[k]]
SL <- lapply(SL, function(g) setdiff(intersect(g, U), unlist(MK)))
SL <- SL[lengths(SL) >= 5]
pool <- intersect(read.csv(file.path(G1, "microglia_deg_pool.csv"))$gene, U)

# ---- 1. AOI-level models, donor as block ----
models <- list(
  M0_none = ~ type,
  M1_contam = ~ type + oligo + astro + neuron + endo,
  M2_contam_lib = ~ type + oligo + astro + neuron + endo + log_lib,
  M3_contam_lib_area = ~ type + oligo + astro + neuron + endo + log_lib + log_area)
bin <- NULL
setres <- list(); scoreres <- list()
# per-AOI background-adjusted set score: mean logCPM of set minus mean of 200 expression-matched random sets (log2 units)
ave0 <- rowMeans(lc); bin <- setNames(cut(rank(ave0), 10, labels = FALSE), U); fb <- split(U, bin)
draw <- function(gs, from_fb = fb) { b <- table(bin[gs]); unlist(lapply(names(b), function(i) sample(from_fb[[i]], b[[i]], replace = length(from_fb[[i]]) < b[[i]]))) }
SC <- t(sapply(SL, function(gs) colMeans(lc[gs, , drop = FALSE]) - rowMeans(replicate(200, colMeans(lc[draw(gs), , drop = FALSE])))))
for (mn in names(models)) {
  des <- model.matrix(models[[mn]], M)
  v <- voom(y, des); dc <- duplicateCorrelation(v, des, block = M$donor)
  v <- voom(y, des, block = M$donor, correlation = dc$consensus); dc <- duplicateCorrelation(v, des, block = M$donor)
  fit <- eBayes(lmFit(v, des, block = M$donor, correlation = dc$consensus))
  tt <- topTable(fit, "typeP", n = Inf, sort.by = "none"); tv <- setNames(tt$t, rownames(tt))
  cam <- camera(v, ids2indices(SL, U), des, contrast = "typeP", inter.gene.cor = NA)  # camera ignores block; uses voom weights
  fbm <- split(pool, bin[pool])
  for (s in names(SL)) { gs <- SL[[s]]; obs <- mean(tv[gs])
    nu <- replicate(2000, mean(tv[draw(gs)])); nm <- replicate(2000, mean(tv[draw(gs, fbm)]))
    setres[[length(setres) + 1]] <- data.frame(model = mn, set = s, n = length(gs), dupcor = dc$consensus, mean_logFC = mean(tt[gs, "logFC"]), mean_t = obs,
      z_all = (obs - mean(nu)) / sd(nu), p_all = (1 + sum(abs(nu - mean(nu)) >= abs(obs - mean(nu)))) / 2001,
      z_micpool = (obs - mean(nm)) / sd(nm), camera_dir = cam[s, "Direction"], camera_p = cam[s, "PValue"]) }
  # score model: effect (log2, background-adjusted) with 95% CI, same design and block
  dcs <- duplicateCorrelation(SC, des, block = M$donor)$consensus
  fs <- eBayes(lmFit(SC, des, block = M$donor, correlation = dcs))
  ts <- topTable(fs, "typeP", n = Inf, sort.by = "none", confint = TRUE)
  scoreres[[mn]] <- data.frame(model = mn, set = rownames(ts), score_logFC = ts$logFC, lo = ts$CI.L, hi = ts$CI.R, p = ts$P.Value)
}
SR <- do.call(rbind, setres); SR$fdr_all <- ave(SR$p_all, SR$model, FUN = function(p) p.adjust(p, "BH"))
SR$rank_z <- ave(-SR$z_all, SR$model, FUN = rank)
SS <- do.call(rbind, scoreres); SR <- merge(SR, SS, by = c("model", "set"))
write.csv(SR, file.path(O, "aoi_models_sets.csv"), row.names = FALSE)

# ---- 2. purity matching within donor: 1:1 P-A pairs minimising distance on standardised contamination + log_lib ----
Z <- scale(M[, c(names(MK), "log_lib")]); rownames(Z) <- rownames(M)
pairs <- do.call(rbind, lapply(split(rownames(M), M$donor), function(a) {
  p <- a[M[a, "type"] == "P"]; q <- a[M[a, "type"] == "A"]
  D <- as.matrix(dist(Z[c(p, q), ]))[p, q, drop = FALSE]
  if (length(p) > length(q)) { s <- solve_LSAP(t(D)); data.frame(P = p[s], A = q, d = D[cbind(s, seq_along(q))]) }
  else { s <- solve_LSAP(D); data.frame(P = p, A = q[s], d = D[cbind(seq_along(p), s)]) } }))
pairs$donor <- M[pairs$P, "donor"]
cal <- quantile(pairs$d, 0.5)  # keep the better-matched half
for (k in c(names(MK), "contam", "log_lib", "log_area")) pairs[[paste0("gap_", k)]] <- M[pairs$P, k] - M[pairs$A, k]
# purest-A restriction: per donor, the A AOI with lowest composite contamination vs all P
purestA <- sapply(split(rownames(M)[M$type == "A"], M$donor[M$type == "A"]), function(a) a[which.min(M[a, "contam"])])
don_eff <- function(sel, lab) {  # per-donor mean P minus A of set scores -> donor-level t CI
  do.call(rbind, lapply(rownames(SC), function(s) {
    x <- tapply(SC[s, sel$P] - SC[s, sel$A], sel$donor, mean); tt <- t.test(x)
    data.frame(analysis = lab, set = s, n_donors = length(x), n_pairs = nrow(sel), est = mean(x), lo = tt$conf.int[1], hi = tt$conf.int[2],
               donors_up = sum(x > 0), p_t = tt$p.value, p_wilcox = wilcox.test(x)$p.value) })) }
allp <- do.call(rbind, lapply(split(rownames(M), M$donor), function(a) expand.grid(P = a[M[a, "type"] == "P"], A = a[M[a, "type"] == "A"], stringsAsFactors = FALSE)))
allp$donor <- M[allp$P, "donor"]
pa <- data.frame(P = rownames(M)[M$type == "P"], stringsAsFactors = FALSE); pa$donor <- M[pa$P, "donor"]; pa$A <- purestA[pa$donor]
bal <- function(sel, lab) data.frame(analysis = lab, t(sapply(c(names(MK), "contam", "log_lib", "log_area"), function(k) {
  x <- tapply(M[sel$P, k] - M[sel$A, k], sel$donor, mean); c(mean_gap = mean(x), lo = t.test(x)$conf.int[1], hi = t.test(x)$conf.int[2]) })))
good <- pairs[pairs$d <= cal, ]
DE <- rbind(don_eff(allp, "all P x A"), don_eff(pairs, "matched 1:1"), don_eff(good, "matched 1:1, best half"), don_eff(pa, "purest A per donor"))
B <- rbind(bal(allp, "all P x A"), bal(pairs, "matched 1:1"), bal(good, "matched 1:1, best half"), bal(pa, "purest A per donor"))
# purer-A-than-P subset: pairs where A is LESS contaminated than P (reverse confound)
rev <- allp[M[allp$A, "contam"] < M[allp$P, "contam"], ]
if (nrow(rev) > 0 && length(unique(rev$donor)) >= 5) { DE <- rbind(DE, don_eff(rev, "pairs with A purer than P")); B <- rbind(B, bal(rev, "pairs with A purer than P")) }
write.csv(DE, file.path(O, "matched_donor_effects.csv"), row.names = FALSE); write.csv(B, file.path(O, "matched_balance.csv"))

# ---- 3. dose: per-donor P - A shift (all pairs) vs donor pathology ----
dm <- M[!duplicated(M$donor), ]; rownames(dm) <- dm$donor
dm$e4 <- as.integer(grepl("4", dm$apoe)); dm$AD <- as.integer(dm$group == "AD"); dm$male <- as.integer(dm$Sex == "M")
key <- c("Mic.12", "Mic.13", "Mic.12-13 (lipid-associated)", "Mic.15", "Mic.2-5 (homeostatic)", "Mic.11")
dose <- list()
for (s in key) { x <- tapply(SC[s, allp$P] - SC[s, allp$A], allp$donor, mean); d <- dm[names(x), ]
  for (v in c("braak", "age")) { ct <- cor.test(x, d[[v]], method = "spearman", exact = FALSE); r <- unname(ct$estimate)
    ci <- tanh(atanh(r) + c(-1, 1) * 1.96 / sqrt(length(x) - 3))
    dose[[length(dose) + 1]] <- data.frame(set = s, var = v, stat = "spearman rho", est = r, lo = ci[1], hi = ci[2], p = ct$p.value, n = length(x)) }
  for (v in c("AD", "e4", "male")) { g1 <- x[d[[v]] == 1]; g0 <- x[d[[v]] == 0]; tt <- t.test(g1, g0)
    dose[[length(dose) + 1]] <- data.frame(set = s, var = v, stat = sprintf("diff in shift (n=%d vs %d)", length(g1), length(g0)), est = mean(g1) - mean(g0),
      lo = tt$conf.int[1], hi = tt$conf.int[2], p = wilcox.test(g1, g0, exact = FALSE)$p.value, n = length(x)) } }
DO <- do.call(rbind, dose); DO$fdr <- p.adjust(DO$p, "BH"); write.csv(DO, file.path(O, "dose_pathology.csv"), row.names = FALSE)
