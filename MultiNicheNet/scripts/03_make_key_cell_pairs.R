# Key cell pairs (config key_pairs: data/key_cell_pairs.tsv) from the NIA-Reagan refit of the combined-cohort
# associations (Robustness/robustness.Rmd, refit chunks; Supplementary Table 23): sender -> receiver pairs with refit
# FDR < 0.05 (eligible: >= 10 qualifying donors) for the outcomes of config.yaml, with the discovery refit estimate
# and FDR (Supplementary Table 16). estimate: odds ratio for binomial outcomes, coefficient otherwise.
# Usage, from MultiNicheNet/:  Rscript scripts/03_make_key_cell_pairs.R
suppressPackageStartupMessages({ library(data.table); library(yaml) })
cfg <- read_yaml("config.yaml", fileEncoding = "UTF-8")
so <- "../data/robustness_results/"
oc <- rbindlist(lapply(cfg$outcomes, as.data.table))
cb <- fread(paste0(so, "refit_combined.tsv.gz"))[eligible == TRUE & refit_fdr < 0.05 & outcome %in% oc$column]
ds <- fread(paste0(so, "refit_discovery.tsv.gz"))[, .(predictor, outcome, discovery_estimate = refit_coef, discovery_fdr = refit_fdr)]
kp <- merge(cb, ds, by = c("predictor", "outcome"), all.x = TRUE)
kp[, c("sender", "receiver") := tstrsplit(predictor, "_", fixed = TRUE)]
kp <- kp[, .(sender, receiver, outcome = oc$label[match(outcome, oc$column)], fdr = refit_fdr, n_donors = n,
             estimate = refit_coef, discovery_estimate, discovery_fdr)][order(match(outcome, oc$label), fdr)]
fwrite(kp, "data/key_cell_pairs.tsv", sep = "\t")
