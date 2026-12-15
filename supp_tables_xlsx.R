#!/usr/bin/env Rscript
# Combine Supplementary Tables S1-S27 into a single Excel workbook.
# Usage, from the repository root: Rscript supp_tables_xlsx.R

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
})

out_dir <- file.path("output", "tables")

parts <- list(
  "1"  = "nuclei_by_participant",
  "2"  = "",
  "3"  = "cells_genes_by_state",
  "4"  = "cellchat_all_cells",
  "5"  = "variable_LR_pairs",
  "6"  = "unique_LRs",
  "7"  = c("nmf_outgoing_cells", "nmf_outgoing_signaling"),
  "8"  = c("nmf_incoming_cells", "nmf_incoming_signaling"),
  "9"  = "cellchat_AD",
  "10" = "cellchat_CT",
  "11" = c("nmf_outgoing_cells", "nmf_outgoing_signaling"),
  "12" = c("nmf_incoming_cells", "nmf_incoming_signaling"),
  "13" = c("nmf_outgoing_cells", "nmf_outgoing_signaling"),
  "14" = c("nmf_incoming_cells", "nmf_incoming_signaling"),
  "15" = "pathways_AD_CT",
  "16" = "refit_discovery_association_stats",
  "17" = "",
  "18" = "",
  "19" = c("fig5b_lr_changes", "fig5b_links"),
  "20" = "cellchat_cuimc2",
  "21" = "cellchat_mit",
  "22" = "cellchat_diversity",
  "23" = "refit_combined_association_stats",
  "24" = c("lr_support", "tests"),
  "25" = c("lr_all", "reference", "module_tests", "module_baseline", "sections"),
  "26" = "geomx_genes",
  "27" = "lr_evidence"
)

wb <- createWorkbook()
bold_style <- createStyle(textDecoration = "bold")

addWorksheet(wb, "Contents")
toc <- data.frame(
  Sheet = paste0("S", 1:27),
  `Supplementary Table` = paste("Supplementary Table", 1:27),
  check.names = FALSE
)
writeData(wb, "Contents", toc, headerStyle = bold_style)

for (n in 1:27) {
  sheet <- paste0("S", n)
  addWorksheet(wb, sheet)
  writeData(wb, sheet, paste("Supplementary Table", n), startRow = 1, colNames = FALSE)
  addStyle(wb, sheet, bold_style, rows = 1, cols = 1)
  row_cursor <- 2
  if (n == 2) {
    writeData(wb, sheet, "Annotations summarised from Green et al. 2024.", startRow = row_cursor, colNames = FALSE)
    row_cursor <- row_cursor + 1
  }
  p_vec <- parts[[as.character(n)]]
  for (i in seq_along(p_vec)) {
    p <- p_vec[i]
    fname <- sprintf("supp_table%02d%s.tsv", n, if (nzchar(p)) paste0("_", p) else "")
    df <- as.data.frame(fread(file.path(out_dir, fname)))
    row_cursor <- row_cursor + 1
    if (length(p_vec) > 1) {
      label <- sprintf("%s) %s", letters[i], gsub("_", " ", p))
      writeData(wb, sheet, label, startRow = row_cursor, colNames = FALSE)
      addStyle(wb, sheet, bold_style, rows = row_cursor, cols = 1)
      row_cursor <- row_cursor + 1
    }
    writeData(wb, sheet, df, startRow = row_cursor, headerStyle = bold_style)
    row_cursor <- row_cursor + nrow(df) + 1
  }
}

saveWorkbook(wb, file.path(out_dir, "Supplementary_tables_1to27.xlsx"), overwrite = TRUE)
