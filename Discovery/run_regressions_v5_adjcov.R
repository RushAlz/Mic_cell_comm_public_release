## Association models between cell-communication scores and participant traits.
## Sourced by the by-participant reports in Discovery/ and Replication/, and by
## Robustness/.
##
## run_module_trait_association_fast(): one model per trait x predictor, with the
##   predictor (and gaussian outcomes) scaled and the covariates added to the
##   formula: lm for gaussian traits, logistic regression (glm, or Firth with
##   use_logistf = TRUE) for binomial traits and clm for ordinal traits.
##   Returns all_stats_df (one row per test, FDR across all tests),
##   matrix_effects and matrix_pvalue (traits x predictors).
## create_combined_visualization(): heatmap of the gaussian-trait effects next to
##   a forest plot of the odds ratios for the binomial traits.
run_module_trait_association_fast <- function(
    data4linear_reg,
    phenotype_dt,
    pheno_list,
    covariates = c("age_death", "msex", "educ"),
    scale_predictor = TRUE,
    scale_outcome = TRUE,
    use_logistf = FALSE,
    n_cores = parallel::detectCores() - 1,
    verbose = FALSE
) {
  
  require(data.table)
  require(parallel)
  require(parameters)
  require(ordinal)
  
  phenotype_dt <- as.data.table(phenotype_dt)
  data4linear_reg <- as.data.table(data4linear_reg)
  
  if (scale_predictor) {
    predictor_scaled <- as.data.table(scale(data4linear_reg))
  } else {
    predictor_scaled <- data4linear_reg
  }
  
  outcome_names <- names(pheno_list)
  predictor_names <- names(data4linear_reg)
  n_outcomes <- length(pheno_list)
  n_predictors <- ncol(data4linear_reg)
  
  # One test per outcome x predictor
  test_grid <- CJ(
    outcome_idx = seq_along(pheno_list),
    predictor_idx = seq_len(n_predictors)
  )
  
  run_single_test <- function(outcome_idx, predictor_idx) {
    outcome_pheno <- outcome_names[outcome_idx]
    outcome_type <- pheno_list[[outcome_idx]]
    predictor_name <- predictor_names[predictor_idx]
    
    dat4test <- data.table(
      outcome = phenotype_dt[[outcome_pheno]],
      predictor = predictor_scaled[[predictor_idx]]
    )
    
    if (!is.null(covariates)) {
      for (cov in covariates) {
        dat4test[[cov]] <- phenotype_dt[[cov]]
      }
      formula_string <- paste0("outcome ~ predictor + ", paste(covariates, collapse = " + "))
    } else {
      formula_string <- "outcome ~ predictor"
    }
    
    dat4test <- na.omit(dat4test)
    n_obs <- nrow(dat4test)
    
    if (n_obs < 10) return(NULL)
    
    # Only gaussian outcomes are scaled
    local_scale_outcome <- scale_outcome && outcome_type == "gaussian"
    if (local_scale_outcome) {
      dat4test[, outcome := scale(outcome)]
    }
    
    formula2use <- as.formula(formula_string)
    
    tryCatch({
      result <- switch(outcome_type,
                       "gaussian" = {
                         if (length(unique(dat4test$outcome)) < 2) return(NULL)
                         mod <- lm(formula2use, dat4test)
                         mp <- as.data.frame(model_parameters(mod, ci = 0.95, ci_method = "wald", 
                                                              p_adjust = "none", verbose = FALSE))
                         mp[mp$Parameter == "predictor", ]
                       },
                       "binomial" = {
                         dat4test[, outcome := as.factor(outcome)]
                         if (length(unique(dat4test$outcome)) != 2) return(NULL)
                         if (use_logistf){
                           mod <- logistf::logistf(formula2use, data = dat4test)
                         }else{
                           mod <- glm(formula2use, dat4test, family = binomial())
                         }
                         mp <- as.data.frame(model_parameters(mod, exponentiate = TRUE, ci = 0.95, 
                                                              ci_method = "wald", p_adjust = "none", verbose = FALSE))
                         mp[mp$Parameter == "predictor", ]
                       },
                       "ordinal" = {
                         dat4test[, outcome := as.factor(outcome)]
                         mod <- clm(formula2use, data = dat4test)
                         mp <- as.data.frame(model_parameters(mod, ci = 0.95, ci_method = "wald", 
                                                              p_adjust = "none", verbose = FALSE))
                         mp[mp$Parameter == "predictor", ]
                       },
                       NULL
      )
      
      if (!is.null(result)) {
        result$n <- n_obs
        result$predictor <- predictor_name
        result$outcome <- outcome_pheno
        result$outcome_type <- outcome_type
        result$outcome_idx <- outcome_idx
        result$predictor_idx <- predictor_idx
      }
      result
    }, error = function(e) NULL)
  }
  
  run_i <- function(i) run_single_test(test_grid$outcome_idx[i], test_grid$predictor_idx[i])
  if (n_cores > 1) {
    results_list <- mclapply(seq_len(nrow(test_grid)), run_i, mc.cores = n_cores)
  } else {
    results_list <- lapply(seq_len(nrow(test_grid)), run_i)
  }
  
  results_list <- results_list[!sapply(results_list, is.null)]
  all_stats_df <- rbindlist(results_list, fill = TRUE)
  
  # Effects and p-values as traits x predictors matrices
  matrix_effects <- matrix(NA, nrow = n_outcomes, ncol = n_predictors,
                           dimnames = list(outcome_names, predictor_names))
  matrix_pvalue <- matrix(NA, nrow = n_outcomes, ncol = n_predictors,
                          dimnames = list(outcome_names, predictor_names))
  
  for (i in seq_len(nrow(all_stats_df))) {
    oi <- all_stats_df$outcome_idx[i]
    pi <- all_stats_df$predictor_idx[i]
    matrix_effects[oi, pi] <- all_stats_df$Coefficient[i]
    matrix_pvalue[oi, pi] <- all_stats_df$p[i]
  }
  
  # FDR across all tests
  all_stats_df[, `:=`(
    log10_p = -log10(p),
    fdr = p.adjust(p, method = "fdr"),
    Parameter = NULL,
    outcome_idx = NULL,
    predictor_idx = NULL
  )]
  
  setcolorder(all_stats_df, c("predictor", "outcome", "p", "log10_p", "fdr", "n"))
  setorder(all_stats_df, p)
  
  list(
    all_stats_df = as.data.frame(all_stats_df),
    matrix_effects = matrix_effects,
    matrix_pvalue = matrix_pvalue
  )
}

create_combined_visualization <- function(res_test,
                                          title = "", 
                                          gaussian_outcomes = c("cogng_demog_slope", "cogng_path_slope", "tangles_sqrt", "amyloid_sqrt", "gpath"),
                                          binomial_outcomes = c("ad_dementia_status", "cog_impairment_status"),
                                          row_newOrder = c("gpath","tangles_sqrt","amyloid_sqrt",
                                                           "ad_dementia_status",
                                                           "cog_impairment_status",
                                                           "cogng_demog_slope","cogng_path_slope"),
                                          new_row_names = c(
                                            "gpath" = "Global AD burden",
                                            "tangles_sqrt" = "PHFtau tangle density",
                                            "amyloid_sqrt" = "Amyloid-β load",
                                            "ad_dementia_status" = "AD diagnosis",
                                            "cog_impairment_status" = "Mild cognitive impairment",
                                            "cogng_demog_slope" = "Cognitive decline",
                                            "cogng_path_slope" = "Resilience"
                                          ),
                                          gaussian_groups_labels = c("Cognition", "Cognition","Pathology", "Pathology", "Pathology"),
                                          gaussian_groups_levels = c("Pathology", "Cognition"),
                                          group_colors = c("Pathology" = "#800074", "Cognition" = "#298c8c"),
                                          binomial_levels = c("AD diagnosis", "Mild cognitive impairment"),
                                          binomial_colors = c("#E31A1C", "#1F78B4"),
                                          show_only_significant = TRUE,
                                          signif_cutoff = 0.05,
                                          adjust_pvalues = TRUE,
                                          # Odds-ratio axis of the forest plot
                                          or_axis_range = c(0.1, 10),
                                          or_ticks = c(0.1, 0.5, 1, 2, 5, 10),
                                          use_log_scale = TRUE,
                                          max_or_ratio = 100,
                                          show_truncation_arrows = TRUE,
                                          # Row clustering
                                          cluster_rows = FALSE,
                                          clustering_distance = "euclidean",
                                          clustering_method = "complete",
                                          row_dend_width = unit(10, "mm"),
                                          show_row_dend = TRUE) {
  
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(gridExtra)
  
  # OR data, clean and validate
  clean_or_data <- function(or_val, or_lower, or_upper, max_ratio = max_or_ratio) {
    result <- list(
      valid = TRUE,
      or = or_val,
      lower = or_lower,
      upper = or_upper,
      lower_truncated = FALSE,
      upper_truncated = FALSE
    )
    
    if (is.na(or_val) || is.na(or_lower) || is.na(or_upper)) {
      result$valid <- FALSE
      return(result)
    }
    
    if (or_val <= 0 || or_lower <= 0) {
      result$valid <- FALSE
      return(result)
    }
    
    if (is.infinite(or_val) || is.infinite(or_lower) || is.infinite(or_upper)) {
      if (is.infinite(or_val)) {
        result$valid <- FALSE
        return(result)
      }
      if (is.infinite(or_upper)) {
        result$upper <- or_val * max_ratio
        result$upper_truncated <- TRUE
      }
      if (is.infinite(or_lower)) {
        result$lower <- or_val / max_ratio
        result$lower_truncated <- TRUE
      }
    }
    
    ci_ratio <- result$upper / result$lower
    if (!is.na(ci_ratio) && ci_ratio > max_ratio^2) {
      if (result$upper / or_val > max_ratio) {
        result$upper <- or_val * max_ratio
        result$upper_truncated <- TRUE
      }
      if (or_val / result$lower > max_ratio) {
        result$lower <- or_val / max_ratio
        result$lower_truncated <- TRUE
      }
    }
    
    return(result)
  }
  
  # OR to plot coordinates
  or_to_coord <- function(or_val, x_min, x_max, use_log = use_log_scale) {
    if (use_log) {
      log_or <- log10(or_val)
      log_min <- log10(x_min)
      log_max <- log10(x_max)
      return((log_or - log_min) / (log_max - log_min))
    } else {
      return((or_val - x_min) / (x_max - x_min))
    }
  }
  
  matrix_effects <- res_test$matrix_effects
  matrix_pvalue <- res_test$matrix_pvalue
  
  matrix_effects[is.na(matrix_effects)] <- 0
  matrix_pvalue[is.na(matrix_pvalue)] <- 1
  
  # Traits in the order of the paper figures
  matrix_effects <- matrix_effects[row_newOrder, ]
  matrix_pvalue <- matrix_pvalue[row_newOrder, ]
  
  # FDR across the whole matrix; keep predictors significant for at least one trait
  if(adjust_pvalues){
    adj_matrix_pvalue <- matrix(p.adjust(as.vector(matrix_pvalue), method = "fdr"), 
                                nrow = nrow(matrix_pvalue), ncol = ncol(matrix_pvalue))
    rownames(adj_matrix_pvalue) <- rownames(matrix_pvalue)
    colnames(adj_matrix_pvalue) <- colnames(matrix_pvalue)
  }else{
    adj_matrix_pvalue <- matrix_pvalue
  }

  adj_matrix_pvalue.signif <- symnum(x = as.matrix(adj_matrix_pvalue), corr = FALSE, na = FALSE,
                                     cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1), 
                                     symbols = c("✶✶✶", "✶✶", "✶", "·", " "))

  if (show_only_significant) {
    to_keep <- colSums(adj_matrix_pvalue <= signif_cutoff) > 0
    if(sum(to_keep, na.rm = T) == 0){
      to_keep <- rep(TRUE, ncol(adj_matrix_pvalue.signif))  # nothing significant: show all
    }
    matrix_effects <- matrix_effects[, to_keep, drop = FALSE]
    matrix_pvalue <- matrix_pvalue[, to_keep, drop = FALSE]
    adj_matrix_pvalue <- adj_matrix_pvalue[, to_keep, drop = FALSE]
    adj_matrix_pvalue.signif <- adj_matrix_pvalue.signif[, to_keep, drop = FALSE]
  }
  
  # gaussian heatmap
  
  gaussian_effects <- matrix_effects[gaussian_outcomes, , drop = FALSE]
  gaussian_pvalue <- matrix_pvalue[gaussian_outcomes, , drop = FALSE]
  gaussian_adj_pvalue <- adj_matrix_pvalue[gaussian_outcomes, , drop = FALSE]
  gaussian_adj_signif <- adj_matrix_pvalue.signif[gaussian_outcomes, , drop = FALSE]
  
  gaussian_effects_t <- t(gaussian_effects)
  gaussian_pvalue_t <- t(gaussian_pvalue)
  gaussian_adj_pvalue_t <- t(gaussian_adj_pvalue)
  gaussian_adj_signif_t <- t(gaussian_adj_signif)
  
  colnames(gaussian_effects_t) <- new_row_names[colnames(gaussian_effects_t)]
  colnames(gaussian_pvalue_t) <- new_row_names[colnames(gaussian_pvalue_t)]
  colnames(gaussian_adj_pvalue_t) <- new_row_names[colnames(gaussian_adj_pvalue_t)]
  colnames(gaussian_adj_signif_t) <- new_row_names[colnames(gaussian_adj_signif_t)]
  
  log_pvalue_labels <- formatC(-log10(gaussian_pvalue_t), format = "f", digits = 2)
  
  gaussian_groups <- factor(gaussian_groups_labels, levels = gaussian_groups_levels)
  names(gaussian_groups) <- new_row_names[gaussian_outcomes]
  
  col_anno_gaussian <- HeatmapAnnotation(
    Group = gaussian_groups,
    col = list(Group = group_colors),
    show_annotation_name = FALSE,
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 9),
    simple_anno_size = unit(2, "mm")
  )
  
  # clustering
  
  # Determine row clustering for heatmap
  if (isTRUE(cluster_rows)) {
    # Use hierarchical clustering with specified distance and method
    row_cluster <- hclust(dist(gaussian_effects_t, method = clustering_distance), 
                          method = clustering_method)
  } else if (inherits(cluster_rows, "hclust") || inherits(cluster_rows, "dendrogram")) {
    # custom clustering object
    row_cluster <- cluster_rows
  } else {
    row_cluster <- FALSE
  }
  
  # Get row order for forest plot synchronization
  if (!isFALSE(row_cluster)) {
    if (inherits(row_cluster, "hclust")) {
      row_order_indices <- row_cluster$order
    } else if (inherits(row_cluster, "dendrogram")) {
      row_order_indices <- order.dendrogram(row_cluster)
    } else {
      row_order_indices <- seq_len(nrow(gaussian_effects_t))
    }
    genes_order <- rownames(gaussian_effects_t)[row_order_indices]
  } else {
    genes_order <- rownames(gaussian_effects_t)
  }
  
  heatmap_gaussian <- Heatmap(
    gaussian_effects_t,
    name = "Effects (scaled)",
    top_annotation = col_anno_gaussian,
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (as.character(gaussian_adj_signif_t[i, j]) == " ") {
      } else if (as.character(gaussian_adj_signif_t[i, j]) == "·") {
        grid.text(gaussian_adj_signif_t[i, j], x, y, gp = gpar(fontsize = 12))
      } else {
        grid.text(
          paste0(log_pvalue_labels[i, j], "\n", gaussian_adj_signif_t[i, j]),
          x, y, gp = gpar(fontsize = 8)
        )
      }
    },
    col = colorRamp2(c(-max(abs(gaussian_effects_t)), 0, max(abs(gaussian_effects_t))), 
                     c("#4575B4", "white", "#D73027")),
    show_row_names = TRUE, row_names_side = "left",
    show_column_names = TRUE,
    cluster_rows = row_cluster,
    cluster_columns = FALSE,
    show_row_dend = show_row_dend && !isFALSE(row_cluster),
    row_dend_width = row_dend_width,
    column_names_gp = gpar(fontsize = 9),
    column_names_rot = 45,
    row_names_gp = gpar(fontsize = 9, fontface = "italic"),
    border = TRUE,
    rect_gp = gpar(col = "white", lwd = 1),
    height = nrow(gaussian_effects_t) * unit(8, "mm"),
    width = unit(ncol(gaussian_effects_t), "cm")
  )
  
  # forest plot of the binomial outcomes
  
  all_stats_df <- res_test$all_stats_df
  
  binomial_stats <- all_stats_df[all_stats_df$outcome %in% binomial_outcomes & 
                                   all_stats_df$predictor %in% colnames(matrix_effects), ]
  
  binomial_stats$CI_lower <- binomial_stats$CI_low
  binomial_stats$CI_upper <- binomial_stats$CI_high
  binomial_stats$OR <- binomial_stats$Coefficient
  binomial_stats$OR_lower <- binomial_stats$CI_lower
  binomial_stats$OR_upper <- binomial_stats$CI_upper
  
  binomial_names_map <- setNames(binomial_levels, binomial_outcomes)
  binomial_stats$outcome_label <- binomial_names_map[binomial_stats$outcome]
  binomial_stats$outcome_label <- factor(binomial_stats$outcome_label, levels = binomial_levels)
  binomial_stats <- binomial_stats[order(binomial_stats$outcome), ]
  
  phenotype_colors <- binomial_colors
  names(phenotype_colors) <- binomial_names_map[binomial_outcomes]
  
  n_genes <- length(genes_order)
  
  x_min <- or_axis_range[1]
  x_max <- or_axis_range[2]
  
  or_ticks_filtered <- or_ticks[or_ticks >= x_min & or_ticks <= x_max]
  
  # Create forest matrix with clustered row order
  forest_matrix <- matrix(1, nrow = n_genes, ncol = 1)
  rownames(forest_matrix) <- rownames(heatmap_gaussian@matrix)
  colnames(forest_matrix) <- " "
  
  forest_plot <- Heatmap(
    forest_matrix,
    name = " ",
    cell_fun = function(j, i, x, y, width, height, fill) {
      gene <- rownames(forest_matrix)[i]
      gene_data <- binomial_stats[binomial_stats$predictor == gene, ]
      
      if (nrow(gene_data) > 0) {
        n_outcomes <- nrow(gene_data)
        
        y_numeric <- convertY(y, "npc", valueOnly = TRUE)
        height_numeric <- convertHeight(height, "npc", valueOnly = TRUE)
        width_numeric <- convertWidth(width, "npc", valueOnly = TRUE)
        x_numeric <- convertX(x, "npc", valueOnly = TRUE)
        
        if (n_outcomes == 1) {
          y_positions <- y_numeric
        } else {
          y_offset <- height_numeric * 0.15
          y_positions <- seq(from = y_numeric - y_offset, to = y_numeric + y_offset, length.out = n_outcomes)
        }
        
        for (k in 1:n_outcomes) {
          outcome_data <- gene_data[k, ]
          
          cleaned <- clean_or_data(
            outcome_data$OR,
            outcome_data$OR_lower,
            outcome_data$OR_upper
          )
          
          if (!cleaned$valid) next
          
          or_val <- cleaned$or
          or_lower <- cleaned$lower
          or_upper <- cleaned$upper
          lower_truncated <- cleaned$lower_truncated
          upper_truncated <- cleaned$upper_truncated
          outcome_label <- outcome_data$outcome_label
          
          if (or_val < x_min || or_val > x_max) {
            if (or_val < x_min) {
              or_val_plot <- x_min
            } else {
              or_val_plot <- x_max
            }
          } else {
            or_val_plot <- or_val
          }
          
          if (or_lower < x_min) {
            or_lower <- x_min
            lower_truncated <- TRUE
          }
          if (or_upper > x_max) {
            or_upper <- x_max
            upper_truncated <- TRUE
          }
          
          or_norm <- or_to_coord(or_val_plot, x_min, x_max)
          or_lower_norm <- or_to_coord(or_lower, x_min, x_max)
          or_upper_norm <- or_to_coord(or_upper, x_min, x_max)
          
          or_norm <- max(0, min(1, or_norm))
          or_lower_norm <- max(0, min(1, or_lower_norm))
          or_upper_norm <- max(0, min(1, or_upper_norm))
          
          or_x <- x_numeric - width_numeric/2 + width_numeric * or_norm
          or_lower_x <- x_numeric - width_numeric/2 + width_numeric * or_lower_norm
          or_upper_x <- x_numeric - width_numeric/2 + width_numeric * or_upper_norm
          
          color <- phenotype_colors[outcome_label]
          current_y <- y_positions[k]
          
          or_x_unit <- unit(or_x, "npc")
          or_lower_x_unit <- unit(or_lower_x, "npc")
          or_upper_x_unit <- unit(or_upper_x, "npc")
          current_y_unit <- unit(current_y, "npc")
          
          grid.segments(or_lower_x_unit, current_y_unit, or_upper_x_unit, current_y_unit, 
                        gp = gpar(col = color, lwd = 2))
          
          grid.points(or_x_unit, current_y_unit, pch = 16, size = unit(2.5, "mm"), 
                      gp = gpar(col = color))
          
          cap_height_numeric <- height_numeric * 0.05
          cap_top_unit <- unit(current_y + cap_height_numeric, "npc")
          cap_bottom_unit <- unit(current_y - cap_height_numeric, "npc")
          
          if (show_truncation_arrows && lower_truncated) {
            arrow_size <- width_numeric * 0.02
            grid.polygon(
              x = unit(c(or_lower_x, or_lower_x + arrow_size, or_lower_x + arrow_size), "npc"),
              y = unit(c(current_y, current_y + cap_height_numeric, current_y - cap_height_numeric), "npc"),
              gp = gpar(fill = color, col = color)
            )
          } else {
            grid.segments(or_lower_x_unit, cap_bottom_unit, or_lower_x_unit, cap_top_unit, 
                          gp = gpar(col = color, lwd = 2))
          }
          
          if (show_truncation_arrows && upper_truncated) {
            arrow_size <- width_numeric * 0.02
            grid.polygon(
              x = unit(c(or_upper_x, or_upper_x - arrow_size, or_upper_x - arrow_size), "npc"),
              y = unit(c(current_y, current_y + cap_height_numeric, current_y - cap_height_numeric), "npc"),
              gp = gpar(fill = color, col = color)
            )
          } else {
            grid.segments(or_upper_x_unit, cap_bottom_unit, or_upper_x_unit, cap_top_unit, 
                          gp = gpar(col = color, lwd = 2))
          }
        }
        
        ref_norm <- or_to_coord(1, x_min, x_max)
        ref_x_unit <- unit(x_numeric - width_numeric/2 + width_numeric * ref_norm, "npc")
        ref_top_unit <- unit(y_numeric + height_numeric/2, "npc")
        ref_bottom_unit <- unit(y_numeric - height_numeric/2, "npc")
        
        grid.segments(ref_x_unit, ref_bottom_unit, ref_x_unit, ref_top_unit, 
                      gp = gpar(col = "gray50", lty = 2, lwd = 1))
      }
    },
    col = colorRamp2(c(0, 1), c("white", "white")),
    show_heatmap_legend = FALSE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    cluster_rows = FALSE,  # Already ordered to match heatmap
    cluster_columns = FALSE,
    column_names_gp = gpar(fontsize = 12),
    border = TRUE,
    rect_gp = gpar(col = "lightgray", lwd = 1),
    width = unit(4, "cm")
  )
  
  forest_legend <- Legend(
    labels = names(phenotype_colors),
    legend_gp = gpar(fill = phenotype_colors),
    title = "Outcomes",
    title_gp = gpar(fontsize = 10, fontface = "bold")
  )
  
  # combine
  
  combined_plot <- heatmap_gaussian + forest_plot
  
  ht_draw <- draw(combined_plot, 
                  annotation_legend_list = list(forest_legend),
                  padding = unit(c(3, 4, 15, 3), "mm"),
                  column_title = title,
                  column_title_gp = gpar(fontsize = 14, fontface = "bold"))
  
  # Draw forest plot axis using decorate, which operates in the heatmap body viewport
  decorate_heatmap_body(" ", {
    # Current viewport spans the full heatmap body: x in [0,1] = columns, y in [0,1] = rows
    # For a single-column heatmap, the full width is one cell
    
    n <- nrow(forest_matrix)
    
    # Axis line at bottom of body
    grid.segments(unit(0, "npc"), unit(0, "npc"), 
                  unit(1, "npc"), unit(0, "npc"),
                  gp = gpar(col = "black", lwd = 1))
    
    for (tick_val in or_ticks_filtered) {
      tick_norm <- or_to_coord(tick_val, x_min, x_max)
      tick_x <- unit(tick_norm, "npc")
      
      # Tick mark below the body
      grid.segments(tick_x, unit(0, "npc"), 
                    tick_x, unit(-2, "mm"),
                    gp = gpar(col = "black", lwd = 1))
      # Tick label
      grid.text(as.character(tick_val), tick_x, unit(-4, "mm"),
                gp = gpar(fontsize = 8, col = "black"))
    }
    
    # Axis title
    scale_label <- if (use_log_scale) "Odds Ratio - log scale (95% CI)" else "Odds Ratio (95% CI)"
    grid.text(scale_label, unit(0.5, "npc"), unit(-9, "mm"),
              gp = gpar(fontsize = 10, col = "black"))
  })
  
  return(list(
    plot = ht_draw,
    gaussian_data = gaussian_effects_t,
    binomial_data = binomial_stats,
    row_order = genes_order,
    row_clustering = row_cluster,
    legend = list(forest_legend)
  ))
}
