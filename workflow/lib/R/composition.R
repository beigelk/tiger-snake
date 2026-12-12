###############################################################################
# File:     composition.R
# Purpose:  Cell-type composition tests: PERMANOVA, sccomp contrasts, propeller
#
# Description:
#   From workflow/scripts/analysis/cell_type_compositon.R (composition_test(),
#   unchanged apart from removing commented-out code) and run_propeller() from
#   make_proportion_plots.R, which now takes the output file instead of
#   globals. composition_test() writes every file under the `test_name` prefix
#   (a path without extension). With no meta_relevel, the levels of meta_col
#   are used (first = reference).
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "composition.R"))
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})

#' sccomp contrasts: every level against the reference, then every pair
#'
#' @param meta_relevel Named list old level -> new level (order = level order).
#' @param formula_var Column in the composition formula.
#' @param reference_level Reference level.
#' @return Character vector of contrasts.
build_contrasts_from_relevel <- function(
  meta_relevel,
  formula_var,
  reference_level
) {
  recoded_levels <- unlist(meta_relevel, use.names = FALSE)
  other_levels <- setdiff(recoded_levels, reference_level)

  make_contrast <- function(var, level_a, level_b) {
    sprintf("`%s%s` - `%s%s`", var, level_a, var, level_b)
  }

  vs_reference <- sapply(other_levels, function(lvl) {
    make_contrast(formula_var, lvl, reference_level)
  })

  pairwise <- if (length(other_levels) >= 2) {
    combn(other_levels, 2, FUN = function(pair) {
      make_contrast(formula_var, pair[1], pair[2])
    })
  } else {
    character(0)
  }

  unname(c(vs_reference, pairwise))
}

#' Composition differences between groups: Bray-Curtis and Aitchison
#' PERMANOVA, dispersion check, sccomp contrasts (optionally removing
#' outliers) and a boxplot of the contrasts
#'
#' @param seurat_obj Seurat object (or cell metadata via the object).
#' @param meta_col Group column to test (made from meta_col_orig with
#'   meta_relevel when both are given).
#' @param sample_col Sample column.
#' @param cell_group_col Cell-type (or clone-size) column.
#' @param remove_outliers Run sccomp_remove_outliers() before testing.
#' @param pal Group colours (default: a CARTO palette).
#' @param test_name Output path prefix for every table and figure.
#' @param cores Cores for sccomp.
#' @param cache_stan_model Folder for sccomp's compiled Stan models (its own
#'   default is a path fixed when the conda package was built, under a home
#'   folder; the pipeline puts them in its cache folder instead).
#' @return Nothing; called for its files.
composition_test <- function(
  seurat_obj,
  meta_col,
  meta_col_orig = NULL,
  meta_relevel = NULL,
  sample_col,
  cell_group_col,
  cell_group_col_orig = NULL,
  cell_group_relevel = NULL,
  remove_outliers = FALSE,
  pal = NULL,
  test_name,
  lab_x = 'Cell type',
  y_max_adj = 0.1,
  spacing_div_val = 1.8,
  cores = 1,
  cache_stan_model = file.path(Sys.getenv("XDG_CACHE_HOME", tempdir()), "sccomp_models")
) {

  # ////////////////////////////////////////////////////////////////////////////////////////////////
  # CREATE NEW COLUMN WITH RELEVELED METADATA TO TEST
  # ////////////////////////////////////////////////////////////////////////////////////////////////
  # -- Metadata releveling
  if (!is.null(meta_col_orig) && !is.null(meta_relevel)) {

    meta_map <- unlist(meta_relevel)

    seurat_obj@meta.data <- seurat_obj@meta.data %>%
      mutate(
        !!meta_col := recode(
          as.character(.data[[meta_col_orig]]),
          !!!meta_map
        )
      )

    seurat_obj@meta.data[[meta_col]] <- factor(
      seurat_obj@meta.data[[meta_col]],
      levels = unname(meta_map)
    )
  }
  
  # -- Cell group releveling
  if (!is.null(cell_group_col_orig) && !is.null(cell_group_relevel)) {

    cell_group_map <- unlist(cell_group_relevel)

    seurat_obj@meta.data <- seurat_obj@meta.data %>%
      mutate(
        !!cell_group_col := recode(
          as.character(.data[[cell_group_col_orig]]),
          !!!cell_group_map
        )
      )

    seurat_obj@meta.data[[cell_group_col]] <- factor(
      seurat_obj@meta.data[[cell_group_col]],
      levels = unname(cell_group_map)
    )
  }

  # -- No relevel given: use the column's own levels (first = reference)
  if (is.null(meta_relevel)) {
    lv <- if (is.factor(seurat_obj@meta.data[[meta_col]])) levels(droplevels(seurat_obj@meta.data[[meta_col]])) else sort(unique(as.character(seurat_obj@meta.data[[meta_col]])))
    meta_relevel <- as.list(setNames(lv, lv))
    seurat_obj@meta.data[[meta_col]] <- factor(as.character(seurat_obj@meta.data[[meta_col]]), levels = lv)
  }

  # -- New columns
  seurat_obj@meta.data$sample_id = seurat_obj@meta.data[[sample_col]] 
  seurat_obj@meta.data$group     = seurat_obj@meta.data[[meta_col]] 
  seurat_obj@meta.data$cell_type = seurat_obj@meta.data[[cell_group_col]] 


  # ////////////////////////////////////////////////////////////////////////////////////////////////
  # 
  # ////////////////////////////////////////////////////////////////////////////////////////////////
  ## ============================================================
  ## Testing overall cell type composition differences
  ## between disease and control groups in a Seurat object
  ##
  ## Requires: Seurat, dplyr, tidyr, vegan, compositions (or robCompositions)
  ## ============================================================
  ## ------------------------------------------------------------
  ## STEP 0: Build a sample x cell-type PROPORTION matrix
  ## ------------------------------------------------------------
  ## Assumes seurat_obj@meta.data has:
  ##   - "sample_id" : one row per cell, identifies patient/sample
  ##   - "group"     : disease vs control (per sample)
  ##   - "cell_type" : cell type annotation per cell

  meta <- seurat_obj@meta.data

  comp_df <- meta %>%
    count(sample_id, group, cell_type) %>%
    group_by(sample_id) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()

  # Wide format: rows = samples, columns = cell types (proportions)
  prop_wide <- comp_df %>%
    select(sample_id, group, cell_type, prop) %>%
    pivot_wider(names_from = cell_type, values_from = prop, values_fill = 0)

  # Separate metadata (sample_id, group) from the proportion matrix
  sample_meta <- prop_wide %>% select(sample_id, group)
  prop_matrix <- prop_wide %>% select(-sample_id, -group) %>% as.matrix()
  rownames(prop_matrix) <- prop_wide$sample_id

  ## ============================================================
  ## BASIC PERMANOVA
  ## ============================================================
  dist_mat <- vegdist(prop_matrix, method = "bray")
  print(dist_mat)
  print(sample_meta)

  # PERMANOVA: does composition differ between groups?
  set.seed(123)
  permanova_res <- vegan::adonis2(
    dist_mat ~ group,
    data = sample_meta,
    permutations = 999
  )

  print(permanova_res)
  ## R2 = variance explained by group
  ## Pr(>F) = permutation-based p-value for the global test

  ## Optional: check homogeneity of dispersion (important! PERMANOVA
  ## can be significant due to differences in variance, not just mean)
  disp_res <- betadisper(dist_mat, sample_meta$group)
  anova(disp_res)

  sink(paste0(test_name, "__PERMANOVA_results.txt"))
  print(permanova_res)
  sink()

  sink(paste0(test_name, "__betadisper_results.txt"))
  print(anova(disp_res))
  sink()

  ## ============================================================
  ## PERMANOVA on Aitchison distance
  ## ============================================================
  ## ------------------------------------------------------------
  ## Handle zeros before log-ratio transforms (CLR/Aitchison needs
  ## strictly positive values). Standard trick: pseudo-count / 
  ## multiplicative zero replacement.
  ## ------------------------------------------------------------
  zero_replace <- function(mat, delta = 0.65) {
    # Simple pseudo-count approach (fine for most single-cell use cases).
    # For rigorous zero replacement, use robCompositions::cmultRepl() instead.
    mat[mat == 0] <- delta * min(mat[mat > 0]) 
    # renormalize so rows sum to 1 again
    mat / rowSums(mat)
  }

  prop_matrix_nz <- zero_replace(prop_matrix)

  ## ------------------------------------------------------------
  ## CLR (centered log-ratio) transform -> then Euclidean distance
  ## on CLR-transformed data IS the Aitchison distance.
  ## ------------------------------------------------------------
  clr_transform <- function(mat) {
    log_mat <- log(mat)
    sweep(log_mat, 1, rowMeans(log_mat), "-")
  }

  clr_matrix <- clr_transform(prop_matrix_nz)

  # Aitchison distance = Euclidean distance on CLR-transformed data
  dist_aitchison <- dist(clr_matrix, method = "euclidean")

  # PERMANOVA: does composition differ between groups?
  set.seed(123)
  permanova_res <- vegan::adonis2(
    dist_aitchison ~ group,
    data = sample_meta,
    permutations = 999
  )

  print(permanova_res)
  ## R2 = variance explained by group
  ## Pr(>F) = permutation-based p-value for the global test

  ## Optional: check homogeneity of dispersion (important! PERMANOVA
  ## can be significant due to differences in variance, not just mean)
  disp_res <- betadisper(dist_aitchison, sample_meta$group)
  anova(disp_res)
  ## If this is significant, PERMANOVA result may partly reflect
  ## differing within-group variability rather than differing centroids


  # ////////////////////////////////////////////////////////////////////////////////////////////////
  # ////////////////////////////////////////////////////////////////////////////////////////////////
  # // SCCOMP
  # ////////////////////////////////////////////////////////////////////////////////////////////////
  # ////////////////////////////////////////////////////////////////////////////////////////////////

  # ========================================================
  # COMPOSITION BY CONTRAST
  # ========================================================

  # ---- 1. Build the formula dynamically ----
  # reformulate() builds a proper formula object from a string
  # composition_formula <- reformulate(meta_col, intercept = FALSE)
  # equivalent to: as.formula(paste0("~ 0 + ", meta_col))
  composition_formula <- as.formula(paste0("~ 0 + ", meta_col))

  composition_formula

  # ---- 2. Build contrasts dynamically ----
  # The coefficient names sccomp/model.matrix generates are: <meta_col><level>
  contrasts_vec <- build_contrasts_from_relevel(
    meta_relevel,
    meta_col,
    reference_level = meta_relevel[[1]]
  )

  # ---- 3. Run sccomp with both dynamic pieces ----
  if (remove_outliers) {
    sccomp_result_contrast <- seurat_obj |>
      sccomp_estimate(
        formula_composition = composition_formula,
        sample     = sample_col,
        cell_group = cell_group_col,
        cores      = cores,
        verbose    = FALSE,
        cache_stan_model = cache_stan_model
      ) |>
      sccomp_remove_outliers(cores = cores, verbose = FALSE, cache_stan_model = cache_stan_model) |>
      sccomp_test(contrasts = contrasts_vec)
  } else {
    sccomp_result_contrast <- seurat_obj |>
      sccomp_estimate(
        formula_composition = composition_formula,
        sample     = sample_col,
        cell_group = cell_group_col,
        cores      = cores,
        verbose    = FALSE,
        cache_stan_model = cache_stan_model
      ) |>
      sccomp_test(contrasts = contrasts_vec)
  }

  readr::write_tsv(
    x = sccomp_result_contrast |>
      dplyr::select(-c(factor, c_rhat, c_ess_bulk, c_ess_tail)),
    file = paste0(test_name, "__sccomp_results_raw.tsv")
  )

  readr::write_tsv(
    x = sccomp_result_contrast |>
      dplyr::select(-c(factor, c_rhat, c_ess_bulk, c_ess_tail)) %>%
      dplyr::mutate(
        contrast = str_replace_all(parameter, "`", ""),
        group1 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 1]),
        group2 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 2]),
        p.adj = c_FDR,
        cell_group = .data[[cell_group_col]]
      ),
    file = paste0(test_name, "__sccomp_results.tsv")
  )

  # -- PREPARE BOXPLOT -----------------------------
  # ----------------------------
  # proportions
  # ----------------------------
  prop_df <- seurat_obj@meta.data |>
    count(.data[[sample_col]], .data[[meta_col]], .data[[cell_group_col]]) |>
    group_by(.data[[sample_col]], .data[[meta_col]]) |>
    mutate(prop = n / sum(n)) |>
    ungroup()

  cell_levels <- sort(unique(prop_df[[cell_group_col]]))
  group_levels <- sort(unique(prop_df[[meta_col]]))
  n_groups <- length(group_levels)

  prop_df[[cell_group_col]] <- factor(prop_df[[cell_group_col]], levels = cell_levels)
  prop_df[[meta_col]] <- factor(prop_df[[meta_col]], levels = group_levels)

  # ----------------------------
  # sccomp -> stat table
  # ----------------------------
  stat_df_all <- sccomp_result_contrast |>
    mutate(
      contrast = str_replace_all(parameter, "`", ""),
      group1 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 1]),
      group2 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 2]),
      p.adj = c_FDR,
      cell_group = .data[[cell_group_col]]
    ) |>
    select(cell_group, group1, group2, p.adj) |>
    mutate(
      pos1 = match(group1, group_levels),
      pos2 = match(group2, group_levels),
      new_group1 = ifelse(pos1 <= pos2, group1, group2),
      new_group2 = ifelse(pos1 <= pos2, group2, group1),
      group1 = new_group1,
      group2 = new_group2,
      comparison = paste(group1, group2, sep = " vs ")
    ) |>
    select(-pos1, -pos2, -new_group1, -new_group2)

  readr::write_tsv(
    x = sccomp_result_contrast |>
      mutate(
        contrast = str_replace_all(parameter, "`", ""),
        group1 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 1]),
        group2 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 2]),
        p.adj = c_FDR,
        cell_group = .data[[cell_group_col]],
        label = case_when(
          p.adj < 0.001 ~ "***",
          p.adj < 0.01  ~ "**",
          p.adj < 0.05  ~ "*",
          TRUE          ~ "ns"
        )
      ) |>
      dplyr::select(cell_group, group1, group2, p.adj, label) |>
      arrange(cell_group),
    file = paste0(test_name, "__sccomp_pvals.tsv")
  )

  readr::write_tsv(
    x = sccomp_result_contrast |>
      mutate(
        contrast = str_replace_all(parameter, "`", ""),
        group1 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 1]),
        group2 = str_trim(str_split_fixed(gsub(meta_col, "", contrast), " - ", 2)[, 2]),
        p.adj = round(c_FDR, 3),
        cell_group = .data[[cell_group_col]],
        label = case_when(
          p.adj < 0.001 ~ "***",
          p.adj < 0.01  ~ "**",
          p.adj < 0.05  ~ "*",
          TRUE          ~ "ns"
        )
      ) |>
      dplyr::select(cell_group, group1, group2, p.adj, label) |>
      
      filter(p.adj < 0.05) |>
      arrange(cell_group),
    file = paste0(test_name, "__sccomp_pvals_significant.tsv")
  )

  # ----------------------------
  # global, fixed order of comparison pairs
  # ----------------------------
  comparison_levels <- stat_df_all |>
    distinct(comparison) |>
    arrange(comparison) |>
    pull(comparison)

  stat_df_all$comparison <- factor(stat_df_all$comparison, levels = comparison_levels)

  stat_df <- stat_df_all |>
      mutate(
        comparison_level = as.integer(comparison),
      ) |>
      mutate(
        comparison_level = case_when(
          comparison_level %in% c(1, 2) ~ 1,
          comparison_level %in% c(3) ~ 2
        )
      ) |>
    filter(p.adj < 0.05) 

  if (!is.null(prop_df)) {
    # ----------------------------
    # params
    # ----------------------------
    sigpt_size = 1.7
    sigline_size = 0.27

    y_ax_max <- round(max(prop_df$prop), 1) + 0.1
    y_max <- round(max(prop_df$prop, na.rm = TRUE), 1) + y_max_adj
    tick_height <- y_max * 0.018
    spacing_div <- spacing_div_val

    padj_nudge_y <- -0.0045

    # ----------------------------
    # y positions
    # ----------------------------
    stat_df <- stat_df |>
      mutate(
        y_position = y_max * (0.8 + 0.1 * comparison_level / spacing_div)
      )

    dodge_width <- 0.9
    box_width   <- dodge_width / n_groups

    group_offset <- setNames(
      (seq_len(n_groups) - (n_groups + 1) / 2) * box_width,
      group_levels
    )

    cell_pos <- setNames(seq_along(cell_levels), cell_levels)

    tick_adjust = 0.06

    stat_df <- stat_df |>
      mutate(
        base_x = cell_pos[as.character(cell_group)],
        xmin = base_x + group_offset[as.character(group1)],
        xmax = base_x + group_offset[as.character(group2)],
        label = case_when(
          p.adj < 0.001 ~ "***",
          p.adj < 0.01  ~ "**",
          p.adj < 0.05  ~ "*",
          TRUE          ~ "ns"
        )
      ) |>
      mutate(
        xmin = case_when(
          group1 == group_levels[round(n_groups / 2, 0)] & group2 == group_levels[n_groups] ~ xmin + tick_adjust,
          TRUE ~ xmin
        ),
        xmax = case_when(
          group2 == group_levels[round(n_groups / 2, 0)] & group1 == group_levels[1]        ~ xmax - tick_adjust,
          TRUE ~ xmax
        )
      )

    # ----------------------------
    # plot
    # ----------------------------
    # -- ALTERNATIVE METHOD WITHOUT GGPUBR -----------------------
    # --
    # p = ggplot(
    #     prop_df,
    #     aes(x = .data[[cell_group_col]], y = prop, color = .data[[meta_col]])
    #   ) +
    #   geom_boxplot(
    #     outlier.shape = NA,
    #     alpha = 0.6,
    #     width = box_width,
    #     position = position_dodge(dodge_width)
    #   ) +
    #   geom_point(
    #     aes(color = .data[[meta_col]]),
    #     position = position_jitterdodge(
    #       jitter.width = 0.1,
    #       dodge.width = dodge_width),
    #     size = 0.1,
    #     alpha = 0.7
    #   ) +
    # --

    # -- ALTERNATIVE METHOD WITH GGPUBR --------------------------
    # --
    if (is.null(pal)) {
      n_meta = length(unique(prop_df[[meta_col]]))
      pal_name <- "Prism"
      pal = colorRampPalette(carto_pal(name = pal_name))(n_meta)
    } else {
      pal = pal
    }

    # --
    p = ggpubr::ggboxplot(
      prop_df,
      x = cell_group_col,
      y = "prop", 
      color = meta_col,
      ylab = 'Proportion of cells',
      xlab = lab_x,
      palette = pal,
      legend = 'right',
      outlier.size = 0.15,
      width = 0.6,
      linewidth = 0.3
    ) +
    # --
    # bracket lines for signif
    geom_segment(
      data = stat_df,
      aes(x = xmin, xend = xmax, y = y_position, yend = y_position),
      linewidth = sigline_size,
      inherit.aes = FALSE
    ) +
    # bracket "tips" (little vertical ticks) - optional
    geom_segment(
      data = stat_df,
      aes(x = xmin, xend = xmin, y = y_position, yend = y_position - tick_height),
      linewidth = sigline_size,
      inherit.aes = FALSE
    ) +
    geom_segment(
      data = stat_df,
      aes(x = xmax, xend = xmax, y = y_position, yend = y_position - tick_height),
      linewidth = sigline_size,
      inherit.aes = FALSE
    ) +
    # label
    geom_text(
      data = stat_df,
      aes(x = (xmin + xmax) / 2, y = y_position, label = label),
      vjust = -0.0001,
      size = sigpt_size,
      nudge_y = padj_nudge_y,
      inherit.aes = FALSE
    ) +
    ylim(0, y_ax_max) +
    theme_classic() +
    theme(
      axis.line = element_line(linewidth = 0),
      plot.margin = unit(c(0.2, 0, 0.2, 0.5), "cm"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      axis.title.x = element_text(size = 10),
      axis.text.x = element_text(size = 8, angle = 60, hjust = 1),
      axis.title.y = element_text(size = 10),
      axis.text.y = element_text(size = 8),
      legend.box.margin = unit(c(0.2, 0.1, 0.2, -0.3), "cm"),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 10),
      legend.key.size = unit(3, "mm"),
      legend.key.width = unit(0.1, "mm"),
      legend.key.spacing.y = unit(0.3, "mm")
    )

    n_cell_groups = length(unique(seurat_obj@meta.data$cell_type))

    if (n_cell_groups < 10) {
      h = 4
      w = 4
    } else {
      h = 4
      w = 8
    }

    pdf(
      paste0(test_name, '__sccomp_boxplot_contrasts', '.pdf'),
      height = h,
      width = w
    )
    print(p)
    dev.off()

    png(
      paste0(test_name, '__sccomp_boxplot_contrasts', '.png'),
      height = h,
      width = w,
      res = 600,
      units = "in"
    )
    print(p)
    dev.off()
  }
}


# -- SETTINGS ---------------------------------------------------------------
set.seed(123)


# -- LOAD ------------------------------------------------------------------
analysis_name = 'MAIN_ANALYSIS'
# analysis_name = 'SUB_ANALYSIS'


#' speckle::propeller test of cell-type proportions between groups
#'
#' @param seu Seurat object.
#' @param anno.col,id.col,var.col Cell-type, sample and group columns.
#' @param outfile TSV to write (one row per cell type).
#' @param transform "logit" (default) or "asin".
#'
#' @return The propeller data frame, invisibly.
run_propeller <- function(seu, anno.col, id.col, var.col, outfile, transform = "logit") {
  cell_info <- seu@meta.data[, c(anno.col, id.col, var.col)]
  res <- speckle::propeller(
    clusters = cell_info[[anno.col]], sample = cell_info[[id.col]],
    group = cell_info[[var.col]], transform = transform
  )
  res <- tibble::rownames_to_column(as.data.frame(res), "cell_type")
  dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(res, outfile)
  log_message(sprintf("propeller: %d cell types, %d with FDR < 0.05", nrow(res), sum(res$FDR < 0.05, na.rm = TRUE)), "INFO")
  invisible(res)
}
