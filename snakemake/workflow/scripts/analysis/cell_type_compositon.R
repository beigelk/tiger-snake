library(tidyverse)

library(ggplot2)
library(ggpubr)
library(ggsignif)
library(rstatix)
library(rcartocolor)

library(sccomp)
library(Seurat)
library(vegan)


# -- FUNCTIONS ------------------------------------------------------------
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

composition_test = function(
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
  spacing_div_val = 1.8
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
  # NOT NECESSARY
  # Set the cache directory before any sccomp call
  # cache_stan_model_dir <- "/home/beigelk/.cmdstan/cmdstan-2.39.0"
  # utils::assignInNamespace("sccomp_stan_models_cache_dir", cache_stan_model_dir, ns = "sccomp")

  # ========================================================
  # COMPOSITION AND VARIABILITY
  # ========================================================
  # -- COMPOSITION ---------------------
  # sccomp_result_c =
  #   seurat_obj |>
  #   sccomp_estimate( 
  #     formula_composition = as.formula(paste("~", formula_comp_var)),
  #     sample = sample_col, 
  #     cell_group = cell_group_col_orig, 
  #     cores = 1,
  #     verbose = TRUE
  #   ) |> 
  #   # max_sampling_iterations is used to reduce draw file sizes
  #   sccomp_remove_outliers(cores = 1, verbose = FALSE, max_sampling_iterations = 2000) |>
  #   sccomp_test()

  # sccomp_result_c

  # -- VARIABILITY ---------------------
  # sccomp_result_v =
  #   seurat_obj |>
  #   sccomp_estimate( 
  #     formula_composition = as.formula(paste("~", formula_comp_var)),
  #     formula_variability = as.formula(paste("~", formula_comp_var)), 
  #     sample = sample_col, 
  #     cell_group = cell_group_col_orig, 
  #     cores = 1,
  #     verbose = TRUE
  #   ) |> 
  #   # max_sampling_iterations is used to reduce draw file sizes
  #   sccomp_remove_outliers(cores = 1, verbose = FALSE, max_sampling_iterations = 2000) |>
  #   sccomp_test()

  # sccomp_result_v

  # # -- PLOTTING ----------------------------------------
  # # Boxplot
  # pdf('sccomp_boxplot_composition.pdf', height = 8, width = 10)
  # # Boxplot + text annotations for p-values:
  # sccomp_result_c |> 
  #   sccomp_boxplot(factor = formula_comp_var) +
  #   # Extend the ylim to accomodate the label
  #   coord_cartesian(ylim = c(NA, 0.35)) +
  #   geom_text(
  #     data = sccomp_result_c %>% dplyr::filter(parameter == "22q11.2DS-NP"),
  #     aes(label = sprintf("FDR: %.3f", c_FDR)), 
  #     x = 2,
  #     y = 0.5,
  #     size = 2,
  #     alpha = 0.8
  #   ) +
  #   geom_text(
  #     data = sccomp_result_c %>% dplyr::filter(parameter == "22q11.2DS-SCZ"),
  #     aes(label = sprintf("FDR: %.3f", c_FDR)), 
  #     x = 3,
  #     y = 0.5,
  #     size = 2,
  #     alpha = 0.8
  #   )
  # dev.off()

  # # -- 1D Intervals --------------------------------
  # pdf('sccomp_1D_intervals.pdf', height = 6, width = 8)
  # sccomp_result_c |> 
  #   plot_1D_intervals()
  # dev.off()

  # # -- 2D Intervals ---------------------------------
  # pdf('sccomp_2D_intervals.pdf', height = 6, width = 8)
  # sccomp_result_c |> 
  #   plot_2D_intervals()
  # dev.off()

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
        cores      = 1,
        verbose    = FALSE
      ) |>
      sccomp_remove_outliers(cores = 1, verbose = FALSE) |>
      sccomp_test(contrasts = contrasts_vec)
  } else {
    sccomp_result_contrast <- seurat_obj |>
      sccomp_estimate(
        formula_composition = composition_formula,
        sample     = sample_col,
        cell_group = cell_group_col,
        cores      = 1,
        verbose    = FALSE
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
seu_obj = qs::qread(
  paste0(
    'output/22q_5prime_V3.1/results/04_analysis/',
    analysis_name, '_ALL/objects/22q_5prime_V3.1__',
    analysis_name, '_ALL__Seurat.qs'
  )
)

seu_obj_tcr = qs::qread(
  paste0('output/22q_5prime_V3.1/results/04_analysis/',
    analysis_name, '_TCR/objects/22q_5prime_V3.1__',
    analysis_name, '_TCR__Seurat.qs'
  )
)

# Column to color by
meta_col         = "Condition"
meta_col_orig    = "Full_Condition"
metadata_relevel = list(
  `Control` = "Control",
  `CH22` = "22q11.2DS NP",
  `CH22 + Psychosis` = "22q11.2DS SCZ"
)

# Sample or subject ID col
sample_id_col   = "sample.name"

# Column to group by (celltype, cloneSize, etc.)
cell_type_col = "Monaco_celltype_level_4"


# -- CELL TYPES -------------------------------------------------------------
# ALL CONDITIONS
composition_test(
  seurat_obj = seu_obj,
  meta_col = meta_col,
  meta_col_orig = meta_col_orig,
  meta_relevel = metadata_relevel,
  cell_group_col = cell_type_col,
  sample_col = sample_id_col,
  pal = c('#979797', '#093ec7', '#df4573'),
  remove_outliers = TRUE,
  test_name = paste0(analysis_name, "__22qSCZ_v_22qNP_v_Control_v3.3")
)

# 22q11.2DS v. CONTROL
composition_test(
  seurat_obj = seu_obj,
  meta_col = meta_col,
  meta_col_orig = "Condition",
  meta_relevel = list(Control = "Control", CH22 = "22q11.2DS"),
  cell_group_col = cell_type_col,
  sample_col = sample_id_col,
  pal = c('#979797', '#633fdc'),
  remove_outliers = TRUE,
  test_name = paste0(analysis_name, "__22q_v_Control_v3.3")
)

# 22q11.2DS SCZ v. 22q11.2DS NP
seu_obj_22q = subset(seu_obj, subset = Condition == "CH22")
composition_test(
  seurat_obj = seu_obj_22q,
  meta_col = meta_col,
  meta_col_orig = meta_col_orig,
  meta_relevel = metadata_relevel[2:3],
  cell_group_col = cell_type_col,
  sample_col = sample_id_col,
  pal = c('#093ec7', '#df4573'),
  remove_outliers = TRUE,
  test_name = paste0(analysis_name, "__22qSCZ_v_22qNP_v3.3")
)


# -- CLONE SIZE GROUPS ----------------------------------------------------
# clone_size_relevel = list(
#   `Single (0 < X <= 1)`            = "Single",
#   `Small (1 < X <= 5)`             = "Small",
#   `Medium (5 < X <= 20)`           = "Medium",
#   `Large (20 < X <= 100)`          = "Large",
#   `Hyperexpanded (100 < X <= 565)` = "Hyperexpanded"
# )
clone_size_relevel = list(
  `Single (0 < X <= 1)`            = "Single\n(0 < X <= 1)",
  `Small (1 < X <= 5)`             = "Small\n(1 < X <= 5)",
  `Medium (5 < X <= 20)`           = "Medium\n(5 < X <= 20)",
  `Large (20 < X <= 100)`          = "Large\n(20 < X <= 100)",
  `Hyperexpanded (100 < X <= 565)` = "Hyperexpanded\n(100 < X <= 565)"
)
composition_test(
  seurat_obj = seu_obj_tcr,
  meta_col = meta_col,
  meta_col_orig = meta_col_orig,
  meta_relevel = metadata_relevel,
  cell_group_col = "cloneSize",
  sample_col = sample_id_col,
  pal = c('#979797', '#093ec7', '#df4573'),
  lab_x = "Clone size",
  remove_outliers = TRUE,
  test_name = paste0(analysis_name, "__22qSCZ_v_22qNP_v_Control_cloneSize_v3.3"),
  y_max_adj = 0.2,
  spacing_div_val = 2
)
































# sig_df <- sccomp_result_contrast |>
#   mutate(
#     contrast = parameter,
#     signif = c_FDR < 0.05
#   ) |>
#   mutate(
#     contrast_clean = str_replace_all(contrast, "`", ""),
#     group1 = str_trim(str_split_fixed(contrast_clean, " - ", 2)[, 1]),
#     group2 = str_trim(str_split_fixed(contrast_clean, " - ", 2)[, 2])
#   )

# prop_df <- seurat_obj@meta.data |>
#   dplyr::group_by(!!sym(sample_col), !!sym(formula_comp_var)) |>
#   dplyr::count(!!sym(cell_group_col)) |>
#   dplyr::mutate(prop = n / sum(n)) |>
#   dplyr::ungroup()

# stat_df <- sccomp_result_contrast |>
#   mutate(
#     contrast = str_replace_all(parameter, "`", ""),
#     group1 = str_trim(str_split_fixed(gsub(formula_comp_var, '', contrast), " - ", 2)[,1]),
#     group2 = str_trim(str_split_fixed(gsub(formula_comp_var, '', contrast), " - ", 2)[,2]),
#     p.adj = c_FDR
#     ) |>
#     arrange(group1, group2) |>
#     mutate(
#       y.position = max(prop_df$prop, na.rm = TRUE) * (1.05 + 0.05 * row_number())
#     )

# prop_df[[formula_comp_var]] <- factor(
#   prop_df[[formula_comp_var]],
#   levels = c("Control", "22q11.2DS-NP", "22q11.2DS-SCZ")
# )


# # ----------------------------
# # 1. proportions
# # ----------------------------
# prop_df <- seurat_obj@meta.data |>
#   count(.data[[sample_col]], .data[[formula_comp_var]], .data[[cell_group_col]]) |>
#   group_by(.data[[sample_col]], .data[[formula_comp_var]]) |>
#   mutate(prop = n / sum(n)) |>
#   ungroup()

# cell_levels <- sort(unique(prop_df[[cell_group_col]]))
# group_levels <- sort(unique(prop_df[[formula_comp_var]]))
# n_groups <- length(group_levels)

# prop_df[[cell_group_col]] <- factor(prop_df[[cell_group_col]], levels = cell_levels)
# prop_df[[formula_comp_var]] <- factor(prop_df[[formula_comp_var]], levels = group_levels)

# # ----------------------------
# # 2. sccomp -> stat table
# # ----------------------------
# stat_df <- sccomp_result_contrast |>
#   mutate(
#     contrast = str_replace_all(parameter, "`", ""),
#     group1 = str_trim(str_split_fixed(gsub(formula_comp_var, "", contrast), " - ", 2)[,1]),
#     group2 = str_trim(str_split_fixed(gsub(formula_comp_var, "", contrast), " - ", 2)[,2]),
#     p.adj = round(c_FDR, 3),
#     cell_group = .data[[cell_group_col]]
#   ) |>
#   select(cell_group, group1, group2, p.adj) |>
#   rowwise() |>
#   mutate(
#     ord = list(sort(c(group1, group2))),
#     group1 = ord[[1]],
#     group2 = ord[[2]]
#   ) |>
#   ungroup()

# # ----------------------------
# # 3. compute numeric dodge positions
# # ----------------------------
# dodge_width <- 0.6
# box_width   <- dodge_width / n_groups

# # offset of each group level within its cell_group cluster
# group_offset <- setNames(
#   (seq_len(n_groups) - (n_groups + 1) / 2) * box_width,
#   group_levels
# )

# cell_pos <- setNames(seq_along(cell_levels), cell_levels)

# stat_df <- stat_df |>
#   mutate(
#     base_x = cell_pos[as.character(cell_group)],
#     xmin = base_x + group_offset[as.character(group1)],
#     xmax = base_x + group_offset[as.character(group2)]
#   )

# # ----------------------------
# # 4. y positions (per cell type)
# # ----------------------------
# y_max <- max(prop_df$prop, na.rm = TRUE)

# stat_df <- stat_df |>
#   group_by(cell_group) |>
#   arrange(group1, group2, .by_group = TRUE) |>
#   # mutate(y.position = y_max * (1.05 + 0.08 * row_number())) |>
#   mutate(y.position = y_max * (0.08 * row_number())) |>
#   ungroup()

# # ----------------------------
# # 5. plot
# # ----------------------------
# pdf('sccomp_boxplot_contrasts.pdf', height = 10, width = 16)
# ggplot(prop_df,
#        aes(x = .data[[cell_group_col]], y = prop, color = .data[[formula_comp_var]])) +
#   geom_boxplot(
#     outlier.shape = NA,
#     alpha = 0.6,
#     width = box_width,
#     position = position_dodge(dodge_width)
#   ) +
#   geom_jitter(aes(color = .data[[formula_comp_var]]),
#             position = position_dodge(0.8),
#             size = 1, alpha = 0.7) +
#   # stat_pvalue_manual(
#   #   stat_df,
#   #   xmin = "xmin",
#   #   xmax = "xmax",
#   #   y.position = "y.position",
#   #   label = "p.adj",
#   #   hide.ns = TRUE,
#   #   tip.length = 0.01
#   # ) +
#   geom_signif(
#     comparisons = list(
#       c("22q11.2DS-NP", "Control"),
#       c("22q11.2DS-SCZ", "Control"),
#       c("22q11.2DS-SCZ", "22q11.2DS-NP")
#     ),
#     map_signif_level = TRUE,
#     textsize = 6,
#     margin_top = 0.08,
#     step_increase = 0.05,
#     tip_length = 0.01,
#     orientation = "y"
#   ) +
#   theme_classic() +
#   theme(
#     plot.margin = unit(c(0.2, 0.2, 0.2, 2.5), "cm"),
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
#     axis.text.x = element_text(size = 12, angle = 40, hjust = 1),
#     legend.text = element_text(size = 12),
#     axis.title.x = element_text(size = 12),
#     axis.title.y = element_text(size = 12)
#   )
# dev.off()



# # ----------------------------
# # 2. sccomp stats -> clean table
# # ----------------------------
# # stat_df <- sccomp_result_contrast |>
# #   mutate(
# #     contrast = str_replace_all(parameter, "`", ""),
# #     group1 = str_trim(str_split_fixed(gsub(formula_comp_var, '', contrast), " - ", 2)[,1]),
# #     group2 = str_trim(str_split_fixed(gsub(formula_comp_var, '', contrast), " - ", 2)[,2]),
# #     p.adj = c_FDR
# #   ) |>
# #   select(group1, group2, p.adj) |>
  
# #   # force consistent ordering (CRITICAL)
# #   rowwise() |>
# #   mutate(
# #     ord = list(sort(c(group1, group2))),
# #     group1 = ord[[1]],
# #     group2 = ord[[2]]
# #   ) |>
# #   ungroup() |>
# #   select(group1, group2, p.adj)
# stat_df <- sccomp_result_contrast |>
#   mutate(
#     contrast = str_replace_all(parameter, "`", ""),
#     group1 = str_trim(str_split_fixed(gsub(formula_comp_var, "", contrast), " - ", 2)[,1]),
#     group2 = str_trim(str_split_fixed(gsub(formula_comp_var, "", contrast), " - ", 2)[,2]),
#     p.adj = c_FDR,
#     cell_group = Monaco_celltype_level_4   # <-- CRITICAL FIX
#   ) |>
#   select(cell_group, group1, group2, p.adj) |>
#   rowwise() |>
#   mutate(
#     ord = list(sort(c(group1, group2))),
#     group1 = ord[[1]],
#     group2 = ord[[2]]
#   ) |>
#   ungroup()

# # ----------------------------
# # 3. y positions (no overlap)
# # ----------------------------
# # y_max <- max(prop_df$prop, na.rm = TRUE)

# # stat_df <- stat_df |>
# #   arrange(group1, group2) |>
# #   mutate(
# #     y.position = y_max * (1.05 + 0.08 * row_number())
# #   )
# y_max <- max(prop_df$prop, na.rm = TRUE)

# stat_df <- stat_df |>
#   group_by(cell_group) |>
#   arrange(group1, group2, .by_group = TRUE) |>
#   mutate(
#     y.position = y_max * (1.05 + 0.08 * row_number())
#   ) |>
#   ungroup()

# # ----------------------------
# # 4. Plot
# # ----------------------------
# pdf('sccomp_boxplot.pdf', width = 20, height = 8)
# ggplot(prop_df, aes(x = .data[[formula_comp_var]], y = prop, fill = .data[[formula_comp_var]])) +
#   geom_boxplot(
#     outlier.shape = NA,
#     alpha = 0.6,
#     position = position_dodge(0.8)
#   ) +
#   geom_jitter(
#     aes(color = .data[[formula_comp_var]]),
#       # width = 0.15,
#       size = 1,
#       alpha = 0.7,
#       position = position_dodge(0.8)
#     ) +
#   stat_pvalue_manual(
#     stat_df,
#     label = "p.adj",
#     hide.ns = TRUE,
#     tip.length = 0.01,
#     step.increase = 0.05
#   ) +
#   theme_classic() +
#   theme(
#     plot.margin = unit(c(0.2, 0.2, 0.2, 2.5), "cm"),
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
#     axis.text.x = element_text(size = 12, angle = 40, hjust = 1),
#     legend.text = element_text(size = 12),
#     axis.title.x = element_text(size = 12),
#     axis.title.y = element_text(size = 12)
#   )
# dev.off()


# pdf('sccomp_boxplot.pdf', width = 20, height = 8)
# ggplot(prop_df, aes(x = .data[[cell_group_col]], y = prop)) +
#   geom_boxplot(
#     outlier.shape = NA,
#     alpha = 0.6,
#     position = position_dodge(0.8)
#   ) +
#   geom_jitter(
#     aes(color = .data[[formula_comp_var]]),
#       # width = 0.15,
#       size = 1,
#       alpha = 0.7,
#       position = position_dodge(0.8)
#     ) +
#   stat_pvalue_manual(
#     stat_df,
#     label = "p.adj",
#     hide.ns = TRUE,
#     tip.length = 0.01,
#     step.increase = 0.05
#   ) +
#   theme_classic() +
#   theme(
#     plot.margin = unit(c(0.2, 0.2, 0.2, 2.5), "cm"),
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
#     axis.text.x = element_text(size = 12, angle = 40, hjust = 1),
#     legend.text = element_text(size = 12),
#     axis.title.x = element_text(size = 12),
#     axis.title.y = element_text(size = 12)
#   )
# dev.off()


# # ----------------------------
# # 1. proportions
# # ----------------------------
# prop_df <- seurat_obj@meta.data |>
#   count(.data[[sample_col]], .data[[formula_comp_var]], .data[[cell_group_col]]) |>
#   group_by(.data[[sample_col]], .data[[formula_comp_var]]) |>
#   mutate(prop = n / sum(n)) |>
#   ungroup()

# # ensure correct ordering of x-axis groups
# prop_df[[formula_comp_var]] <- factor(
#   prop_df[[formula_comp_var]],
#   levels = unique(prop_df[[formula_comp_var]])
# )

# # ----------------------------
# # 2. sccomp -> stat table
# # ----------------------------
# stat_df <- sccomp_result_contrast |>
#   mutate(
#     contrast = str_replace_all(parameter, "`", ""),

#     group1 = str_trim(str_split_fixed(gsub(formula_comp_var, "", contrast), " - ", 2)[,1]),
#     group2 = str_trim(str_split_fixed(gsub(formula_comp_var, "", contrast), " - ", 2)[,2]),

#     p.adj = c_FDR,
#     cell_group = .data[[cell_group_col]]
#   ) |>
#   select(cell_group, group1, group2, p.adj) |>
#   rowwise() |>
#   mutate(
#     ord = list(sort(c(group1, group2))),
#     group1 = ord[[1]],
#     group2 = ord[[2]]
#   ) |>
#   ungroup()

# # ----------------------------
# # 3. MAP group names to x-axis POSITIONS
# # ----------------------------
# x_levels <- unique(prop_df[[cell_group_col]])

# stat_df <- stat_df |>
#   mutate(
#     x = cell_group,
#     xmin = group1,
#     xmax = group2
#   )

# # ----------------------------
# # 3. y positions (PER CELL TYPE)
# # ----------------------------
# y_max <- max(prop_df$prop, na.rm = TRUE)

# stat_df <- stat_df |>
#   group_by(cell_group) |>
#   arrange(group1, group2, .by_group = TRUE) |>
#   mutate(
#     y.position = y_max * (1.05 + 0.08 * row_number())
#   ) |>
#   ungroup()

# # ----------------------------
# # 4. PLOT (NO FACETS)
# # ----------------------------
# pdf('sccomp_boxplot_contrasts.pdf', height = 10, width = 12)
# ggplot(prop_df,
#        aes(
#          x = .data[[cell_group_col]],
#          y = prop,
#          color = .data[[formula_comp_var]]
#        )) +
#   geom_boxplot(outlier.shape = NA, alpha = 0.6,
#                position = position_dodge(0.8)) +
#   geom_jitter(aes(color = .data[[formula_comp_var]]),
#               position = position_dodge(0.8),
#               size = 1, alpha = 0.7) +
#   stat_pvalue_manual(
#     stat_df,
#     xmin = "group1",
#     xmax = "group2",
#     y.position = "y.position",
#     label = "p.adj",
#     hide.ns = TRUE,
#     tip.length = 0.01,
#     step.increase = 0.05
#   ) +
#   theme_classic() +
#   theme(
#     plot.margin = unit(c(0.2, 0.2, 0.2, 2.5), "cm"),
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
#     axis.text.x = element_text(size = 12, angle = 40, hjust = 1),
#     legend.text = element_text(size = 12),
#     axis.title.x = element_text(size = 12),
#     axis.title.y = element_text(size = 12)

#   )
# ggplot(prop_df, aes(x = .data[[formula_comp_var]], y = prop, fill = .data[[formula_comp_var]])) +
#   geom_boxplot(outlier.shape = NA, alpha = 0.6) +
#   geom_jitter(width = 0.15, size = 1, alpha = 0.7) +
#   stat_pvalue_manual(
#     stat_df,
#     xmin = "group1", xmax = "group2",
#     y.position = "y.position",
#     label = "p.adj", hide.ns = TRUE
#   ) +
#   facet_wrap(vars(.data[[cell_group_col]]), scales = "free_y") +
#   theme_classic()
# dev.off()











# plot_df <- sccomp_result_contrast |>
#   mutate(
#     factor_clean = str_replace_all(factor, "`", ""),
#     group1 = str_trim(str_split_fixed(factor_clean, " - ", 2)[,1]),
#     group2 = str_trim(str_split_fixed(factor_clean, " - ", 2)[,2]),
#     sig = c_FDR < 0.05
#   )

# stat_df <- sig_df |>
#   mutate(y.position = 1.05) |>
#   dplyr::select(cell_group = !!sym(cell_group_col),
#          group1, group2,
#          p.adj = c_FDR,
#          y.position)



# meta.by.id = seurat_obj@meta.data %>%
#     dplyr::select({{sample_col}}, {{formula_comp_var}}) %>%
#     remove_rownames() %>%
#     distinct()

# # Values to plot
# tbl = table(
#     get(cell_group_col, seurat_obj@meta.data),
#     get(sample_col, seurat_obj@meta.data)
#   ) %>%
#   as.data.frame.matrix() %>%
#   t() %>%
#   as.data.frame() %>%
#   mutate(across(everything(), as.numeric)) %>%
#   rownames_to_column('id') %>%
#   mutate(across(where(is.numeric)) / rowSums(across(where(is.numeric)))) %>%
#   left_join(meta.by.id, by = join_by('id' == {{sample_col}}))
# head(tbl)  

# cell.types = get(cell_group_col, seurat_obj@meta.data) %>% unique()
  
# tbl.pivot = tbl %>%
#   pivot_longer(cols = all_of(cell.types))

# tbl.pivot$name = factor(
#   tbl.pivot$name,
#   levels = rev(levels(seurat_obj@meta.data[, cell_group_col])))

# stat.test <- tbl.pivot %>%
#   group_by(name) %>%
#   left_join(sccomp_result_contrast %>% select(name, FDR), by = 'name')
    
#   # get rstatix object
#   stat.test <- stat.test %>%
#     add_xy_position(x = "name", dodge = 0.8) %>%
#     filter(FDR < 0.05) %>%
#     mutate(FDR = round(FDR, 3))


# bxp <- ggboxplot(
#     tbl.pivot,
#     x = "name",
#     y = "value", 
#     color = formula_comp_var,
#     # palette = pal,
#     legend = 'right',
#     ylab = 'Proportion of cells',
#     xlab = 'Cell type',
#     outlier.size = 0.1
#   ) + 
#   stat_pvalue_manual(
#     stat.test,
#     label = "FDR",
#     tip.length = 0.01,
#     step.increase = 0.05
#   ) +
#   theme(
#     plot.margin = unit(c(0.2, 0.2, 0.2, 2.5), "cm"),
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
#     axis.text.x = element_text(size = 12, angle = 40, hjust = 1),
#     legend.text = element_text(size = 12),
#     axis.title.x = element_text(size = 12),
#     axis.title.y = element_text(size = 12)

#   )










# sccomp_result_contrasts_sig = sccomp_result_contrast |>
#   dplyr::filter(c_FDR < 0.05)

# # Boxplot
# pdf('sccomp_boxplot_contrasts.pdf', height = 10, width = 12)
# # Boxplot + text annotations for p-values:
# sccomp_result_contrasts |> 
#   sccomp_boxplot(factor = formula_comp_var) +
#   # Extend the ylim to accomodate the label
#   coord_cartesian(ylim = c(NA, 0.5)) +
#   geom_text(
#     data = sccomp_result_contrasts_sig %>% dplyr::filter(parameter == "`Diagnosis22q11.2DS-NP` - `DiagnosisControl`"),
#     aes(label = sprintf("%.3f", round(c_FDR, 3))), 
#     x = 1.5,
#     y = 0.6,
#     size = 2,
#     alpha = 0.8
#   ) +
#   geom_text(
#     data = sccomp_result_contrasts_sig %>% dplyr::filter(parameter == "`Diagnosis22q11.2DS-SCZ` - `DiagnosisControl`"),
#     aes(label = sprintf("%.3f", round(c_FDR, 3))), 
#     x = 2,
#     y = 0.65,
#     size = 2,
#     alpha = 0.8
#   ) +
#   geom_text(
#     data = sccomp_result_contrasts_sig %>% dplyr::filter(parameter == "`Diagnosis22q11.2DS-SCZ` - `Diagnosis22q11.2DS-NP`"),
#     aes(label = sprintf("%.3f", round(c_FDR, 3))), 
#     x = 2.5,
#     y = 0.7,
#     size = 2,
#     alpha = 0.8
#   )
# dev.off()


# library(loo)

# # Fit first model
# model_with_factor_association = 
#   seurat_obj |>
#   sccomp_estimate( 
#     formula_composition = as.formula(paste("~", formula_comp_var)), 
#     sample = sample_col, 
#     cell_group = cell_group_col, 
#     inference_method = "hmc",
#     enable_loo = TRUE,
#     portable = FALSE,
#     verbose = FALSE,
#     max_sampling_iterations = 2000
#   )

# # Fit second model
# model_without_association = 
#   seurat_obj |>
#   sccomp_estimate( 
#     formula_composition = as.formula(paste("~", formula_comp_var)), 
#     sample = sample_col, 
#     cell_group = cell_group_col, 
#     inference_method = "hmc",
#     enable_loo = TRUE,
#     portable = FALSE,
#     verbose = FALSE,
#     max_sampling_iterations = 2000
#   )

# # Compare models
# loo_compare(
#    attr(model_with_factor_association, "fit")$loo(),
#    attr(model_without_association, "fit")$loo()
# )



# plots = sccomp_result_contrasts |> plot()

# plots$boxplot
# plots$credible_intervals_1D



# p = sccomp_result_contrasts |> sccomp_boxplot(factor = "Diagnosis")

# # Check what it's faceted by, and what's on the x-axis
# p$data |> head()
# p$facet$params$facets   # confirms the faceting variable, usually cell_group

# labels_df = sccomp_result_contrasts |>
#   filter(parameter == "`Diagnosis22q11.2DS-NP`  - DiagnosisControl") |>  # pick one contrast at a time
#   mutate(label = paste0("FDR = ", format.pval(c_FDR, digits = 2)))

# # labels_df = labels_df |>
# #   mutate(label = case_when(
# #     c_FDR < 0.001 ~ "***",
# #     c_FDR < 0.01  ~ "**",
# #     c_FDR < 0.05  ~ "*",
# #     TRUE ~ "ns"
# #   ))

# labels_df = labels_df |>
#   mutate(label = case_when(
#     c_FDR < 0.05 ~ as.character(round(c_FDR, 3)),
#     TRUE ~ "ns"
#   ))


# pdf('sccomp_boxplot_contrasts.pdf', height = 12, width = 14)
# p +
#   geom_text(
#     data = labels_df,
#     aes(x = Inf, y = Inf, label = label),
#     hjust = 2, vjust = 3,
#     inherit.aes = FALSE,
#     size = 3
#   )
# dev.off()
