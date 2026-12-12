###############################################################################
# File:     proportions.R
# Purpose:  Cells and percentage of cells per cell type and sample, with
#           boxplots by group and the propeller FDR on top
#
# Description:
#   From make_proportion_plots.R (AllCellTypeNumberPlots(),
#   AllCellTypePropPlots(), make_boxplot_cellnum_all() and the copies for
#   proportions; one function now draws both). Groups are compared with
#   t-tests for the bracket positions; the label is the propeller FDR when a
#   propeller table is given (cell types with FDR < 0.05), as before.
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "proportions.R"))
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(rstatix)
})


#' Cells and percent of cells per cell type and sample
#'
#' @param meta Cell metadata.
#' @param celltype_col,sample_col,group_col Columns.
#' @return Long table: sample, group, cell_type, n, pct.
cell_counts_by_sample <- function(meta, celltype_col, sample_col, group_col) {
  meta %>%
    filter(!is.na(.data[[celltype_col]])) %>%
    count(sample = .data[[sample_col]], group = .data[[group_col]], cell_type = .data[[celltype_col]]) %>%
    complete(nesting(sample, group), cell_type, fill = list(n = 0)) %>%
    group_by(sample) %>%
    mutate(pct = 100 * n / sum(n)) %>%
    ungroup()
}


#' Boxplot of one value per sample, by cell type and group
#'
#' @param tbl Output of cell_counts_by_sample().
#' @param value "n" or "pct".
#' @param pal Group colours (NULL = ggpubr default).
#' @param fdr Optional propeller table (cell_type, FDR).
#' @param title Plot title.
#' @return A ggplot.
proportion_boxplot <- function(tbl, value = c("pct", "n"), pal = NULL, fdr = NULL, title = NULL) {
  value <- match.arg(value)
  ylab <- if (value == "pct") "Percentage of cells (%)" else "Number of cells"
  d <- tbl %>% mutate(value = .data[[value]])
  g <- ggboxplot(d, x = "cell_type", y = "value", color = "group", palette = pal %||% "npg",
                 legend = "right", ylab = ylab, xlab = "Cell type", outlier.size = 0.1, title = title) +
    theme(axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
          plot.margin = unit(c(0.2, 0.2, 0.2, 1.2), "cm"))
  if (!is.null(fdr) && length(unique(d$group)) >= 2) {
    st <- d %>% group_by(cell_type) %>% filter(n_distinct(group) > 1) %>%
      t_test(value ~ group) %>%
      left_join(fdr %>% select(cell_type, FDR), by = "cell_type") %>%
      add_xy_position(x = "cell_type", dodge = 0.8) %>%
      filter(!is.na(FDR), FDR < 0.05) %>%
      mutate(FDR = signif(FDR, 2))
    if (nrow(st) > 0) g <- g + stat_pvalue_manual(st, label = "FDR", tip.length = 0.01, step.increase = 0.05)
  }
  g
}
