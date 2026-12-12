# =============================================================================
# DE + fgsea PIPELINE
#
# Usage:
#   1. Edit the CFG block below.
#   2. source() this file (or run it top to bottom).
#   3. Run:
#        de_results    <- RunDE()
#        fgsea_results <- RunFgsea(de_results)
#   4. Re-plot anything later straight from disk with LoadAndPlotVolcano() /
#      LoadAndPlotFgsea() -- no need to re-run FindMarkers() or fgsea().
# =============================================================================

library(tidyverse)
library(qs)
library(Seurat)
library(ggrepel)
library(ggtext)
library(msigdbr)
library(fgsea)
library(readr)
library(openxlsx)
library(data.table)

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------

# =============================================================================
# CONFIG -- edit this block only
# =============================================================================

# CFG <- list(

#   # -- Seurat / DE ------------------------------------------------------------
#   seurat_obj        = NULL,              # <- set this, e.g. my_seurat
#   celltype_col      = "cell_type",
#   condition_col     = "condition",
#   condition_levels  = c("control", "disease1", "disease2"),
#   assay             = "RNA",
#   test_use          = "wilcox",
#   min_cells         = 3,

#   de_output_prefix  = "results/pairwise_DE",
#   filter_log2fc     = 0.25,
#   filter_padj       = 0.05,
#   log2fc_col        = "avg_log2FC",
#   padj_col          = "p_val_adj",
#   label_col         = "gene",

#   volcano_height    = 5,
#   volcano_width     = 6,
#   volcano_res       = 600,
#   volcano_top_n_labels = 10,   # genes labeled per direction on volcano plots

#   # -- fgsea --------------------------------------------------------------
#   fgsea_output_prefix = "results/fgsea",
#   pathway_species      = "Homo sapiens",
#   pathway_category     = "H",        # msigdbr category, e.g. "H", "C2", "C5"
#   pathway_subcategory  = NULL,       # e.g. "CP:KEGG", "GO:BP"
#   pathway_name         = "hallmark", # short label used in filenames/titles
#   fgsea_min_size       = 30,
#   fgsea_max_size       = 500,
#   fgsea_padj_thresh    = 0.05,
#   fgsea_top_n          = 10,
#   fgsea_res            = 600,

#   verbose = TRUE
# )

seurat_infile = 'output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs'


# Load Seurat object
# ------------------------------------------------------------------------------
log_message(msg = sprintf('Loading Seurat file.'), level = 'INFO')
seu = qread(file = seurat_infile)
log_message(
  msg = sprintf(
      'Loaded Seurat file.\nSeurat total number of cells: %s\n',
      ncol(seu)
  ),
  level = 'INFO'
)
# ------------------------------------------------------------------------------

# Subset to keep only the "B cells" in annotation scheme celltype_level_1
# ------------------------------------------------------------------------------
subset_anno_var = "Monaco_celltype_level_1"
subset_anno_val = "B cells"
seu_sub = subset(
    seu,
    subset = !!sym(subset_anno_var) == subset_anno_val
)
DimPlot(seu_sub, group.by = subset_anno_var)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
anno_var = "Monaco_celltype_level_4"
condition_var = "Full_Condition"
DimPlot(seu_sub, group.by = anno_var)
# ------------------------------------------------------------------------------

# CFG <- list(

#   # -- Seurat / DE ------------------------------------------------------------
#   seurat_obj        = seu_sub,              # <- set this, e.g. my_seurat
#   celltype_col      = "Monaco_celltype_level_4",
#   condition_col     = "Full_Condition",
#   condition_levels  =  c(
#     "Control",
#     "CH22",
#     "CH22 + Psychosis"
#   ),
#   assay             = "RNA",
#   test_use          = "wilcox",
#   min_cells         = 3,

#   de_output_prefix  = "bcells/pairwise_DE",
#   filter_log2fc     = 0.25,
#   filter_padj       = 0.05,
#   log2fc_col        = "avg_log2FC",
#   padj_col          = "p_val_adj",
#   label_col         = "gene",

#   volcano_height    = 5,
#   volcano_width     = 6,
#   volcano_res       = 600,
#   volcano_top_n_labels = 10,   # genes labeled per direction on volcano plots

#   # -- fgsea --------------------------------------------------------------
#   fgsea_output_prefix = "bcells/fgsea",
#   pathway_species      = "Homo sapiens",
#   pathway_category     = "H",        # msigdbr category, e.g. "H", "C2", "C5"
#   pathway_subcategory  = NULL,       # e.g. "CP:KEGG", "GO:BP"
#   pathway_name         = "hallmark", # short label used in filenames/titles
#   fgsea_min_size       = 30,
#   fgsea_max_size       = 500,
#   fgsea_padj_thresh    = 0.05,
#   fgsea_top_n          = 10,
#   fgsea_res            = 600,

#   verbose = TRUE
# )

# CFG <- list(

#   # -- Seurat / DE ------------------------------------------------------------
#   seurat_obj        = seu_sub,              # <- set this, e.g. my_seurat
#   celltype_col      = "Monaco_celltype_level_4",
#   condition_col     = "Full_Condition",
#   condition_levels  =  c(
#     "Control",
#     "CH22",
#     "CH22 + Psychosis"
#   ),
#   assay             = "RNA",
#   test_use          = "wilcox",
#   min_cells         = 3,

#   de_output_prefix  = "bcells/pairwise_DE",
#   filter_log2fc     = 0.25,
#   filter_padj       = 0.05,
#   log2fc_col        = "avg_log2FC",
#   padj_col          = "p_val_adj",
#   label_col         = "gene",

#   volcano_height    = 5,
#   volcano_width     = 6,
#   volcano_res       = 600,
#   volcano_top_n_labels = 10,   # genes labeled per direction on volcano plots

#   # -- fgsea --------------------------------------------------------------
#   fgsea_output_prefix = "bcells/fgsea",
#   pathway_species      = "Homo sapiens",
#   pathway_category     = "C2",        # msigdbr category, e.g. "H", "C2", "C5"
#   pathway_subcategory  = "CP:WIKIPATHWAYS",       # e.g. "CP:KEGG", "GO:BP"
#   pathway_name         = "C2CP-WIKIPATHWAYS", # short label used in filenames/titles
#   fgsea_min_size       = 50,
#   fgsea_max_size       = 500,
#   fgsea_padj_thresh    = 0.05,
#   fgsea_top_n          = 10,
#   fgsea_res            = 600,

#   verbose = TRUE
# )


# =============================================================================
# Generic utility functions
# =============================================================================

#' Log a message with a timestamp and level
#'
#' Prints a formatted, color-coded log message including a timestamp and
#' level, optionally to a connection other than stdout.
#'
#' @param msg Character. The message to log.
#' @param level Character. Log level (e.g. "INFO", "ERROR", "DEBUG").
#' @param con Connection to write to. Default stdout().
#'
#' @return NULL. Called for side effects.
#' @export
log_message <- function(msg, level = "INFO", con = stdout()) {

  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

  colors <- c(
    "START" = "\033[33m",
    "INFO"  = "\033[97m",
    "PLOT"  = "\033[38;5;240m",
    "WARN"  = "\033[38;5;208m",
    "ERROR" = "\033[31m",
    "DEBUG" = "\033[34m",
    "MSG"   = "\033[77m",
    "DONE"  = "\033[32m"
  )

  reset <- "\033[0m"

  level <- toupper(level)
  level_fmt <- sprintf("%5s", level)

  color <- colors[[level]]
  if (is.null(color)) color <- "\033[37m"

  line <- sprintf("%s[%s] [%s] %s%s\n", color, timestamp, level_fmt, msg, reset)

  if (!is.null(con)) {
    cat(line, file = con, append = TRUE)
    flush(con)
  }
}


#' Save a plot as both PDF and PNG
#'
#' @param plot A plot object (ggplot or base R plot).
#' @param filename Character. Output path without extension.
#' @param h,w Numeric. Height/width in inches (aliases for height/width).
#' @param height,width Numeric. Height/width in inches; override h/w.
#' @param res Numeric. PNG resolution (dpi). Default 600.
#' @param log Logical. Log a message on success. Default TRUE.
#'
#' @return Invisibly returns NULL.
#' @export
plot_pdf_and_png <- function(
    plot, filename, h = NULL, w = NULL, height = NULL, width = NULL,
    res = 600, log = TRUE
) {

  h <- if (!is.null(height)) height else h
  w <- if (!is.null(width))  width  else w

  if (is.null(h) || is.null(w)) {
    stop("You must supply height/width (h/w or height/width).")
  }

  tryCatch({

    pdf_file <- paste0(filename, ".pdf")
    grDevices::pdf(pdf_file, height = h, width = w)
    print(plot)
    grDevices::dev.off()

    png_file <- paste0(filename, ".png")
    grDevices::png(png_file, height = h, width = w, res = res, units = "in")
    print(plot)
    grDevices::dev.off()

    if (isTRUE(log)) {
      log_message(sprintf("Saved plot to %s and %s", pdf_file, png_file), level = "INFO")
    }

  }, error = function(e) {

    log_message(sprintf("Could not write plot: %s", filename), level = "ERROR")
    log_message(e$message, level = "ERROR")
    stop(e)
  })
}


#' Save a data frame to TSV and/or Excel
#'
#' @param df A data frame, tibble, or named list of data frames (list only
#'   valid when xlsx = TRUE; each element written to its own sheet).
#' @param filename Character. Output path without extension.
#' @param tsv,xlsx Logical. Which formats to write. Default TRUE for both.
#' @param log Logical. Log a message on success. Default TRUE.
#' @param tsv_args,xlsx_args Named lists of extra arguments passed through.
#'
#' @return Invisibly returns df.
#' @export
write_table <- function(
    df, filename, tsv = TRUE, xlsx = TRUE, log = TRUE,
    tsv_args = list(), xlsx_args = list()
) {

  if (!tsv && !xlsx) {
    stop("At least one of `tsv` or `xlsx` must be TRUE.")
  }

  if (tsv && !is.data.frame(df)) {
    stop("`df` must be a data frame when `tsv = TRUE`.")
  }

  written <- character(0)

  tryCatch({

    if (tsv) {
      tsv_file <- paste0(filename, ".tsv")
      do.call(readr::write_tsv, c(list(df, tsv_file), tsv_args))
      written <- c(written, tsv_file)
    }

    if (xlsx) {
      xlsx_file <- paste0(filename, ".xlsx")
      do.call(openxlsx::write.xlsx, c(list(df, xlsx_file), xlsx_args))
      written <- c(written, xlsx_file)
    }

    if (isTRUE(log)) {
      if (is.data.frame(df)) {
        dims <- sprintf("%d rows x %d cols", nrow(df), ncol(df))
      } else {
        dims <- paste(
          sprintf("%s (%dr)", names(df), vapply(df, nrow, integer(1))),
          collapse = ", "
        )
      }
      log_message(sprintf("Saved [%s] to %s", dims, paste(written, collapse = " and ")), level = "INFO")
    }

    invisible(df)

  }, error = function(e) {

    log_message(sprintf("Could not write data: %s", filename), level = "ERROR")
    log_message(e$message, level = "ERROR")
    stop(e)
  })
}


# =============================================================================
# Volcano plotting
# =============================================================================

#' Internal helper: build a volcano plot for one cell type / comparison
#' @keywords internal
.make_pairwise_volcano <- function(
    de_res, group1, group2, comp_name, ct,
    log2fc_col = "avg_log2FC", padj_col = "p_val_adj", label_col = "gene",
    fc_thresh = 0.25, label_thresh = 0.25,
    xlims = NULL, ylims = NULL, top_n_labels = 10
) {

  vol_data <- de_res

  vol_data[[padj_col]][vol_data[[padj_col]] == 0] <- .Machine$double.xmin

  neglog10p <- -log10(vol_data[[padj_col]])
  neglog10p <- neglog10p[is.finite(neglog10p)]

  if (is.null(xlims)) {

    max_fc <- max(abs(vol_data[[log2fc_col]]), na.rm = TRUE)
    max_fc <- ceiling(max_fc)
    if (max_fc %% 2 != 0) max_fc <- max_fc + 1
    if (max_fc == 0) max_fc <- 2

    xlims <- c(-max_fc, max_fc)
  }

  if (is.null(ylims)) {

    top_y <- if (length(neglog10p) > 0) max(neglog10p, na.rm = TRUE) else 1
    ylims <- c(0, top_y * 1.05)
  }

  anno_ypos <- ylims[2] * 0.97

  n_up <- sum(vol_data[[log2fc_col]] > fc_thresh & vol_data[[padj_col]] < 0.05, na.rm = TRUE)
  n_down <- sum(vol_data[[log2fc_col]] < -fc_thresh & vol_data[[padj_col]] < 0.05, na.rm = TRUE)

  gg_volcano(
    ident_1 = group1, ident_2 = group2,
    vol_data = vol_data,
    log2fc = log2fc_col, label = label_col, padj = padj_col,
    plot_version = comp_name, plot_name = ct,
    plot_title = sprintf("%s: %s", ct, gsub("_", " ", comp_name)),
    anno_down = sprintf("%d higher in %s", n_down, group2),
    anno_up = sprintf("%d higher in %s", n_up, group1),
    xlims = xlims, ylims = ylims, anno_ypos = anno_ypos,
    fc_thresh = fc_thresh,
    label_thresh_1 = label_thresh, label_thresh_2 = label_thresh,
    top_n_labels = top_n_labels
  )
}


#' Build a volcano plot (internal core plotting function)
#'
#' @param top_n_labels Integer or NULL. Number of genes labeled per
#'   direction (by most extreme log2FC). NULL labels every significant gene
#'   (not recommended -- produces cluttered plots with long leader lines).
#'   Default 10.
#' @keywords internal
gg_volcano <- function(
    ident_1, ident_2, vol_data, log2fc, label, padj,
    plot_version, plot_name, plot_title, anno_down, anno_up,
    xlims, ylims, anno_ypos, fc_thresh, label_thresh_1, label_thresh_2,
    top_n_labels = 10
) {

  vol_data <- vol_data %>%
    mutate(color = case_when(
      !!sym(log2fc) > fc_thresh & !!sym(padj) < 0.05 ~ ident_1,
      !!sym(log2fc) < -fc_thresh & !!sym(padj) < 0.05 ~ ident_2,
      .default = "n.s."
    )) %>%
    filter(!is.na(!!sym(padj)))

  vol_data <- vol_data %>%
    mutate(!!sym(padj) := ifelse(!!sym(padj) == 0, .Machine$double.xmin, !!sym(padj)))

  # ---------------------------------------------------------------------------
  # Genes to label: capped to top_n_labels per direction (by most extreme
  # log2FC) to avoid ggrepel flinging labels/leader lines across the plot.
  # Set top_n_labels = NULL to label every significant gene instead.
  # ---------------------------------------------------------------------------

  down_sig <- vol_data %>% filter(!!sym(padj) < 0.05, !!sym(log2fc) < -fc_thresh)
  up_sig   <- vol_data %>% filter(!!sym(padj) < 0.05, !!sym(log2fc) > fc_thresh)

  if (!is.null(top_n_labels)) {
    down_sig <- down_sig %>% slice_min(order_by = !!sym(log2fc), n = top_n_labels)
    up_sig   <- up_sig   %>% slice_max(order_by = !!sym(log2fc), n = top_n_labels)
  }

  to_label <- c(down_sig %>% pull(!!sym(label)), up_sig %>% pull(!!sym(label)))

  lab_up <- mean(c(xlims[2], fc_thresh))
  lab_down <- mean(c(xlims[1], -fc_thresh))

  ggvol <- vol_data %>%
    ggplot(aes(x = !!sym(log2fc), y = -log10(!!sym(padj)))) +
    geom_point(aes(colour = color), size = 1.2, alpha = 0.9) +
    geom_point(
      data = vol_data %>% filter(!!sym(padj) < 0.05, !!sym(log2fc) < -label_thresh_2),
      size = 1.2, shape = 21, colour = "#308fc6", fill = "#56B4E9", stroke = 0.5
    ) +
    geom_point(
      data = vol_data %>% filter(!!sym(padj) < 0.05, !!sym(log2fc) > label_thresh_2),
      size = 1.2, shape = 21, colour = "#e16a3b", fill = "#FC8D62", stroke = 0.5
    ) +
    theme_minimal() +
    geom_hline(yintercept = -log10(0.05), lty = 2, color = "gray50") +
    geom_vline(xintercept = -fc_thresh, lty = 2, color = "gray50") +
    geom_vline(xintercept = fc_thresh, lty = 2, color = "gray50") +
    scale_color_manual(
      breaks = c(ident_2, ident_1),
      values = c(ident_1 = "#FC8D62", "n.s." = "gray80", ident_2 = "#56B4E9")
    ) +
    xlab(bquote(~log[2] ~ Fold ~ Change)) +
    ylab(bquote(~-log[10] ~ "(adjusted p-value)")) +
    ggtitle(plot_title) +
    theme(
      plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "lines"),
      text = element_text(size = 12),
      legend.position = "none",
      axis.title.x = element_text(hjust = 0.5),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      plot.title = element_text(hjust = 0.5),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4)
    ) +
    scale_x_continuous(breaks = seq(xlims[1], xlims[2], 2)) +
    coord_cartesian(xlim = xlims, ylim = ylims, clip = "off") +
    annotate(
      geom = "text", x = lab_down, y = anno_ypos, label = anno_down,
      color = "#56B4E9", fontface = "bold", size = 4, vjust = 1, lineheight = 0.8
    ) +
    annotate(
      geom = "text", x = lab_up, y = anno_ypos, label = anno_up,
      color = "#FC8D62", fontface = "bold", size = 4, vjust = 1, lineheight = 0.8
    )

  ggvol <- ggvol +
    geom_text_repel(
      data = vol_data[vol_data %>% pull(!!sym(label)) %in% to_label, ] %>%
        filter(!!sym(log2fc) < -label_thresh_2),
      aes(label = !!sym(label)),
      size = 3, box.padding = 0.3, point.padding = 0.1,
      min.segment.length = 0.1, segment.size = 0.3, segment.alpha = 0.5,
      max.overlaps = 15
    ) +
    geom_text_repel(
      data = vol_data[vol_data %>% pull(!!sym(label)) %in% to_label, ] %>%
        filter(!!sym(log2fc) > label_thresh_2),
      aes(label = !!sym(label)),
      size = 3, box.padding = 0.3, point.padding = 0.1,
      min.segment.length = 0.1, segment.size = 0.3, segment.alpha = 0.5,
      max.overlaps = 15
    )

  ggvol
}


#' Create (or re-create) a volcano plot from an existing DE results table
#'
#' Standalone wrapper around the volcano-plotting core used inside
#' `RunPairwiseDE()`. Use this to re-plot or tweak a volcano (thresholds,
#' axis limits, label count) from results you already have in memory.
#'
#' @export
PlotVolcano <- function(
    de_res, group1, group2,
    comp_name = sprintf("%s_vs_%s", group1, group2), ct = "",
    log2fc_col = CFG$log2fc_col, padj_col = CFG$padj_col, label_col = CFG$label_col,
    fc_thresh = CFG$filter_log2fc, label_thresh = fc_thresh,
    top_n_labels = CFG$volcano_top_n_labels,
    xlims = NULL, ylims = NULL,
    save = FALSE, filename = NULL,
    height = CFG$volcano_height, width = CFG$volcano_width, res = CFG$volcano_res
) {

  if (!log2fc_col %in% colnames(de_res)) stop(sprintf("Column '%s' not found in `de_res`.", log2fc_col))
  if (!padj_col %in% colnames(de_res)) stop(sprintf("Column '%s' not found in `de_res`.", padj_col))

  if (!label_col %in% colnames(de_res)) {
    de_res[[label_col]] <- rownames(de_res)
  }

  if (save && (is.null(filename) || !nzchar(filename))) {
    stop("Must supply `filename` when `save = TRUE`.")
  }

  volcano_plot <- .make_pairwise_volcano(
    de_res = de_res, group1 = group1, group2 = group2,
    comp_name = comp_name, ct = ct,
    log2fc_col = log2fc_col, padj_col = padj_col, label_col = label_col,
    fc_thresh = fc_thresh, label_thresh = label_thresh,
    xlims = xlims, ylims = ylims, top_n_labels = top_n_labels
  )

  if (save) {
    plot_pdf_and_png(plot = volcano_plot, filename = filename, h = height, w = width, res = res)
  }

  volcano_plot
}


#' Load a saved DE results table and plot its volcano
#'
#' Reads a `results_raw`/`results_filtered` table written by `RunPairwiseDE()`
#' back from disk and builds a volcano plot from it -- no Seurat object or
#' in-memory results list required. All path/threshold arguments default to
#' `CFG`, so a bare call only needs `comparison` and `cell_type`.
#'
#' @export
LoadAndPlotVolcano <- function(
    comparison, cell_type,
    output_prefix = CFG$de_output_prefix,
    which = c("raw", "filtered"), format = c("tsv", "xlsx"),
    log2fc_col = CFG$log2fc_col, padj_col = CFG$padj_col, label_col = CFG$label_col,
    fc_thresh = CFG$filter_log2fc, label_thresh = fc_thresh,
    top_n_labels = CFG$volcano_top_n_labels,
    xlims = NULL, ylims = NULL,
    save = FALSE, filename = NULL,
    height = CFG$volcano_height, width = CFG$volcano_width, res = CFG$volcano_res
) {

  which  <- match.arg(which)
  format <- match.arg(format)

  file_prefix <- paste(comparison, cell_type, sep = "__")
  in_dir <- file.path(output_prefix, comparison, cell_type)
  in_file <- file.path(in_dir, sprintf("%s__results_%s.%s", file_prefix, which, format))

  if (!file.exists(in_file)) stop(sprintf("File not found: %s", in_file))

  de_res <- if (format == "tsv") {
    readr::read_tsv(in_file, show_col_types = FALSE)
  } else {
    openxlsx::read.xlsx(in_file)
  }
  de_res <- as.data.frame(de_res)

  if (all(c("group1", "group2") %in% colnames(de_res))) {
    group1 <- unique(de_res$group1)[1]
    group2 <- unique(de_res$group2)[1]
  } else {
    parts  <- strsplit(comparison, "_vs_")[[1]]
    group1 <- parts[1]
    group2 <- parts[2]
  }

  if (save && is.null(filename)) {
    filename <- file.path(in_dir, paste0(file_prefix, "__volcano"))
  }

  PlotVolcano(
    de_res, group1 = group1, group2 = group2,
    comp_name = comparison, ct = cell_type,
    log2fc_col = log2fc_col, padj_col = padj_col, label_col = label_col,
    fc_thresh = fc_thresh, label_thresh = label_thresh, top_n_labels = top_n_labels,
    xlims = xlims, ylims = ylims,
    save = save, filename = filename, height = height, width = width, res = res
  )
}


#' List available DE result files under an output_prefix
#'
#' Scans the folder structure written by `RunPairwiseDE()` and returns every
#' available `comparison`/`cell_type` combination, so you can batch re-plot
#' without typing names from memory.
#'
#' @export
list_de_results <- function(output_prefix = CFG$de_output_prefix) {

  files <- list.files(
    output_prefix, pattern = "__results_raw\\.tsv$",
    recursive = TRUE, full.names = FALSE
  )

  parts <- strsplit(dirname(files), "/")

  data.frame(
    comparison = vapply(parts, `[`, character(1), 1),
    cell_type  = vapply(parts, `[`, character(1), 2)
  )
}


# =============================================================================
# Pairwise differential expression
# =============================================================================

#' Run pairwise differential expression across cell types and conditions
#'
#' Runs Seurat::FindMarkers() for every cell type and every pairwise
#' combination of ordered condition levels (first level = reference).
#' Writes raw + filtered result tables and volcano plots per comparison/
#' cell type. All defaults are pulled from `CFG`, so a bare `RunDE()` call
#' (below) needs no arguments beyond what's already in `CFG`.
#'
#' @export
RunPairwiseDE <- function(
    seurat_obj, celltype_col, condition_col, output_prefix,
    condition_levels = NULL,
    assay = "RNA", test.use = "wilcox", only.pos = FALSE, latent.vars = NULL,
    min_cells = 3,
    filter_log2fc = 0.25, filter_padj = 0.05,
    log2fc_col = "avg_log2FC", padj_col = "p_val_adj", label_col = "gene",
    write_tsv = TRUE, write_xlsx = TRUE, make_volcano = TRUE,
    volcano_label_thresh = NULL, volcano_top_n_labels = 10,
    volcano_xlims = NULL, volcano_ylims = NULL,
    volcano_height = 5, volcano_width = 6, volcano_res = 600,
    verbose = TRUE
) {

  if (!requireNamespace("Seurat", quietly = TRUE)) stop("The 'Seurat' package is required.")

  if (missing(output_prefix) || is.null(output_prefix) || !nzchar(output_prefix)) {
    stop("'output_prefix' must be supplied.")
  }

  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop(sprintf("celltype_col '%s' was not found in Seurat metadata.", celltype_col))
  }
  if (!condition_col %in% colnames(seurat_obj@meta.data)) {
    stop(sprintf("condition_col '%s' was not found in Seurat metadata.", condition_col))
  }
  if (!assay %in% names(seurat_obj@assays)) {
    stop(sprintf("Assay '%s' was not found in the Seurat object.", assay))
  }
  if (length(filter_log2fc) != 1 || !is.numeric(filter_log2fc) || filter_log2fc < 0) {
    stop("'filter_log2fc' must be a single non-negative numeric value.")
  }
  if (length(filter_padj) != 1 || !is.numeric(filter_padj) || filter_padj < 0 || filter_padj > 1) {
    stop("'filter_padj' must be a single numeric value between 0 and 1.")
  }
  if (length(min_cells) != 1 || !is.numeric(min_cells) || min_cells < 1) {
    stop("'min_cells' must be a single positive numeric value.")
  }

  if (is.null(volcano_label_thresh)) volcano_label_thresh <- filter_log2fc

  dir.create(output_prefix, recursive = TRUE, showWarnings = FALSE)

  log_message(sprintf("Output directory: %s", normalizePath(output_prefix, mustWork = FALSE)), level = "START")

  cond_vals <- seurat_obj@meta.data[[condition_col]]

  if (is.null(condition_levels)) {
    if (is.factor(cond_vals)) {
      condition_levels <- levels(cond_vals)
    } else {
      stop("condition_col is not a factor. Please provide 'condition_levels' explicitly in the desired order.")
    }
  }

  condition_levels <- as.character(condition_levels)

  if (length(condition_levels) < 2) stop("At least two condition levels are required.")
  if (anyDuplicated(condition_levels)) stop("'condition_levels' contains duplicated values.")

  observed <- unique(as.character(cond_vals))
  unknown <- setdiff(observed, condition_levels)

  if (length(unknown) > 0) {
    stop(
      sprintf("The following values in '%s' are not present in ", condition_col),
      "'condition_levels': ", paste(unknown, collapse = ", ")
    )
  }

  missing_levels <- setdiff(condition_levels, observed)
  if (length(missing_levels) > 0) {
    log_message(sprintf("Condition levels with no cells: %s", paste(missing_levels, collapse = ", ")), level = "WARN")
  }

  seurat_obj@meta.data[[condition_col]] <- factor(as.character(cond_vals), levels = condition_levels)

  comparison_pairs <- combn(condition_levels, 2, simplify = FALSE)
  celltypes <- sort(unique(as.character(seurat_obj@meta.data[[celltype_col]])))

  log_message(
    sprintf("Found %d cell types and %d condition comparisons.", length(celltypes), length(comparison_pairs)),
    level = "START"
  )

  for (i in seq_along(comparison_pairs)) {
    pair <- comparison_pairs[[i]]
    log_message(sprintf("Comparison %d: %s vs %s", i, pair[2], pair[1]), level = "DEBUG")
  }

  Seurat::Idents(seurat_obj) <- celltype_col

  all_genes <- rownames(Seurat::GetAssayData(seurat_obj, assay = assay, layer = "data"))

  if (length(all_genes) == 0) stop(sprintf("No genes were found in assay '%s'.", assay))

  log_message(sprintf("Using %d genes for unfiltered DE testing.", length(all_genes)), level = "INFO")

  results_list <- list()
  n_run <- 0
  n_skipped <- 0
  n_failed <- 0

  t0 <- Sys.time()

  for (ct in celltypes) {

    log_message("============================================================", level = "INFO")
    log_message(sprintf("Cell type: %s", ct), level = "INFO")

    ct_cells <- Seurat::WhichCells(seurat_obj, idents = ct)
    ct_subset <- subset(seurat_obj, cells = ct_cells)
    Seurat::Idents(ct_subset) <- condition_col

    for (pair in comparison_pairs) {

      lower_lv  <- pair[1]
      higher_lv <- pair[2]
      comp_name <- sprintf("%s_vs_%s", higher_lv, lower_lv)

      condition_values <- ct_subset@meta.data[[condition_col]]
      n1 <- sum(condition_values == higher_lv, na.rm = TRUE)
      n2 <- sum(condition_values == lower_lv, na.rm = TRUE)

      if (n1 < min_cells || n2 < min_cells) {
        log_message(
          sprintf(
            "Skipping %s / %s: %s has %d cells; %s has %d cells. Minimum = %d.",
            ct, comp_name, higher_lv, n1, lower_lv, n2, min_cells
          ),
          level = "WARN"
        )
        n_skipped <- n_skipped + 1
        next
      }

      out_dir <- file.path(output_prefix, comp_name, ct)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      file_prefix <- paste(comp_name, ct, sep = "__")

      log_message(
        sprintf("Running %s: %s (n=%d) vs %s (n=%d)", ct, higher_lv, n1, lower_lv, n2),
        level = "INFO"
      )

      de_res <- tryCatch({

        Seurat::FindMarkers(
          ct_subset,
          ident.1 = higher_lv, ident.2 = lower_lv,
          assay = assay,
          features = all_genes, min.pct = 0, logfc.threshold = 0,
          test.use = test.use, only.pos = only.pos, latent.vars = latent.vars,
          verbose = FALSE
        )

      }, error = function(e) {

        log_message(
          sprintf("FindMarkers failed for %s / %s: %s", ct, comp_name, conditionMessage(e)),
          level = "ERROR"
        )
        NULL
      })

      if (is.null(de_res)) {
        n_failed <- n_failed + 1
        next
      }

      if (nrow(de_res) == 0) {
        log_message(sprintf("No results returned for %s / %s.", ct, comp_name), level = "WARN")
        n_skipped <- n_skipped + 1
        next
      }

      de_res[[label_col]] <- rownames(de_res)
      de_res$cell_type <- ct
      de_res$comparison <- comp_name
      de_res$group1 <- higher_lv
      de_res$group2 <- lower_lv

      rownames(de_res) <- NULL

      first_cols <- c(label_col, "cell_type", "comparison", "group1", "group2")
      remaining_cols <- setdiff(colnames(de_res), first_cols)
      de_res <- de_res[, c(first_cols, remaining_cols), drop = FALSE]

      key <- paste(ct, comp_name, sep = "__")
      results_list[[key]] <- de_res
      n_run <- n_run + 1

      log_message(sprintf("%s / %s: %d genes returned.", ct, comp_name, nrow(de_res)), level = "DONE")

      if (write_tsv || write_xlsx) {
        write_table(
          de_res,
          filename = file.path(out_dir, paste0(file_prefix, "__results_raw")),
          tsv = write_tsv, xlsx = write_xlsx, log = verbose
        )
      }

      filtered_res <- de_res[
        !is.na(de_res[[log2fc_col]]) & !is.na(de_res[[padj_col]]) &
          abs(de_res[[log2fc_col]]) > filter_log2fc & de_res[[padj_col]] < filter_padj,
        , drop = FALSE
      ]

      if (write_tsv || write_xlsx) {
        write_table(
          filtered_res,
          filename = file.path(out_dir, paste0(file_prefix, "__results_filtered")),
          tsv = write_tsv, xlsx = write_xlsx, log = verbose
        )
      }

      log_message(
        sprintf(
          "%s / %s: %d genes pass filter (|log2FC| > %.2f, padj < %.3g).",
          ct, comp_name, nrow(filtered_res), filter_log2fc, filter_padj
        ),
        level = "INFO"
      )

      if (make_volcano) {

        log_message(sprintf("Building volcano plot: %s / %s", ct, comp_name), level = "PLOT")

        volcano_plot <- tryCatch({

          .make_pairwise_volcano(
            de_res = de_res, group1 = higher_lv, group2 = lower_lv,
            comp_name = comp_name, ct = ct,
            log2fc_col = log2fc_col, padj_col = padj_col, label_col = label_col,
            fc_thresh = filter_log2fc, label_thresh = volcano_label_thresh,
            xlims = volcano_xlims, ylims = volcano_ylims,
            top_n_labels = volcano_top_n_labels
          )

        }, error = function(e) {

          log_message(
            sprintf("Volcano plot failed for %s / %s: %s", ct, comp_name, conditionMessage(e)),
            level = "ERROR"
          )
          NULL
        })

        if (!is.null(volcano_plot)) {
          plot_pdf_and_png(
            plot = volcano_plot,
            filename = file.path(out_dir, paste0(file_prefix, "__volcano")),
            h = volcano_height, w = volcano_width, res = volcano_res, log = verbose
          )
        }
      }
    }
  }

  combined_results <- if (length(results_list) > 0) do.call(rbind, results_list) else data.frame()

  elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)

  log_message(
    sprintf(
      "Finished pairwise DE: %d comparisons completed, %d skipped, %d failed, in %s seconds.",
      n_run, n_skipped, n_failed, elapsed
    ),
    level = "DONE"
  )

  invisible(list(combined = combined_results, by_comparison = results_list))
}


#' Run the DE pipeline using CFG
#'
#' Thin wrapper around `RunPairwiseDE()` that forwards every argument from
#' `CFG`, so the whole pipeline runs with `RunDE()` and no repeated typing.
#'
#' @export
RunDE <- function(cfg = CFG) {

  if (is.null(cfg$seurat_obj)) {
    stop("CFG$seurat_obj is NULL -- set it to your Seurat object before calling RunDE().")
  }

  RunPairwiseDE(
    seurat_obj        = cfg$seurat_obj,
    celltype_col      = cfg$celltype_col,
    condition_col     = cfg$condition_col,
    condition_levels  = cfg$condition_levels,
    output_prefix     = cfg$de_output_prefix,
    assay             = cfg$assay,
    test.use          = cfg$test_use,
    min_cells         = cfg$min_cells,
    filter_log2fc     = cfg$filter_log2fc,
    filter_padj       = cfg$filter_padj,
    log2fc_col        = cfg$log2fc_col,
    padj_col          = cfg$padj_col,
    label_col         = cfg$label_col,
    volcano_top_n_labels = cfg$volcano_top_n_labels,
    volcano_height    = cfg$volcano_height,
    volcano_width     = cfg$volcano_width,
    volcano_res       = cfg$volcano_res,
    verbose           = cfg$verbose
  )
}


# =============================================================================
# fgsea pathway analysis + lollipop plotting
# =============================================================================

#' Retrieve MSigDB gene sets formatted for fgsea
#' @export
get_msigdb_pathways <- function(
    species = "Homo sapiens", category = "H", subcategory = NULL
) {

  if (!requireNamespace("msigdbr", quietly = TRUE)) stop("The 'msigdbr' package is required.")

  msig_df <- tryCatch({

    msigdbr::msigdbr(species = species, category = category, subcategory = subcategory)

  }, error = function(e) {

    log_message(sprintf("Could not retrieve MSigDB gene sets: %s", conditionMessage(e)), level = "ERROR")
    stop(e)
  })

  pathways <- split(msig_df$gene_symbol, msig_df$gs_name)

  log_message(
    sprintf(
      "Retrieved %d pathways (%s%s).",
      length(pathways), category,
      if (!is.null(subcategory)) paste0(" / ", subcategory) else ""
    ),
    level = "INFO"
  )

  pathways
}


#' Run fgsea on a single differential expression results table
#' @export
run_fgsea <- function(
    de_res,
    rank_metric = "avg_log2FC",
    gene_col = "gene",
    pathways,
    min_size = 30,
    max_size = 500,
    padj_thresh = 0.05,
    seed = 2345678,
    verbose = TRUE
) {

  if (!requireNamespace("fgsea", quietly = TRUE)) stop("The 'fgsea' package is required.")
  if (!rank_metric %in% colnames(de_res)) stop(sprintf("Column '%s' not found in `de_res`.", rank_metric))
  if (!gene_col %in% colnames(de_res)) stop(sprintf("Column '%s' not found in `de_res`.", gene_col))

  tryCatch({

    de_res_ordered <- de_res %>%
      dplyr::filter(!is.na(!!sym(rank_metric))) %>%
      dplyr::mutate(rank = -log(p_val_adj) * sign(!!sym(rank_metric))) %>%
      dplyr::arrange(dplyr::desc(rank))

    gene_list <- de_res_ordered %>% dplyr::pull(!!sym(rank_metric))
    names(gene_list) <- de_res_ordered %>% dplyr::pull(!!sym(gene_col))
    gene_list <- gene_list[!duplicated(names(gene_list))]

    set.seed(seed)

    fgsea_res <- fgsea::fgsea(
      pathways = pathways,
      stats = gene_list,
      minSize = min_size,
      maxSize = max_size,
      eps = 0.0
    )

    fgsea_res_filt <- fgsea_res %>%
      dplyr::filter(padj < padj_thresh) %>%
      dplyr::mutate(
        database   = gsub("_(.*?)$", "", .data$pathway),
        shortname  = gsub("^(.*?)_", "", .data$pathway),
        prettyname = gsub("_", " ", .data$shortname)
      )

    if (isTRUE(verbose)) {
      log_message(
        sprintf(
          "fgsea: %d/%d pathways significant (padj < %.3g).",
          nrow(fgsea_res_filt), nrow(fgsea_res), padj_thresh
        ),
        level = "INFO"
      )
    }

    fgsea_res_filt

  }, error = function(e) {

    log_message(sprintf("fgsea failed: %s", conditionMessage(e)), level = "ERROR")
    NULL
  })
}


#' Internal helper: build a lollipop plot from fgsea results
#' @keywords internal
.make_lollipop <- function(
    fgsea_res, plot_title, group1 = NULL, group2 = NULL, top_n = NULL,
    text_size = 11, label_wrap = 60
) {

  plot_data <- fgsea_res

  if (!is.null(top_n)) {
    plot_data <- dplyr::bind_rows(
      plot_data %>% dplyr::filter(NES > 0) %>% dplyr::slice_max(order_by = NES, n = top_n),
      plot_data %>% dplyr::filter(NES < 0) %>% dplyr::slice_min(order_by = NES, n = top_n)
    )
  }

  n_path <- nrow(plot_data)
  if (n_path == 0) return(NULL)

  label_width <- max(nchar(plot_data$prettyname), na.rm = TRUE)

  height <- max(6, (0.1364 * n_path) + 2.1)
  width  <- max(6, (0.125 * label_width) + 3.5)

  right_margin <- ifelse(width < 7, 2, 1)

  lolli <- ggplot(plot_data, aes(x = reorder(prettyname, -NES), y = NES)) +
    geom_segment(aes(
      x = reorder(prettyname, -NES), xend = reorder(prettyname, -NES),
      y = 0, yend = NES, color = padj
    )) +
    geom_point(aes(color = padj, size = size)) +
    scale_color_viridis_c(limits = c(0, 0.05), direction = -1, option = "viridis", end = 0.9, begin = 0.25) +
    coord_flip() +
    theme_light() +
    scale_x_discrete(label = function(x) stringr::str_wrap(x, width = label_wrap)) +
    facet_grid(database ~ ., scales = "free_y", space = "free_y") +
    geom_hline(yintercept = 0, color = "black") +
    theme(
      panel.border = element_rect(colour = "black"),
      axis.ticks = element_line(color = "black"),
      axis.title.y = element_blank(),
      legend.key.height = unit(0.6, "cm"),
      strip.background = element_rect(fill = "grey90", color = "black"),
      strip.text = element_text(colour = "black", face = "bold", size = text_size - 1),
      plot.title = element_markdown(hjust = 0.5, face = "bold", size = text_size + 1),
      axis.text.y = element_text(size = text_size, color = "black"),
      axis.text.x = element_text(size = text_size),
      axis.title.x = element_text(size = text_size),
      legend.title = element_text(size = text_size),
      legend.text = element_text(size = text_size),
      plot.margin = margin(0.5, right_margin, 0.5, 1, "cm")
    ) +
    labs(
      color = "Adjusted\np-value",
      size = "Number of\ngenes in pathway",
      y = "Normalized Enrichment Score"
    )

  if (!is.null(group1) && !is.null(group2)) {
    lolli <- lolli + labs(
      title = paste0(
        plot_title, "<br>",
        "<span style='color:#308fc6;'>Enriched in ", group2, "</span> | ",
        "<span style='color:#e16a3b;'>Enriched in ", group1, "</span>"
      )
    )
  } else {
    lolli <- lolli + labs(title = plot_title)
  }

  list(plot = lolli, height = height, width = width)
}


#' Run fgsea and generate lollipop plots across cell types and comparisons
#' @export
RunFgseaDE <- function(
    de_results, pathways, pathway_name, output_prefix,
    rank_metric = "avg_log2FC", gene_col = "gene",
    min_size = 5, max_size = 500, padj_thresh = 0.05, top_n = 10,
    write_tsv = TRUE, write_xlsx = TRUE, make_plots = TRUE,
    plot_height = NULL, plot_width = NULL, plot_res = 600,
    verbose = TRUE
) {

  if (is.list(de_results) && !is.data.frame(de_results) && "combined" %in% names(de_results)) {
    de_results <- de_results$combined
  }

  if (!is.data.frame(de_results) || nrow(de_results) == 0) {
    stop("'de_results' must be a non-empty data frame (or a RunPairwiseDE() list).")
  }

  required_cols <- c("cell_type", "comparison", "group1", "group2", rank_metric, gene_col)
  missing_cols <- setdiff(required_cols, colnames(de_results))

  if (length(missing_cols) > 0) {
    stop(sprintf("'de_results' is missing required column(s): %s", paste(missing_cols, collapse = ", ")))
  }

  if (missing(output_prefix) || is.null(output_prefix) || !nzchar(output_prefix)) {
    stop("'output_prefix' must be supplied.")
  }

  dir.create(output_prefix, recursive = TRUE, showWarnings = FALSE)

  log_message(sprintf("fgsea output directory: %s", normalizePath(output_prefix, mustWork = FALSE)), level = "START")

  groups <- de_results %>% dplyr::distinct(cell_type, comparison, group1, group2)

  log_message(
    sprintf("Running fgsea (%s) across %d cell type/comparison groups.", pathway_name, nrow(groups)),
    level = "START"
  )

  results_list <- list()
  n_run <- 0
  n_skipped <- 0
  n_failed <- 0

  t0 <- Sys.time()

  for (i in seq_len(nrow(groups))) {

    ct        <- groups$cell_type[i]
    comp_name <- groups$comparison[i]
    group1    <- groups$group1[i]
    group2    <- groups$group2[i]

    log_message(sprintf("Running fgsea: %s / %s", ct, comp_name), level = "INFO")

    de_sub <- de_results %>% dplyr::filter(cell_type == ct, comparison == comp_name)

    file_prefix <- paste(comp_name, ct, pathway_name, sep = "__")
    out_dir <- file.path(output_prefix, comp_name, ct)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    fgsea_res <- run_fgsea(
      de_res = de_sub, rank_metric = rank_metric, gene_col = gene_col,
      pathways = pathways, min_size = min_size, max_size = max_size,
      padj_thresh = padj_thresh, verbose = verbose
    )

    if (is.null(fgsea_res)) {
      n_failed <- n_failed + 1
      next
    }

    if (nrow(fgsea_res) == 0) {
      log_message(sprintf("No significant pathways for %s / %s.", ct, comp_name), level = "WARN")
      n_skipped <- n_skipped + 1
      next
    }

    fgsea_res$cell_type  <- ct
    fgsea_res$comparison <- comp_name
    fgsea_res$group1     <- group1
    fgsea_res$group2     <- group2

    key <- paste(ct, comp_name, sep = "__")
    results_list[[key]] <- fgsea_res
    n_run <- n_run + 1

    log_message(sprintf("%s / %s: %d significant pathways.", ct, comp_name, nrow(fgsea_res)), level = "DONE")
    print(fgsea_res)
    if (write_tsv) {
      data.table::fwrite(
        fgsea_res %>% dplyr::select(-prettyname),
        file = file.path(out_dir, paste0(file_prefix, "__fgsea_results.tsv")),
        sep = "\t",
        sep2 = c("", " ", "")
      )
    }

    if (make_plots) {

      plot_title <- sprintf("%s: %s", ct, gsub("_", " ", comp_name))

      log_message(sprintf("Building lollipop plot (all): %s / %s", ct, comp_name), level = "PLOT")

      lolli_all <- tryCatch({
        .make_lollipop(
          fgsea_res,
          plot_title = plot_title,
          group1 = group1,
          group2 = group2,
          top_n = NULL
        )
      }, error = function(e) {
        log_message(sprintf("Lollipop (all) failed for %s / %s: %s", ct, comp_name, conditionMessage(e)), level = "ERROR")
        NULL
      })

      if (!is.null(lolli_all)) {
        plot_pdf_and_png(
          plot = lolli_all$plot,
          filename = file.path(out_dir, paste0(file_prefix, "__lollipop_all")),
          h = if (!is.null(plot_height)) plot_height else lolli_all$height,
          w = if (!is.null(plot_width))  plot_width  else lolli_all$width,
          res = plot_res, log = verbose
        )
      }

      log_message(sprintf("Building lollipop plot (top %d): %s / %s", top_n, ct, comp_name), level = "PLOT")

      lolli_top <- tryCatch({
        .make_lollipop(fgsea_res, plot_title = plot_title, group1 = group1, group2 = group2, top_n = top_n)
      }, error = function(e) {
        log_message(sprintf("Lollipop (top %d) failed for %s / %s: %s", top_n, ct, comp_name, conditionMessage(e)), level = "ERROR")
        NULL
      })

      if (!is.null(lolli_top)) {
        plot_pdf_and_png(
          plot = lolli_top$plot,
          filename = file.path(out_dir, paste0(file_prefix, "__lollipop_top", top_n)),
          h = if (!is.null(plot_height)) plot_height else lolli_top$height,
          w = if (!is.null(plot_width))  plot_width  else lolli_top$width,
          res = plot_res, log = verbose
        )
      }
    }
  }

  combined_results <- if (length(results_list) > 0) do.call(rbind, results_list) else data.frame()

  elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)

  log_message(
    sprintf(
      "Finished fgsea (%s): %d completed, %d skipped (no sig. pathways), %d failed, in %s seconds.",
      pathway_name, n_run, n_skipped, n_failed, elapsed
    ),
    level = "DONE"
  )

  invisible(list(combined = combined_results, by_comparison = results_list))
}


#' Run the fgsea pipeline using CFG
#'
#' Thin wrapper around `RunFgseaDE()`: fetches the pathway gene sets and
#' forwards every argument from `CFG`. Takes the DE results object (or
#' data frame) returned by `RunDE()` / `RunPairwiseDE()`.
#'
#' @export
RunFgsea <- function(de_results, cfg = CFG) {

  pathways <- get_msigdb_pathways(
    species     = cfg$pathway_species,
    category    = cfg$pathway_category,
    subcategory = cfg$pathway_subcategory
  )

  RunFgseaDE(
    de_results    = de_results,
    pathways      = pathways,
    pathway_name  = cfg$pathway_name,
    output_prefix = cfg$fgsea_output_prefix,
    min_size      = cfg$fgsea_min_size,
    max_size      = cfg$fgsea_max_size,
    padj_thresh   = cfg$fgsea_padj_thresh,
    top_n         = cfg$fgsea_top_n,
    plot_res      = cfg$fgsea_res,
    verbose       = cfg$verbose
  )
}


#' Load a saved fgsea results table and rebuild its lollipop plot
#'
#' Reads an `fgsea_results` table written by `RunFgseaDE()` back from disk
#' and rebuilds the lollipop plot -- no re-run of `fgsea()` required. All
#' path/threshold arguments default to `CFG`, so a bare call only needs
#' `comparison` and `cell_type`.
#'
#' @export
LoadAndPlotFgsea <- function(
    comparison, cell_type,
    output_prefix = CFG$fgsea_output_prefix,
    pathway_name  = CFG$pathway_name,
    format = c("tsv", "xlsx"),
    plot_title = NULL,
    top_n = NULL,
    padj_thresh = NULL,
    text_size = 11,
    label_wrap = 60,
    save = FALSE,
    filename = NULL,
    height = NULL,
    width = NULL,
    res = CFG$fgsea_res
) {

  format <- match.arg(format)

  file_prefix <- paste(comparison, cell_type, pathway_name, sep = "__")
  in_dir <- file.path(output_prefix, comparison, cell_type)
  in_file <- file.path(in_dir, sprintf("%s__fgsea_results.%s", file_prefix, format))

  if (!file.exists(in_file)) stop(sprintf("File not found: %s", in_file))

  fgsea_res <- if (format == "tsv") {
    readr::read_tsv(in_file, show_col_types = FALSE)
  } else {
    openxlsx::read.xlsx(in_file)
  }
  fgsea_res <- as.data.frame(fgsea_res)

  if (!"prettyname" %in% colnames(fgsea_res)) {
    if (!"shortname" %in% colnames(fgsea_res)) {
      stop("Loaded table is missing both 'prettyname' and 'shortname' columns.")
    }
    fgsea_res$prettyname <- gsub("_", " ", fgsea_res$shortname)
  }

  if (nrow(fgsea_res) == 0) stop(sprintf("No pathways found in: %s", in_file))

  if (!is.null(padj_thresh)) {
    fgsea_res <- fgsea_res %>% dplyr::filter(padj < padj_thresh)
    if (nrow(fgsea_res) == 0) {
      stop(sprintf("No pathways remain after filtering to padj < %.3g.", padj_thresh))
    }
  }

  if (all(c("group1", "group2") %in% colnames(fgsea_res))) {
    group1 <- unique(fgsea_res$group1)[1]
    group2 <- unique(fgsea_res$group2)[1]
  } else {
    parts  <- strsplit(comparison, "_vs_")[[1]]
    group1 <- parts[1]
    group2 <- parts[2]
  }

  if (is.null(plot_title)) {
    plot_title <- sprintf("%s: %s", cell_type, gsub("_", " ", comparison))
  }

  lolli <- .make_lollipop(
    fgsea_res,
    plot_title = plot_title,
    group1 = group1,
    group2 = group2,
    top_n = top_n,
    text_size = text_size,
    label_wrap = label_wrap
  )

  if (is.null(lolli)) stop("No pathways available to plot after filtering.")

  if (save) {

    if (is.null(filename)) {
      suffix <- if (is.null(top_n)) "lollipop_all" else paste0("lollipop_top", top_n)
      filename <- file.path(in_dir, paste0(file_prefix, "__", suffix))
    }

    plot_pdf_and_png(
      plot = lolli$plot, filename = filename,
      h = if (!is.null(height)) height else lolli$height,
      w = if (!is.null(width))  width  else lolli$width,
      res = res
    )
  }

  lolli$plot
}


#' List available fgsea result files under an output_prefix
#'
#' Scans the folder structure written by `RunFgseaDE()` and returns every
#' available `comparison`/`cell_type` combination, so you can batch re-plot
#' without typing names from memory.
#'
#' @export
list_fgsea_results <- function(
    output_prefix = CFG$fgsea_output_prefix, pathway_name = CFG$pathway_name
) {

  files <- list.files(
    output_prefix,
    pattern = paste0("__", pathway_name, "__fgsea_results\\.tsv$"),
    recursive = TRUE, full.names = FALSE
  )

  parts <- strsplit(dirname(files), "/")

  data.frame(
    comparison = vapply(parts, `[`, character(1), 1),
    cell_type  = vapply(parts, `[`, character(1), 2)
  )
}


# =============================================================================
# END OF PIPELINE DEFINITIONS
#
# Example usage (after setting CFG$seurat_obj above):
#
#   de_results    <- RunDE()
#   fgsea_results <- RunFgsea(de_results)
#
# Re-plot anything later straight from disk, e.g. after tweaking CFG or a
# one-off argument:
#
#   LoadAndPlotVolcano(comparison = "disease1_vs_control", cell_type = "Tcell",
#                       top_n_labels = 15)
#
#   LoadAndPlotFgsea(comparison = "disease1_vs_control", cell_type = "Tcell",
#                     top_n = 15)
#
# Batch re-plot everything on disk with a new setting:
#
#   combos <- list_fgsea_results()
#   purrr::pwalk(combos, function(comparison, cell_type) {
#     LoadAndPlotFgsea(comparison = comparison, cell_type = cell_type,
#                       top_n = 20, save = TRUE)
#   })
# =============================================================================
seu_sub@meta.data$Group <- seu_sub@meta.data %>%
  dplyr::mutate(
    Group = case_when(
      Full_Condition == "Control" ~ "Control",
      Full_Condition == "CH22" ~ "22q11.2DS NP",
      Full_Condition == "CH22 + Psychosis" ~ "22q11.2DS SCZ"
    )
  ) %>%
  pull(Group)

seu_sub@meta.data$Group = factor(
  seu_sub@meta.data$Group,
  levels = c(
    "Control",
    "22q11.2DS NP",
    "22q11.2DS SCZ"
  )
)

DimPlot(seu_sub, group.by = "Group")

# HALLMARK 
CFG <- list(

  # -- Seurat / DE ------------------------------------------------------------
  seurat_obj        = seu_sub,
  celltype_col      = "Monaco_celltype_level_4",
  condition_col     = "Group",
  condition_levels  =  c(
    "Control",
    "22q11.2DS NP",
    "22q11.2DS SCZ"
  ),
  assay             = "RNA",
  test_use          = "wilcox",
  min_cells         = 3,

  de_output_prefix  = "bcells_v2/pairwise_DE",
  filter_log2fc     = 0.25,
  filter_padj       = 0.05,
  log2fc_col        = "avg_log2FC",
  padj_col          = "p_val_adj",
  label_col         = "gene",

  volcano_height    = 5,
  volcano_width     = 6,
  volcano_res       = 600,
  volcano_top_n_labels = 10,   # genes labeled per direction on volcano plots

  # -- fgsea --------------------------------------------------------------
  fgsea_output_prefix = "bcells_v2/fgsea",
  pathway_species      = "Homo sapiens",
  pathway_category     = "H",        # msigdbr category, e.g. "H", "C2", "C5"
  pathway_subcategory  = NULL,       # e.g. "CP:KEGG", "GO:BP"
  pathway_name         = "hallmark", # short label used in filenames/titles
  fgsea_min_size       = 30,
  fgsea_max_size       = 500,
  fgsea_padj_thresh    = 0.05,
  fgsea_top_n          = 10,
  fgsea_res            = 600,

  verbose = TRUE
)

# runs FindMarkers + writes tables + volcano plots
de_results    <- RunDE()

# runs fgsea + writes tables + lollipop plots       
fgsea_results <- RunFgsea(de_results)







PlotPathwayVolcanoCombo <- function(
    comparison,
    cell_type,
    de_output_prefix     = if (exists("CFG")) CFG$de_output_prefix else stop("Supply 'de_output_prefix'."),
    fgsea_output_prefix  = if (exists("CFG")) CFG$fgsea_output_prefix else stop("Supply 'fgsea_output_prefix'."),
    pathway_name         = if (exists("CFG")) CFG$pathway_name else stop("Supply 'pathway_name'."),
    log2fc_col           = if (exists("CFG")) CFG$log2fc_col else "avg_log2FC",
    padj_col             = if (exists("CFG")) CFG$padj_col else "p_val_adj",
    label_col            = if (exists("CFG")) CFG$label_col else "gene",
    fc_thresh            = if (exists("CFG")) CFG$filter_log2fc else 0.25,
    padj_thresh          = NULL,
    top_n_pathways       = if (exists("CFG")) CFG$fgsea_top_n else 10,
    top_n_gene_labels    = 30,
    gene_label_padj_thresh   = 0.05,
    gene_label_log2fc_thresh = NULL,
    gene_label_size      = 3,
    text_size            = 12,
    pathway_label_wrap   = 18,
    lollipop_width_ratio = 1,
    volcano_width_ratio  = 5,
    save                 = TRUE,
    filename             = NULL,
    height               = NULL,
    width                = NULL,
    res                  = if (exists("CFG")) CFG$fgsea_res else 600
) {

  stopifnot(is.character(comparison), length(comparison) == 1)
  stopifnot(is.character(cell_type),  length(cell_type)  == 1)

  # ---- locate + read input files -------------------------------------------
  de_file <- file.path(
    de_output_prefix, comparison, cell_type,
    sprintf("%s__%s__results_raw.tsv", comparison, cell_type)
  )
  fgsea_file <- file.path(
    fgsea_output_prefix, comparison, cell_type,
    sprintf("%s__%s__%s__fgsea_results.tsv", comparison, cell_type, pathway_name)
  )

  if (!file.exists(de_file))    stop("DE results file not found: ", de_file)
  if (!file.exists(fgsea_file)) stop("fgsea results file not found: ", fgsea_file)

  de_res    <- readr::read_tsv(de_file, show_col_types = FALSE)
  fgsea_res <- readr::read_tsv(fgsea_file, show_col_types = FALSE)

  for (col in c(log2fc_col, padj_col, label_col)) {
    if (!col %in% colnames(de_res)) {
      stop(sprintf("Column '%s' not found in DE results file: %s", col, de_file))
    }
  }

  required_fgsea_cols <- c("pathway", "NES", "padj", "size", "leadingEdge")
  missing_fg <- setdiff(required_fgsea_cols, colnames(fgsea_res))

  if (length(missing_fg) > 0) {
    stop(sprintf(
      "fgsea results file is missing column(s): %s",
      paste(missing_fg, collapse = ", ")
    ))
  }

  if (nrow(fgsea_res) == 0) {
    stop("fgsea results file has no rows: ", fgsea_file)
  }

  # ---- pretty pathway names -----------------------------------------------
  if (!"prettyname" %in% colnames(fgsea_res)) {
    if ("shortname" %in% colnames(fgsea_res)) {
      fgsea_res$prettyname <- gsub("_", " ", fgsea_res$shortname)
    } else {
      fgsea_res$prettyname <- gsub("_", " ", fgsea_res$pathway)
    }
  }

  # ---- group1/group2 -------------------------------------------------------
  if (all(c("group1", "group2") %in% colnames(fgsea_res))) {
    group1 <- unique(fgsea_res$group1)[1]
    group2 <- unique(fgsea_res$group2)[1]
  } else if (all(c("group1", "group2") %in% colnames(de_res))) {
    group1 <- unique(de_res$group1)[1]
    group2 <- unique(de_res$group2)[1]
  } else {
    parts  <- strsplit(comparison, "_vs_")[[1]]
    group1 <- parts[1]
    group2 <- parts[2]
  }

  # ---- parse leadingEdge ---------------------------------------------------
  fgsea_res$leadingEdge <- lapply(fgsea_res$leadingEdge, function(x) {
    x <- unlist(x, use.names = FALSE)
    x <- as.character(x)
    x <- x[!is.na(x) & nzchar(trimws(x))]

    if (length(x) == 0) {
      return(character(0))
    }

    unlist(strsplit(trimws(x), "\\s+"), use.names = FALSE)
  })

  # ---- filter / select pathways --------------------------------------------
  if (!is.null(padj_thresh)) {
    fgsea_res <- fgsea_res %>%
      dplyr::filter(padj < padj_thresh)

    if (nrow(fgsea_res) == 0) {
      stop(sprintf(
        "No pathways remain after padj < %.3g.",
        padj_thresh
      ))
    }
  }

  if (!is.null(top_n_pathways)) {
    fgsea_res <- dplyr::bind_rows(
      fgsea_res %>%
        dplyr::filter(NES > 0) %>%
        dplyr::slice_max(order_by = NES, n = top_n_pathways),

      fgsea_res %>%
        dplyr::filter(NES < 0) %>%
        dplyr::slice_min(order_by = NES, n = top_n_pathways)
    )
  }

  if (nrow(fgsea_res) == 0) {
    stop("No pathways available to plot after filtering.")
  }

  # order facets by NES, highest at top
  fgsea_res <- fgsea_res %>%
    dplyr::arrange(dplyr::desc(NES))

  pathway_levels <- fgsea_res$prettyname

  fgsea_res <- fgsea_res %>%
    dplyr::mutate(
      prettyname = factor(
        prettyname,
        levels = pathway_levels
      )
    )

  n_path <- nrow(fgsea_res)

  padj_cap <- max(
    0.05,
    max(fgsea_res$padj, na.rm = TRUE)
  )

  # ---- LEFT panel: lollipop -----------------------------------------------
  lolli_title <- paste0(
    "Signficant (padj<0.05) pathways", "  \n",
    "Gene set collection: ", pathway_name
  )

  lolli_caption = paste0(
    "Top ", top_n_pathways, " patways up and down by NES are shown."
  )

  size_breaks <- scales::breaks_pretty(n = 3)(fgsea_res$size)
  size_breaks <- unique(round(size_breaks))
  size_breaks <- size_breaks[size_breaks > 0]

  p_lolli <- ggplot(
    fgsea_res,
    aes(x = 0, y = NES)
  ) +
    geom_segment(
      aes(
        x = 0,
        xend = 0,
        y = 0,
        yend = NES,
        color = padj
      ),
      linewidth = 1
    ) +
    geom_point(
      aes(
        color = padj,
        size = size
      )
    ) +
    geom_hline(
      yintercept = 0,
      color = "black"
    ) +
    coord_flip() +
    facet_grid(
      prettyname ~ .,
      switch = "y",
      labeller = labeller(
        prettyname = label_wrap_gen(
          width = pathway_label_wrap
        )
      )
    ) +
    scale_color_viridis_c(
      limits = c(0, padj_cap),
      direction = -1,
      option = "viridis",
      end = 0.9,
      begin = 0.25
    ) +
    scale_x_continuous(
      breaks = NULL,
      expand = expansion(mult = 0.6)
    ) +
    scale_size_continuous(
      range = c(2, 6),
      breaks = size_breaks
    ) +
    theme_light(base_size = text_size) +
    theme(
      plot.title = element_text(
        hjust = 0.7,
        face = "bold",
        size = text_size + 1
      ),
      plot.title.position = "plot",
      plot.caption = element_text(
        hjust = 0.5
      ),
      plot.caption.position = "plot",
      panel.border = element_rect(
        colour = "black"
      ),
      axis.ticks.x = element_line(
        color = "black"
      ),
      axis.ticks.y = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      strip.background = element_rect(
        fill = "grey90",
        color = "black"
      ),
      strip.text.y.left = element_text(
        colour = "black",
        face = "bold",
        size = text_size + 1,
        angle = 0,
        hjust = 1
      ),
      strip.placement = "outside",
      legend.key.height = unit(0.5, "cm"),
      legend.location = "plot",
      legend.position = "left",
      legend.justification = "left",
      legend.box.just = "left",
      legend.box = "vertical",
      legend.title = element_text(
        size = text_size - 1
      ),
      legend.text = element_text(
        size = text_size - 1
      ),
      plot.margin = margin(
        0.5, 0.2, 0.5, 1,
        "cm"
      )
    ) +
    labs(
      title = lolli_title,
      caption = lolli_caption,
      y = "Normalized enrichment score\n(NES)",
      color = "Adjusted\np-value",
      size = "Genes in\npathway"
    ) +
    guides(
      color = guide_colorbar(
        order = 1,
        direction = "vertical"
      ),
      size = guide_legend(
        order = 2,
        direction = "vertical"
      )
    )

  # ---- RIGHT panel: volcano -----------------------------------------------
  volcano_df <- purrr::map_dfr(seq_len(n_path), function(i) {

    de_res %>%
      dplyr::mutate(
        prettyname = fgsea_res$prettyname[i],
        is_leading =
          .data[[label_col]] %in%
          unlist(
            fgsea_res$leadingEdge[[i]],
            use.names = FALSE
          )
      )
  })

  volcano_df <- volcano_df %>%
    dplyr::mutate(
      direction = dplyr::case_when(
        !!sym(log2fc_col) > fc_thresh &
          !!sym(padj_col) < 0.05 ~ group1,

        !!sym(log2fc_col) < -fc_thresh &
          !!sym(padj_col) < 0.05 ~ group2,

        TRUE ~ "n.s."
      )
    )

  max_fc <- max(
    abs(volcano_df[[log2fc_col]]),
    na.rm = TRUE
  )

  max_fc <- ceiling(max_fc)

  if (max_fc %% 2 != 0) {
    max_fc <- max_fc + 1
  }

  if (max_fc == 0) {
    max_fc <- 2
  }

  xlims <- c(-max_fc, max_fc)

  color_map <- setNames(
    c("#FC8D62", "#56B4E9", "gray80"),
    c(group1, group2, "n.s.")
  )

  bg <- volcano_df %>%
    dplyr::filter(!is_leading)

  le <- volcano_df %>%
    dplyr::filter(is_leading)

  g1_nchar <- length(group1)
  g2_nchar <- length(group2)

  volc_title <- paste0(
    "Differential gene expression", "  \n",
    "<span style='color:#308fc6;'>Enriched in ", group2, "</span>",
    "<span style='color:#ffffff;'>-------------------------------</span>",
    "<span style='color:#e16a3b;'>Enriched in ", group1, "</span>"
  )

  volc_caption <- paste0(
    "Leading edge genes from pathway are outlined with black circle."
  )

  p_volc <- ggplot(
    volcano_df,
    aes(
      x = !!sym(log2fc_col),
      y = -log10(!!sym(padj_col))
    )
  ) +
    geom_point(
      data = bg,
      aes(color = direction),
      size = 0.8,
      alpha = 0.5
    ) +
    geom_point(
      data = le,
      aes(fill = direction),
      shape = 21,
      color = "black",
      size = 2,
      stroke = 0.4
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      lty = 2,
      color = "gray50"
    ) +
    geom_vline(
      xintercept = c(-fc_thresh, fc_thresh),
      lty = 2,
      color = "gray50"
    ) +
    facet_grid(
      prettyname ~ .
    ) +
    scale_color_manual(
      values = color_map,
      guide = "none"
    ) +
    scale_fill_manual(
      values = color_map,
      guide = "none"
    ) +
    coord_cartesian(
      xlim = xlims,
      clip = "on"
    ) +
    theme_minimal(
      base_size = text_size
    ) +
    theme(
      plot.title = ggtext::element_markdown(
        hjust = 0.5,
        face = "bold",
        size = text_size + 1
      ),
      plot.caption = element_text(
        hjust = 0.5
      ),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.4
      ),
      strip.text.y = element_blank(),
      strip.background = element_blank(),
      axis.ticks.length.x = unit(0.15, "cm"),
      axis.text.x = element_text(
        vjust = 2
      ),
      axis.title.x = element_text(
        margin = margin(t = -24)
      ),
      plot.margin = margin(
        0.5, 1, 0.1, 0.2,
        "cm"
      )
    ) +
    labs(
      title = volc_title,
      caption = volc_caption,
      x = bquote(~log[2] ~ "Fold Change"),
      y = bquote(~-log[10] ~ "(adjusted p-value)")
    )

  # ---- volcano gene labels -------------------------------------------------
  gene_label_log2fc_thresh <-
    if (is.null(gene_label_log2fc_thresh)) {
      fc_thresh
    } else {
      gene_label_log2fc_thresh
    }

  if (nrow(le) > 0 && !identical(top_n_gene_labels, 0)) {

    label_df <- le %>%
      dplyr::filter(
        !!sym(padj_col) < gene_label_padj_thresh,
        abs(!!sym(log2fc_col)) > gene_label_log2fc_thresh
      )

    if (!is.null(top_n_gene_labels) && nrow(label_df) > 0) {
      label_df <- label_df %>%
        dplyr::group_by(prettyname) %>%
        dplyr::slice_max(
          order_by = abs(!!sym(log2fc_col)),
          n = top_n_gene_labels
        ) %>%
        dplyr::ungroup()
    }

    if (nrow(label_df) == 0) {

      message(sprintf(
        "No leading-edge genes pass padj < %.3g & |log2FC| > %.3g -- no gene labels drawn.",
        gene_label_padj_thresh,
        gene_label_log2fc_thresh
      ))

    } else {

      max_per_panel <-
        label_df %>%
        dplyr::count(prettyname) %>%
        dplyr::pull(n) %>%
        max()

      if (max_per_panel > 40) {
        message(sprintf(
          paste0(
            "Note: up to %d significant leading-edge genes are being labeled ",
            "in a single facet. Consider setting top_n_gene_labels to a ",
            "smaller number if labels overlap too much."
          ),
          max_per_panel
        ))
      }

      p_volc <- p_volc +
        ggrepel::geom_text_repel(
          data = label_df,
          aes(label = !!sym(label_col)),
          size = gene_label_size + 1.5,
          max.overlaps = Inf,
          min.segment.length = 0.1,
          segment.size = 0.25,
          segment.alpha = 0.6,
          box.padding = 0.25,
          point.padding = 0.1,
          force = 1,
          seed = 42
        )
    }
  }

    # ==========================================================================
  # THIRD PANEL: FGSEA-STYLE RUNNING ENRICHMENT PLOT
  #
  # This reproduces the visual style of fgsea::plotEnrichment(), but as one
  # faceted ggplot so that pathway rows line up exactly with the lollipop
  # and volcano panels.
  #
  # The ranking statistic is log2FC, matching the fgsea ranking described
  # above. Leading-edge genes are colored using the same direction/significance
  # definitions as the volcano plot.
  # ==========================================================================

  # Reconstruct the ranked statistics used for fgsea.
  #
  # IMPORTANT:
  # This assumes fgsea was run using log2FC, as discussed above.
  stats <- de_res[[log2fc_col]]
  names(stats) <- de_res[[label_col]]

  # Remove missing values.
  keep_stats <- !is.na(stats) & !is.na(names(stats)) & nzchar(names(stats))
  stats <- stats[keep_stats]

  # If duplicate gene names exist, retain the entry with the largest
  # absolute log2FC. This prevents ambiguous matching between the DE table
  # and the fgsea leading-edge genes.
  stats_df <- tibble::tibble(
    gene = names(stats),
    stat = as.numeric(stats)
  ) %>%
    dplyr::group_by(gene) %>%
    dplyr::slice_max(
      order_by = abs(stat),
      n = 1,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()

  stats <- stats_df$stat
  names(stats) <- stats_df$gene

  # fgsea ranks from high to low for the supplied statistic.
  stats <- sort(stats, decreasing = TRUE)

  # --------------------------------------------------------------------------
  # Calculate the running enrichment score for every selected pathway.
  #
  # This follows the weighted running-sum logic used by fgsea/plotEnrichment:
  #
  #   hit contribution  = |stat|^gseaParam / sum(|stat_hit|^gseaParam)
  #   miss contribution = 1 / (N - Nh)
  #
  # gseaParam = 1 corresponds to the standard weighted enrichment score.
  # --------------------------------------------------------------------------

  gseaParam <- 1

  enrichment_df <- purrr::map_dfr(seq_len(n_path), function(i) {

    pathway_genes <- unique(
      unlist(
        fgsea_res$leadingEdge[[i]],
        use.names = FALSE
      )
    )

    # We need the complete pathway here, not just the leading edge.
    # fgsea's TSV doesn't retain the original pathway membership, so use the
    # leading-edge genes for the enrichment trace if no complete pathway list
    # is available.
    #
    # NOTE: If your fgsea pathway definitions are available in the environment,
    # this can be replaced with the complete pathway gene set. See note below.
    pathway_genes <- pathway_genes[
      pathway_genes %in% names(stats)
    ]

    N <- length(stats)
    hit <- names(stats) %in% pathway_genes
    Nh <- sum(hit)

    if (Nh == 0 || Nh == N) {
      return(NULL)
    }

    weights <- abs(stats[hit])^gseaParam
    weights[!is.finite(weights)] <- 0

    if (sum(weights) == 0) {
      weights <- rep(1, Nh)
    }

    hit_increment <- weights / sum(weights)
    miss_increment <- 1 / (N - Nh)

    running_es <- numeric(N)

    hit_counter <- 0

    for (j in seq_len(N)) {

      if (hit[j]) {

        hit_counter <- hit_counter + 1

        running_es[j] <-
          if (j == 1) 0 else running_es[j - 1]

        running_es[j] <-
          running_es[j] + hit_increment[hit_counter]

      } else {

        running_es[j] <-
          if (j == 1) 0 else running_es[j - 1]

        running_es[j] <-
          running_es[j] - miss_increment
      }
    }

    tibble::tibble(
      prettyname = fgsea_res$prettyname[i],
      rank = seq_len(N),
      gene = names(stats),
      stat = as.numeric(stats),
      is_pathway_gene = hit,
      running_es = running_es
    )
  })

  # --------------------------------------------------------------------------
  # Identify which genes in the enrichment trace belong to the leading edge
  # and classify them using EXACTLY the same rules as the volcano plot.
  # --------------------------------------------------------------------------

  if (nrow(enrichment_df) > 0) {

    leading_edge_lookup <- purrr::map_dfr(seq_len(n_path), function(i) {

      le_genes <- unique(
        unlist(
          fgsea_res$leadingEdge[[i]],
          use.names = FALSE
        )
      )

      if (length(le_genes) == 0) {
        return(tibble::tibble(
          prettyname = character(0),
          gene = character(0),
          is_leading_edge = logical(0)
        ))
      }

      tibble::tibble(
        prettyname = fgsea_res$prettyname[i],
        gene = le_genes,
        is_leading_edge = TRUE
      )
    })

    enrichment_df <- enrichment_df %>%
      dplyr::left_join(
        leading_edge_lookup,
        by = c("prettyname", "gene")
      ) %>%
      dplyr::mutate(
        is_leading_edge = dplyr::coalesce(
          is_leading_edge,
          FALSE
        )
      )

    # Bring in DE significance/direction.
    de_direction <- de_res %>%
      dplyr::transmute(
        gene = .data[[label_col]],
        de_log2fc = .data[[log2fc_col]],
        de_padj = .data[[padj_col]]
      ) %>%
      dplyr::group_by(gene) %>%
      dplyr::slice_max(
        order_by = abs(de_log2fc),
        n = 1,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        direction = dplyr::case_when(
          de_log2fc > fc_thresh &
            de_padj < 0.05 ~ group1,

          de_log2fc < -fc_thresh &
            de_padj < 0.05 ~ group2,

          TRUE ~ "n.s."
        )
      ) %>%
      dplyr::select(
        gene,
        direction
      )

    enrichment_df <- enrichment_df %>%
      dplyr::left_join(
        de_direction,
        by = "gene"
      ) %>%
      dplyr::mutate(
        direction = dplyr::coalesce(
          direction,
          "n.s."
        )
      )
  }

  # --------------------------------------------------------------------------
  # Build the enrichment plot.
  #
  # The pathway facets use EXACTLY the same factor levels as p_lolli and
  # p_volc, so every pathway occupies the same row in all three panels.
  # --------------------------------------------------------------------------

  if (nrow(enrichment_df) > 0) {

    # All pathway-gene positions get a subtle gray tick.
    pathway_hits <- enrichment_df %>%
      dplyr::filter(is_pathway_gene)

    # Leading-edge positions get colored ticks.
    leading_hits <- enrichment_df %>%
      dplyr::filter(is_leading_edge)

    p_leading <- ggplot(
      enrichment_df,
      aes(
        x = rank,
        y = running_es
      )
    ) +

      # Zero line, as in plotEnrichment().
      geom_hline(
        yintercept = 0,
        color = "gray50",
        linewidth = 0.4
      ) +

      # Running enrichment score.
      geom_line(
        color = "black",
        linewidth = 0.65
      ) +

      # All pathway genes: subtle gray ticks.
      geom_rug(
        data = pathway_hits,
        sides = "b",
        color = "gray75",
        linewidth = 0.35,
        length = grid::unit(0.035, "npc")
      ) +

      # Leading-edge genes: colored ticks.
      geom_rug(
        data = leading_hits,
        aes(
          color = direction
        ),
        sides = "b",
        linewidth = 1.1,
        length = grid::unit(0.075, "npc")
      ) +

      facet_grid(
        prettyname ~ .,
        scales = "free_y"
      ) +

      scale_color_manual(
        values = color_map,
        breaks = c(group1, group2, "n.s."),
        drop = FALSE,
        name = NULL
      ) +

      theme_minimal(
        base_size = text_size
      ) +

      theme(
        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 0.4
        ),

        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(
          color = "gray92",
          linewidth = 0.3
        ),

        strip.text.y = element_blank(),
        strip.background = element_blank(),

        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),

        axis.ticks.length.x = unit(0.15, "cm"),

        axis.text.x = element_text(
          vjust = 2
        ),
        axis.title.x = element_text(
          margin = margin(t = -24)
        ),
        legend.position = "right",
        legend.box = "vertical",
        legend.justification = "left",
        legend.text = element_text(
          size = text_size - 1
        ),
        legend.title = element_text(
          size = text_size - 1
        ),

        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = text_size + 1
        ),

        plot.caption = element_text(
          hjust = 0.5
        ),

        plot.margin = margin(
          0.5, 0.5, 0.1, 0.2,
          "cm"
        )
      ) +

      labs(
        title = "Leading edge enrichment",
        caption = "Genes are colored by group in which they are enriched.",
        x = "Rank in log2FC-sorted gene list",
        y = "Running enrichment score",
        color = "Enrichment"
      )

  } else {

    p_leading <- ggplot() +
      annotate(
        "text",
        x = 0,
        y = 0,
        label = "No leading-edge genes found",
        size = text_size / 3
      ) +
      theme_void(
        base_size = text_size
      ) +
      theme(
        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = text_size + 1
        ),
        plot.margin = margin(
          0.5, 0.5, 0.1, 0.2,
          "cm"
        )
      ) +
      labs(
        title = "Leading edge enrichment"
      )
  }

  # ---- combine -------------------------------------------------------------
  combo_title <- paste0(
    cell_type, ": ",
    gsub("_", " ", comparison),
    "\n"
  )

  combo <- p_lolli +
    patchwork::plot_spacer() +
    p_volc +
    p_leading +
    patchwork::plot_layout(
      widths = c(
        lollipop_width_ratio,
        0.1,
        volcano_width_ratio,
        3
      ),
      guides = "keep"
    ) +
    patchwork::plot_annotation(
      title = combo_title,
      theme = theme(
        plot.title = ggtext::element_markdown(
          hjust = 0.5,
          face = "bold",
          size = text_size + 4
        )
      )
    )

  # ---- save ----------------------------------------------------------------
  if (save) {

    if (
      identical(top_n_gene_labels, 0) ||
      nrow(le) == 0
    ) {

      max_genes_labeled <- 0

    } else {

      sig_le <- le %>%
        dplyr::filter(
          !!sym(padj_col) < gene_label_padj_thresh,
          abs(!!sym(log2fc_col)) > gene_label_log2fc_thresh
        )

      genes_per_pathway <- if (nrow(sig_le) == 0) {

        0

      } else {

        sig_le %>%
          dplyr::count(prettyname) %>%
          dplyr::pull(n)
      }

      max_genes_labeled <- if (!is.null(top_n_gene_labels)) {

        min(
          max(genes_per_pathway, 0),
          top_n_gene_labels
        )

      } else {

        max(genes_per_pathway, 0)
      }
    }

    per_row_height <- 0.55 +
      0.035 * max_genes_labeled

    if (is.null(height)) {
      height <- max(
        8,
        n_path * per_row_height + 3
      )
    }

    if (is.null(width)) {
      width <- max(
        15,
        4.5 *
          (
            lollipop_width_ratio +
              volcano_width_ratio
          ) / 2 +
          4
      )
    }

    if (is.null(filename)) {

      out_dir <- file.path(
        fgsea_output_prefix,
        comparison,
        cell_type
      )

      dir.create(
        out_dir,
        recursive = TRUE,
        showWarnings = FALSE
      )

      filename <- file.path(
        out_dir,
        sprintf(
          "%s__%s__%s__lollipop_volcano_combo",
          comparison,
          cell_type,
          pathway_name
        )
      )
    }

    if (
      exists(
        "plot_pdf_and_png",
        mode = "function"
      )
    ) {

      plot_pdf_and_png(
        plot = combo,
        filename = filename,
        h = height,
        w = width,
        res = res
      )

    } else {

      grDevices::pdf(
        paste0(filename, ".pdf"),
        height = height,
        width = width
      )

      print(combo)

      grDevices::dev.off()

      grDevices::png(
        paste0(filename, ".png"),
        height = height,
        width = width,
        res = res,
        units = "in"
      )

      print(combo)

      grDevices::dev.off()
    }

    message(
      sprintf(
        "Saved combo plot to %s.pdf and %s.png",
        filename,
        filename
      )
    )
  }

  combo
}

```r
PlotPathwayVolcanoCombo <- function(
    comparison,
    cell_type,
    de_output_prefix     = if (exists("CFG")) CFG$de_output_prefix else stop("Supply 'de_output_prefix'."),
    fgsea_output_prefix  = if (exists("CFG")) CFG$fgsea_output_prefix else stop("Supply 'fgsea_output_prefix'."),
    pathway_name         = if (exists("CFG")) CFG$pathway_name else stop("Supply 'pathway_name'."),
    log2fc_col           = if (exists("CFG")) CFG$log2fc_col else "avg_log2FC",
    padj_col             = if (exists("CFG")) CFG$padj_col else "p_val_adj",
    label_col            = if (exists("CFG")) CFG$label_col else "gene",
    fc_thresh            = if (exists("CFG")) CFG$filter_log2fc else 0.25,
    padj_thresh          = NULL,
    top_n_pathways       = if (exists("CFG")) CFG$fgsea_top_n else 10,

    # ------------------------------------------------------------------------
    # Pathway definitions
    #
    # If pathways = NULL, get_msigdb_pathways() is called.
    # Prefer passing the exact pathway object used for the original fgsea run.
    # ------------------------------------------------------------------------
    pathways             = NULL,
    species              = "Homo sapiens",
    pathway_category     = "H",
    pathway_subcategory  = NULL,

    top_n_gene_labels    = 30,
    gene_label_padj_thresh   = 0.05,
    gene_label_log2fc_thresh = NULL,
    gene_label_size      = 3,
    text_size            = 12,
    pathway_label_wrap   = 18,
    lollipop_width_ratio = 1,
    volcano_width_ratio  = 5,
    save                 = TRUE,
    filename             = NULL,
    height               = NULL,
    width                = NULL,
    res                  = if (exists("CFG")) CFG$fgsea_res else 600
) {

  stopifnot(is.character(comparison), length(comparison) == 1)
  stopifnot(is.character(cell_type),  length(cell_type)  == 1)

  # ==========================================================================
  # LOCATE + READ INPUT FILES
  # ==========================================================================

  de_file <- file.path(
    de_output_prefix, comparison, cell_type,
    sprintf(
      "%s__%s__results_raw.tsv",
      comparison,
      cell_type
    )
  )

  fgsea_file <- file.path(
    fgsea_output_prefix, comparison, cell_type,
    sprintf(
      "%s__%s__%s__fgsea_results.tsv",
      comparison,
      cell_type,
      pathway_name
    )
  )

  if (!file.exists(de_file)) {
    stop("DE results file not found: ", de_file)
  }

  if (!file.exists(fgsea_file)) {
    stop("fgsea results file not found: ", fgsea_file)
  }

  de_res <- readr::read_tsv(
    de_file,
    show_col_types = FALSE
  )

  fgsea_res <- readr::read_tsv(
    fgsea_file,
    show_col_types = FALSE
  )

  for (col in c(log2fc_col, padj_col, label_col)) {

    if (!col %in% colnames(de_res)) {

      stop(
        sprintf(
          "Column '%s' not found in DE results file: %s",
          col,
          de_file
        )
      )
    }
  }

  required_fgsea_cols <- c(
    "pathway",
    "NES",
    "padj",
    "size",
    "leadingEdge"
  )

  missing_fg <- setdiff(
    required_fgsea_cols,
    colnames(fgsea_res)
  )

  if (length(missing_fg) > 0) {

    stop(
      sprintf(
        "fgsea results file is missing column(s): %s",
        paste(missing_fg, collapse = ", ")
      )
    )
  }

  if (nrow(fgsea_res) == 0) {
    stop(
      "fgsea results file has no rows: ",
      fgsea_file
    )
  }

  # ==========================================================================
  # GET PATHWAY DEFINITIONS
  #
  # Prefer pathways supplied directly by the user because those can be the
  # exact gene sets used for the original fgsea analysis.
  #
  # Otherwise retrieve them using get_msigdb_pathways().
  # ==========================================================================

  if (is.null(pathways)) {

    if (!exists(
      "get_msigdb_pathways",
      mode = "function"
    )) {

      stop(
        paste0(
          "No 'pathways' object was supplied and ",
          "'get_msigdb_pathways()' is not available."
        )
      )
    }

    pathways <- get_msigdb_pathways(
      species = species,
      category = pathway_category,
      subcategory = pathway_subcategory
    )
  }

  if (!is.list(pathways) || is.null(names(pathways))) {

    stop(
      "'pathways' must be a named list of gene sets, ",
      "such as the object returned by get_msigdb_pathways()."
    )
  }

  # Check that all selected fgsea pathways are present in the pathway object.
  missing_pathways <- setdiff(
    as.character(fgsea_res$pathway),
    names(pathways)
  )

  if (length(missing_pathways) > 0) {

    stop(
      paste0(
        "The following fgsea pathways were not found in the supplied ",
        "pathway gene sets:\n",
        paste(missing_pathways, collapse = "\n"),
        "\n\n",
        "If these are MSigDB pathways, make sure the same species, ",
        "category/subcategory, MSigDB version, and gene identifiers were ",
        "used for the original fgsea analysis."
      )
    )
  }

  # ==========================================================================
  # PRETTY PATHWAY NAMES
  # ==========================================================================

  if (!"prettyname" %in% colnames(fgsea_res)) {

    if ("shortname" %in% colnames(fgsea_res)) {

      fgsea_res$prettyname <-
        gsub(
          "_",
          " ",
          fgsea_res$shortname
        )

    } else {

      fgsea_res$prettyname <-
        gsub(
          "_",
          " ",
          fgsea_res$pathway
        )
    }
  }

  # ==========================================================================
  # GROUP1 / GROUP2
  # ==========================================================================

  if (all(c("group1", "group2") %in% colnames(fgsea_res))) {

    group1 <- unique(fgsea_res$group1)[1]
    group2 <- unique(fgsea_res$group2)[1]

  } else if (all(c("group1", "group2") %in% colnames(de_res))) {

    group1 <- unique(de_res$group1)[1]
    group2 <- unique(de_res$group2)[1]

  } else {

    parts <- strsplit(
      comparison,
      "_vs_"
    )[[1]]

    group1 <- parts[1]
    group2 <- parts[2]
  }

  # ==========================================================================
  # PARSE LEADING EDGE
  # ==========================================================================

  fgsea_res$leadingEdge <- lapply(
    fgsea_res$leadingEdge,
    function(x) {

      x <- unlist(
        x,
        use.names = FALSE
      )

      x <- as.character(x)

      x <- x[
        !is.na(x) &
          nzchar(trimws(x))
      ]

      if (length(x) == 0) {
        return(character(0))
      }

      unlist(
        strsplit(
          trimws(x),
          "\\s+"
        ),
        use.names = FALSE
      )
    }
  )

  # ==========================================================================
  # FILTER / SELECT PATHWAYS
  # ==========================================================================

  if (!is.null(padj_thresh)) {

    fgsea_res <- fgsea_res %>%
      dplyr::filter(
        padj < padj_thresh
      )

    if (nrow(fgsea_res) == 0) {

      stop(
        sprintf(
          "No pathways remain after padj < %.3g.",
          padj_thresh
        )
      )
    }
  }

  if (!is.null(top_n_pathways)) {

    fgsea_res <- dplyr::bind_rows(

      fgsea_res %>%
        dplyr::filter(
          NES > 0
        ) %>%
        dplyr::slice_max(
          order_by = NES,
          n = top_n_pathways
        ),

      fgsea_res %>%
        dplyr::filter(
          NES < 0
        ) %>%
        dplyr::slice_min(
          order_by = NES,
          n = top_n_pathways
        )
    )
  }

  if (nrow(fgsea_res) == 0) {
    stop(
      "No pathways available to plot after filtering."
    )
  }

  # Order facets by NES, highest at top.
  fgsea_res <- fgsea_res %>%
    dplyr::arrange(
      dplyr::desc(NES)
    )

  pathway_levels <- fgsea_res$prettyname

  fgsea_res <- fgsea_res %>%
    dplyr::mutate(
      prettyname = factor(
        prettyname,
        levels = pathway_levels
      )
    )

  n_path <- nrow(fgsea_res)

  padj_cap <- max(
    0.05,
    max(
      fgsea_res$padj,
      na.rm = TRUE
    )
  )

  # ==========================================================================
  # LEFT PANEL: LOLLIPOP
  # ==========================================================================

  lolli_title <- paste0(
    "Signficant (padj<0.05) pathways",
    "  \n",
    "Gene set collection: ",
    pathway_name
  )

  lolli_caption <- paste0(
    "Top ",
    top_n_pathways,
    " pathways up and down by NES are shown."
  )

  size_breaks <- scales::breaks_pretty(
    n = 3
  )(
    fgsea_res$size
  )

  size_breaks <- unique(
    round(size_breaks)
  )

  size_breaks <- size_breaks[
    size_breaks > 0
  ]

  p_lolli <- ggplot(
    fgsea_res,
    aes(
      x = 0,
      y = NES
    )
  ) +

    geom_segment(
      aes(
        x = 0,
        xend = 0,
        y = 0,
        yend = NES,
        color = padj
      ),
      linewidth = 1
    ) +

    geom_point(
      aes(
        color = padj,
        size = size
      )
    ) +

    geom_hline(
      yintercept = 0,
      color = "black"
    ) +

    coord_flip() +

    facet_grid(
      prettyname ~ .,
      switch = "y",
      labeller = labeller(
        prettyname = label_wrap_gen(
          width = pathway_label_wrap
        )
      )
    ) +

    scale_color_viridis_c(
      limits = c(
        0,
        padj_cap
      ),
      direction = -1,
      option = "viridis",
      end = 0.9,
      begin = 0.25
    ) +

    scale_x_continuous(
      breaks = NULL,
      expand = expansion(
        mult = 0.6
      )
    ) +

    scale_size_continuous(
      range = c(2, 6),
      breaks = size_breaks
    ) +

    theme_light(
      base_size = text_size
    ) +

    theme(

      plot.title = element_text(
        hjust = 0.7,
        face = "bold",
        size = text_size + 1
      ),

      plot.title.position = "plot",

      plot.caption = element_text(
        hjust = 0.5
      ),

      plot.caption.position = "plot",

      panel.border = element_rect(
        colour = "black"
      ),

      axis.ticks.x = element_line(
        color = "black"
      ),

      axis.ticks.y = element_blank(),

      axis.title.y = element_blank(),

      axis.text.y = element_blank(),

      strip.background = element_rect(
        fill = "grey90",
        color = "black"
      ),

      strip.text.y.left = element_text(
        colour = "black",
        face = "bold",
        size = text_size + 1,
        angle = 0,
        hjust = 1
      ),

      strip.placement = "outside",

      legend.key.height = unit(
        0.5,
        "cm"
      ),

      legend.location = "plot",

      legend.position = "left",

      legend.justification = "left",

      legend.box.just = "left",

      legend.box = "vertical",

      legend.title = element_text(
        size = text_size - 1
      ),

      legend.text = element_text(
        size = text_size - 1
      ),

      plot.margin = margin(
        0.5,
        0.2,
        0.5,
        1,
        "cm"
      )
    ) +

    labs(
      title = lolli_title,
      caption = lolli_caption,
      y = "Normalized enrichment score\n(NES)",
      color = "Adjusted\np-value",
      size = "Genes in\npathway"
    ) +

    guides(
      color = guide_colorbar(
        order = 1,
        direction = "vertical"
      ),

      size = guide_legend(
        order = 2,
        direction = "vertical"
      )
    )

  # ==========================================================================
  # RIGHT PANEL: VOLCANO
  # ==========================================================================

  volcano_df <- purrr::map_dfr(
    seq_len(n_path),
    function(i) {

      de_res %>%
        dplyr::mutate(
          prettyname = fgsea_res$prettyname[i],

          is_leading =
            .data[[label_col]] %in%
            unlist(
              fgsea_res$leadingEdge[[i]],
              use.names = FALSE
            )
        )
    }
  )

  volcano_df <- volcano_df %>%
    dplyr::mutate(
      direction = dplyr::case_when(

        !!sym(log2fc_col) > fc_thresh &
          !!sym(padj_col) < 0.05 ~ group1,

        !!sym(log2fc_col) < -fc_thresh &
          !!sym(padj_col) < 0.05 ~ group2,

        TRUE ~ "n.s."
      )
    )

  max_fc <- max(
    abs(
      volcano_df[[log2fc_col]]
    ),
    na.rm = TRUE
  )

  max_fc <- ceiling(
    max_fc
  )

  if (max_fc %% 2 != 0) {
    max_fc <- max_fc + 1
  }

  if (max_fc == 0) {
    max_fc <- 2
  }

  xlims <- c(
    -max_fc,
    max_fc
  )

  color_map <- setNames(
    c(
      "#FC8D62",
      "#56B4E9",
      "gray80"
    ),
    c(
      group1,
      group2,
      "n.s."
    )
  )

  bg <- volcano_df %>%
    dplyr::filter(
      !is_leading
    )

  le <- volcano_df %>%
    dplyr::filter(
      is_leading
    )

  volc_title <- paste0(
    "Differential gene expression",
    "  \n",
    "<span style='color:#308fc6;'>Enriched in ",
    group2,
    "</span>",
    "<span style='color:#ffffff;'>-------------------------------</span>",
    "<span style='color:#e16a3b;'>Enriched in ",
    group1,
    "</span>"
  )

  volc_caption <- paste0(
    "Leading edge genes from pathway are outlined with black circle."
  )

  p_volc <- ggplot(
    volcano_df,
    aes(
      x = !!sym(log2fc_col),
      y = -log10(!!sym(padj_col))
    )
  ) +

    geom_point(
      data = bg,
      aes(
        color = direction
      ),
      size = 0.8,
      alpha = 0.5
    ) +

    geom_point(
      data = le,
      aes(
        fill = direction
      ),
      shape = 21,
      color = "black",
      size = 2,
      stroke = 0.4
    ) +

    geom_hline(
      yintercept = -log10(0.05),
      lty = 2,
      color = "gray50"
    ) +

    geom_vline(
      xintercept = c(
        -fc_thresh,
        fc_thresh
      ),
      lty = 2,
      color = "gray50"
    ) +

    facet_grid(
      prettyname ~ .
    ) +

    scale_color_manual(
      values = color_map,
      guide = "none"
    ) +

    scale_fill_manual(
      values = color_map,
      guide = "none"
    ) +

    coord_cartesian(
      xlim = xlims,
      clip = "on"
    ) +

    theme_minimal(
      base_size = text_size
    ) +

    theme(

      plot.title = ggtext::element_markdown(
        hjust = 0.5,
        face = "bold",
        size = text_size + 1
      ),

      plot.caption = element_text(
        hjust = 0.5
      ),

      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.4
      ),

      strip.text.y = element_blank(),

      strip.background = element_blank(),

      axis.ticks.length.x = unit(
        0.15,
        "cm"
      ),

      axis.text.x = element_text(
        vjust = 2
      ),

      axis.title.x = element_text(
        margin = margin(
          t = -24
        )
      ),

      plot.margin = margin(
        0.5,
        1,
        0.1,
        0.2,
        "cm"
      )
    ) +

    labs(
      title = volc_title,
      caption = volc_caption,
      x = bquote(
        ~log[2] ~ "Fold Change"
      ),
      y = bquote(
        ~-log[10] ~ "(adjusted p-value)"
      )
    )

  # ==========================================================================
  # VOLCANO GENE LABELS
  # ==========================================================================

  gene_label_log2fc_thresh <-
    if (is.null(gene_label_log2fc_thresh)) {
      fc_thresh
    } else {
      gene_label_log2fc_thresh
    }

  if (
    nrow(le) > 0 &&
    !identical(
      top_n_gene_labels,
      0
    )
  ) {

    label_df <- le %>%
      dplyr::filter(
        !!sym(padj_col) < gene_label_padj_thresh,
        abs(
          !!sym(log2fc_col)
        ) > gene_label_log2fc_thresh
      )

    if (
      !is.null(top_n_gene_labels) &&
      nrow(label_df) > 0
    ) {

      label_df <- label_df %>%
        dplyr::group_by(
          prettyname
        ) %>%
        dplyr::slice_max(
          order_by = abs(
            !!sym(log2fc_col)
          ),
          n = top_n_gene_labels
        ) %>%
        dplyr::ungroup()
    }

    if (nrow(label_df) == 0) {

      message(
        sprintf(
          paste0(
            "No leading-edge genes pass padj < %.3g & ",
            "|log2FC| > %.3g -- no gene labels drawn."
          ),
          gene_label_padj_thresh,
          gene_label_log2fc_thresh
        )
      )

    } else {

      max_per_panel <-
        label_df %>%
        dplyr::count(
          prettyname
        ) %>%
        dplyr::pull(n) %>%
        max()

      if (max_per_panel > 40) {

        message(
          sprintf(
            paste0(
              "Note: up to %d significant leading-edge genes are being ",
              "labeled in a single facet. Consider setting ",
              "top_n_gene_labels to a smaller number if labels overlap too much."
            ),
            max_per_panel
          )
        )
      }

      p_volc <- p_volc +
        ggrepel::geom_text_repel(
          data = label_df,
          aes(
            label = !!sym(label_col)
          ),
          size = gene_label_size + 1.5,
          max.overlaps = Inf,
          min.segment.length = 0.1,
          segment.size = 0.25,
          segment.alpha = 0.6,
          box.padding = 0.25,
          point.padding = 0.1,
          force = 1,
          seed = 42
        )
    }
  }

  # ==========================================================================
  # RANKED GENE LIST FOR ENRICHMENT PLOT
  #
  # This uses log2FC as the ranking statistic, consistent with your fgsea
  # analysis.
  # ==========================================================================

  stats <- de_res[[log2fc_col]]

  names(stats) <- de_res[[label_col]]

  keep_stats <-
    !is.na(stats) &
    !is.na(names(stats)) &
    nzchar(names(stats))

  stats <- stats[
    keep_stats
  ]

  # Handle duplicate gene names.
  #
  # Keep the occurrence with the largest absolute log2FC.
  stats_df <- tibble::tibble(
    gene = names(stats),
    stat = as.numeric(stats)
  ) %>%
    dplyr::group_by(
      gene
    ) %>%
    dplyr::slice_max(
      order_by = abs(stat),
      n = 1,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()

  stats <- stats_df$stat

  names(stats) <- stats_df$gene

  # fgsea ranking: highest statistic first.
  stats <- sort(
    stats,
    decreasing = TRUE
  )

  # ==========================================================================
  # FGSEA-STYLE RUNNING ENRICHMENT
  #
  # IMPORTANT:
  # pathway_genes comes from the FULL pathway in `pathways`, NOT from
  # fgsea_res$leadingEdge.
  #
  # fgsea_res$leadingEdge is only used later to identify the leading-edge
  # genes that should receive colored ticks.
  # ==========================================================================

  gseaParam <- 1

  enrichment_df <- purrr::map_dfr(
    seq_len(n_path),
    function(i) {

      pathway_id <- as.character(
        fgsea_res$pathway[i]
      )

      # FULL pathway from MSigDB / supplied pathway object.
      pathway_genes <- unique(
        pathways[[pathway_id]]
      )

      pathway_genes <- as.character(
        pathway_genes
      )

      # Restrict pathway genes to genes actually present in ranked DE list.
      pathway_genes <- pathway_genes[
        pathway_genes %in% names(stats)
      ]

      N <- length(stats)

      hit <- names(stats) %in% pathway_genes

      Nh <- sum(hit)

      if (
        Nh == 0 ||
        Nh == N
      ) {
        return(NULL)
      }

      weights <- abs(
        stats[hit]
      )^gseaParam

      weights[
        !is.finite(weights)
      ] <- 0

      if (
        sum(weights) == 0
      ) {

        weights <- rep(
          1,
          Nh
        )
      }

      hit_increment <-
        weights / sum(weights)

      miss_increment <-
        1 / (N - Nh)

      running_es <- numeric(N)

      hit_counter <- 0

      for (j in seq_len(N)) {

        if (hit[j]) {

          hit_counter <- hit_counter + 1

          running_es[j] <-
            if (j == 1) {
              0
            } else {
              running_es[j - 1]
            }

          running_es[j] <-
            running_es[j] +
            hit_increment[hit_counter]

        } else {

          running_es[j] <-
            if (j == 1) {
              0
            } else {
              running_es[j - 1]
            }

          running_es[j] <-
            running_es[j] -
            miss_increment
        }
      }

      tibble::tibble(
        prettyname = fgsea_res$prettyname[i],
        pathway = pathway_id,
        rank = seq_len(N),
        gene = names(stats),
        stat = as.numeric(stats),
        is_pathway_gene = hit,
        running_es = running_es
      )
    }
  )

  # ==========================================================================
  # IDENTIFY LEADING-EDGE GENES
  #
  # These are the genes fgsea actually reported as belonging to the leading
  # edge. They are NOT used to calculate the running enrichment curve.
  # ==========================================================================

  if (nrow(enrichment_df) > 0) {

    leading_edge_lookup <- purrr::map_dfr(
      seq_len(n_path),
      function(i) {

        le_genes <- unique(
          unlist(
            fgsea_res$leadingEdge[[i]],
            use.names = FALSE
          )
        )

        if (length(le_genes) == 0) {

          return(
            tibble::tibble(
              prettyname = character(0),
              gene = character(0),
              is_leading_edge = logical(0)
            )
          )
        }

        tibble::tibble(
          prettyname = fgsea_res$prettyname[i],
          gene = le_genes,
          is_leading_edge = TRUE
        )
      }
    )

    enrichment_df <- enrichment_df %>%
      dplyr::left_join(
        leading_edge_lookup,
        by = c(
          "prettyname",
          "gene"
        )
      ) %>%
      dplyr::mutate(
        is_leading_edge =
          dplyr::coalesce(
            is_leading_edge,
            FALSE
          )
      )

    # ------------------------------------------------------------------------
    # DE direction/significance for coloring leading-edge genes.
    # ------------------------------------------------------------------------

    de_direction <- de_res %>%
      dplyr::transmute(
        gene = .data[[label_col]],
        de_log2fc = .data[[log2fc_col]],
        de_padj = .data[[padj_col]]
      ) %>%
      dplyr::group_by(
        gene
      ) %>%
      dplyr::slice_max(
        order_by = abs(de_log2fc),
        n = 1,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        direction = dplyr::case_when(

          de_log2fc > fc_thresh &
            de_padj < 0.05 ~ group1,

          de_log2fc < -fc_thresh &
            de_padj < 0.05 ~ group2,

          TRUE ~ "n.s."
        )
      ) %>%
      dplyr::select(
        gene,
        direction
      )

    enrichment_df <- enrichment_df %>%
      dplyr::left_join(
        de_direction,
        by = "gene"
      ) %>%
      dplyr::mutate(
        direction = dplyr::coalesce(
          direction,
          "n.s."
        )
      )
  }

  # ==========================================================================
  # THIRD PANEL: LEADING-EDGE / RUNNING ENRICHMENT PLOT
  # ==========================================================================

  if (
    nrow(enrichment_df) > 0
  ) {

    # All genes belonging to the complete pathway.
    pathway_hits <- enrichment_df %>%
      dplyr::filter(
        is_pathway_gene
      )

    # Only fgsea leading-edge genes.
    leading_hits <- enrichment_df %>%
      dplyr::filter(
        is_leading_edge
      )

    p_leading <- ggplot(
      enrichment_df,
      aes(
        x = rank,
        y = running_es
      )
    ) +

      # Zero line.
      geom_hline(
        yintercept = 0,
        color = "gray50",
        linewidth = 0.4
      ) +

      # Running enrichment curve.
      geom_line(
        color = "black",
        linewidth = 0.65
      ) +

      # All genes in the COMPLETE pathway.
      geom_rug(
        data = pathway_hits,
        sides = "b",
        color = "gray75",
        linewidth = 0.35,
        length = grid::unit(
          0.035,
          "npc"
        )
      ) +

      # Leading-edge genes highlighted according to their DE direction.
      geom_rug(
        data = leading_hits,
        aes(
          color = direction
        ),
        sides = "b",
        linewidth = 1.1,
        length = grid::unit(
          0.075,
          "npc"
        )
      ) +

      facet_grid(
        prettyname ~ .,
        scales = "free_y"
      ) +

      scale_color_manual(
        values = color_map,
        breaks = c(
          group1,
          group2,
          "n.s."
        ),
        drop = FALSE,
        name = NULL
      ) +

      theme_minimal(
        base_size = text_size
      ) +

      theme(

        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 0.4
        ),

        panel.grid.major.x = element_blank(),

        panel.grid.minor = element_blank(),

        panel.grid.major.y = element_line(
          color = "gray92",
          linewidth = 0.3
        ),

        strip.text.y = element_blank(),

        strip.background = element_blank(),

        axis.title.y = element_blank(),

        axis.text.y = element_blank(),

        axis.ticks.y = element_blank(),

        axis.ticks.length.x = unit(
          0.15,
          "cm"
        ),

        # Move the x-axis labels UP without changing the panel geometry.
        axis.text.x = element_text(
          vjust = 2
        ),

        axis.title.x = element_text(
          margin = margin(
            t = -24
          )
        ),

        legend.position = "right",

        legend.box = "vertical",

        legend.justification = "left",

        legend.text = element_text(
          size = text_size - 1
        ),

        legend.title = element_text(
          size = text_size - 1
        ),

        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = text_size + 1
        ),

        plot.caption = element_text(
          hjust = 0.5
        ),

        plot.margin = margin(
          0.5,
          0.5,
          0.1,
          0.2,
          "cm"
        )
      ) +

      labs(
        title = "Leading edge enrichment",
        caption = "Gray ticks = pathway genes; colored ticks = fgsea leading-edge genes.",
        x = "Rank in log2FC-sorted gene list",
        y = "Running enrichment score",
        color = "DE direction"
      )

  } else {

    p_leading <- ggplot() +

      annotate(
        "text",
        x = 0,
        y = 0,
        label = "No pathway genes found in ranked DE list",
        size = text_size / 3
      ) +

      theme_void(
        base_size = text_size
      ) +

      theme(

        plot.title = element_text(
          hjust = 0.5,
          face = "bold",
          size = text_size + 1
        ),

        plot.margin = margin(
          0.5,
          0.5,
          0.1,
          0.2,
          "cm"
        )
      ) +

      labs(
        title = "Leading edge enrichment"
      )
  }

  # ==========================================================================
  # COMBINE
  # ==========================================================================

  combo_title <- paste0(
    cell_type,
    ": ",
    gsub(
      "_",
      " ",
      comparison
    ),
    "\n"
  )

  combo <- p_lolli +
    patchwork::plot_spacer() +
    p_volc +
    p_leading +

    patchwork::plot_layout(
      widths = c(
        lollipop_width_ratio,
        0.1,
        volcano_width_ratio,
        3
      ),
      guides = "keep"
    ) +

    patchwork::plot_annotation(
      title = combo_title,
      theme = theme(
        plot.title = ggtext::element_markdown(
          hjust = 0.5,
          face = "bold",
          size = text_size + 4
        )
      )
    )

  # ==========================================================================
  # SAVE
  # ==========================================================================

  if (save) {

    if (
      identical(
        top_n_gene_labels,
        0
      ) ||
      nrow(le) == 0
    ) {

      max_genes_labeled <- 0

    } else {

      sig_le <- le %>%
        dplyr::filter(
          !!sym(padj_col) < gene_label_padj_thresh,
          abs(
            !!sym(log2fc_col)
          ) > gene_label_log2fc_thresh
        )

      genes_per_pathway <- if (
        nrow(sig_le) == 0
      ) {

        0

      } else {

        sig_le %>%
          dplyr::count(
            prettyname
          ) %>%
          dplyr::pull(n)
      }

      max_genes_labeled <- if (
        !is.null(top_n_gene_labels)
      ) {

        min(
          max(
            genes_per_pathway,
            0
          ),
          top_n_gene_labels
        )

      } else {

        max(
          genes_per_pathway,
          0
        )
      }
    }

    per_row_height <-
      0.55 +
      0.035 * max_genes_labeled

    if (is.null(height)) {

      height <- max(
        8,
        n_path *
          per_row_height +
          3
      )
    }

    if (is.null(width)) {

      width <- max(
        15,
        4.5 *
          (
            lollipop_width_ratio +
              volcano_width_ratio
          ) / 2 +
          4
      )
    }

    if (is.null(filename)) {

      out_dir <- file.path(
        fgsea_output_prefix,
        comparison,
        cell_type
      )

      dir.create(
        out_dir,
        recursive = TRUE,
        showWarnings = FALSE
      )

      filename <- file.path(
        out_dir,
        sprintf(
          "%s__%s__%s__lollipop_volcano_combo",
          comparison,
          cell_type,
          pathway_name
        )
      )
    }

    if (
      exists(
        "plot_pdf_and_png",
        mode = "function"
      )
    ) {

      plot_pdf_and_png(
        plot = combo,
        filename = filename,
        h = height,
        w = width,
        res = res
      )

    } else {

      grDevices::pdf(
        paste0(
          filename,
          ".pdf"
        ),
        height = height,
        width = width
      )

      print(combo)

      grDevices::dev.off()

      grDevices::png(
        paste0(
          filename,
          ".png"
        ),
        height = height,
        width = width,
        res = res,
        units = "in"
      )

      print(combo)

      grDevices::dev.off()
    }

    message(
      sprintf(
        "Saved combo plot to %s.pdf and %s.png",
        filename,
        filename
      )
    )
  }

  combo
}

# =============================================================================
# Example / batch usage:
#
#   source("plot_pathway_volcano_combo.R")
#
#   PlotPathwayVolcanoCombo(comparison = "CH22_vs_Control", cell_type = "Naive B cell")
#
#   # batch over everything already on disk (reuses list_fgsea_results() if
#   # the pipeline script is sourced; otherwise build the same two-column
#   # data frame yourself from your output folders):
#   combos <- list_fgsea_results()
#   purrr::pwalk(combos, function(comparison, cell_type) {
#     PlotPathwayVolcanoCombo(comparison = comparison, cell_type = cell_type,
#                              top_n_pathways = 8, save = TRUE)
#   })
# =============================================================================
# PlotPathwayVolcanoCombo(comparison = "", cell_type = "Naive B cells", top_n_pathways = 10)
# PlotPathwayVolcanoCombo(comparison = "", cell_type = "Exhausted B cells", top_n_pathways = 10)

combos <- list_fgsea_results()
purrr::pwalk(combos, function(comparison, cell_type) {
  PlotPathwayVolcanoCombo(
    comparison = comparison,
    cell_type = cell_type,
    top_n_pathways = 10,
    save = TRUE
  )
})



























# # =============================================================================
# # plot_pathway_volcano_combo.R
# #
# # Standalone add-on for the DE + fgsea pipeline. Does NOT modify or depend on
# # the pipeline script being sourced -- it only reads the files that
# # RunPairwiseDE() / LoadAndPlotVolcano() and RunFgseaDE() / LoadAndPlotFgsea()
# # already write to disk:
# #
# #   {de_output_prefix}/{comparison}/{cell_type}/{comparison}__{cell_type}__results_raw.tsv
# #   {fgsea_output_prefix}/{comparison}/{cell_type}/{comparison}__{cell_type}__{pathway_name}__fgsea_results.tsv
# #
# # It builds one combo figure:
# #   - LEFT:  lollipop plot, one facet row per pathway (NES, colored by padj,
# #            sized by gene-set size) -- same visual language as .make_lollipop()
# #   - RIGHT: volcano plot, same facet rows, background genes colored by
# #            up/down/n.s. as in gg_volcano(), with that pathway's leading-edge
# #            genes outlined in black on top of the background
# #
# # Usage (after your pipeline has been run at least once, so the result files
# # exist on disk):
# #
# #   source("plot_pathway_volcano_combo.R")
# #
# #   PlotPathwayVolcanoCombo(
# #     comparison = "CH22_vs_Control",
# #     cell_type  = "Naive B cell"
# #   )
# #
# #   # By default EVERY leading-edge gene is labeled on the volcano side, which
# #   # makes this a large figure -- if you're printing it (rather than saving)
# #   # size your graphics device accordingly, e.g.:
# #   #   dev.new(width = 14, height = 12)   # or quartz()/x11() with the same args
# #   #   print(PlotPathwayVolcanoCombo(comparison = "CH22_vs_Control", cell_type = "Naive B cell"))
# #
# #   # save to disk (PDF + PNG) -- height/width are auto-computed from the
# #   # number of pathways AND how many leading-edge genes need labeling, but
# #   # can be overridden with height=/width=:
# #   PlotPathwayVolcanoCombo(
# #     comparison = "CH22_vs_Control",
# #     cell_type  = "Naive B cell",
# #     save = TRUE
# #   )
# #
# #   # cap dense pathways to their 5 most extreme leading-edge genes instead of
# #   # labeling all of them, and cap to top 8 pathways per direction:
# #   PlotPathwayVolcanoCombo(
# #     comparison = "CH22_vs_Control",
# #     cell_type  = "Naive B cell",
# #     top_n_pathways    = 8,
# #     top_n_gene_labels = 5,
# #     save = TRUE
# #   )
# #
# # All *_prefix / column-name / threshold arguments default to CFG$... if a
# # CFG list happens to be in your environment (from the pipeline script), but
# # nothing here requires CFG or the pipeline functions to exist -- pass the
# # arguments explicitly and this runs in a fresh R session.
# # =============================================================================

# suppressPackageStartupMessages({
#   library(dplyr)
#   library(ggplot2)
#   library(patchwork)
#   library(purrr)
#   library(readr)
#   library(ggtext)
#   library(ggrepel)
# })

# #' Combine a per-pathway lollipop plot with a per-pathway volcano plot
# #'
# #' Reads the DE results table and the fgsea results table already written to
# #' disk by the pipeline for one comparison / cell type, and draws them as a
# #' single combo figure: pathways as lollipops on the left, one facet row
# #' each, and the same rows repeated on the right as volcano plots with that
# #' pathway's leading-edge genes outlined.
# #'
# #' @param comparison Character. e.g. "CH22_vs_Control", matching the
# #'   `{group1}_vs_{group2}` folder/file naming used by the pipeline.
# #' @param cell_type Character. Cell type label used in the pipeline's output
# #'   folder/file names.
# #' @param de_output_prefix,fgsea_output_prefix,pathway_name Locate the input
# #'   files; default to `CFG$de_output_prefix` / `CFG$fgsea_output_prefix` /
# #'   `CFG$pathway_name` if `CFG` exists in your environment.
# #' @param log2fc_col,padj_col,label_col Column names in the DE results table.
# #' @param fc_thresh log2FC threshold used for the dashed vertical lines and
# #'   up/down coloring on the volcano panel (does not refilter genes).
# #' @param padj_thresh Optional additional padj filter applied to the
# #'   (already-significant) fgsea results before plotting. NULL = no extra
# #'   filter.
# #' @param top_n_pathways Integer or NULL. Keep at most this many pathways per
# #'   NES direction (positive/negative), as in `.make_lollipop()`. NULL keeps
# #'   every pathway in the file -- can get tall.
# #' @param top_n_gene_labels Integer or NULL. Number of leading-edge genes to
# #'   label (by |log2FC|, among those passing the significance thresholds
# #'   below) per pathway panel on the volcano side. Default NULL labels every
# #'   significant leading-edge gene in that pathway; pass an integer to cap
# #'   dense pathways.
# #' @param gene_label_padj_thresh Only leading-edge genes with `padj_col` below
# #'   this are labeled. Default 0.05.
# #' @param gene_label_log2fc_thresh Only leading-edge genes with
# #'   `abs(log2fc_col)` above this are labeled. Default NULL reuses
# #'   `fc_thresh` (the same cutoff drawn as the dashed vertical lines).
# #' @param gene_label_size Font size (in `geom_text_repel()` "mm" units, i.e.
# #'   ggplot2 `size` units) for the leading-edge gene labels.
# #' @param text_size,pathway_label_wrap Cosmetic controls for strip text.
# #' @param lollipop_width_ratio,volcano_width_ratio Relative panel widths
# #'   passed to `patchwork::plot_layout(widths = ...)`.
# #' @param save,filename,height,width,res As in the pipeline's other
# #'   `LoadAndPlot*()` helpers: if `save = TRUE` and `filename` is NULL, an
# #'   output path is generated under `fgsea_output_prefix`.
# #'
# #' @return The combined patchwork/ggplot object.
# #' @export
# PlotPathwayVolcanoCombo <- function(
#     comparison,
#     cell_type,
#     de_output_prefix     = if (exists("CFG")) CFG$de_output_prefix else stop("Supply 'de_output_prefix'."),
#     fgsea_output_prefix  = if (exists("CFG")) CFG$fgsea_output_prefix else stop("Supply 'fgsea_output_prefix'."),
#     pathway_name         = if (exists("CFG")) CFG$pathway_name else stop("Supply 'pathway_name'."),
#     log2fc_col           = if (exists("CFG")) CFG$log2fc_col else "avg_log2FC",
#     padj_col             = if (exists("CFG")) CFG$padj_col else "p_val_adj",
#     label_col            = if (exists("CFG")) CFG$label_col else "gene",
#     fc_thresh            = if (exists("CFG")) CFG$filter_log2fc else 0.25,
#     padj_thresh          = NULL,
#     top_n_pathways       = if (exists("CFG")) CFG$fgsea_top_n else 10,
#     top_n_gene_labels    = NULL,   # NULL = label every significant leading-edge gene; integer = cap per pathway (by |log2FC|)
#     gene_label_padj_thresh   = 0.05,     # only label leading-edge genes with padj < this
#     gene_label_log2fc_thresh = NULL,     # only label leading-edge genes with |log2FC| > this; NULL reuses fc_thresh
#     gene_label_size      = 3,
#     text_size            = 12,
#     pathway_label_wrap   = 10,
#     lollipop_width_ratio = 1,
#     volcano_width_ratio  = 5,
#     save                 = TRUE,
#     filename             = NULL,
#     height               = NULL,
#     width                = NULL,
#     res                  = if (exists("CFG")) CFG$fgsea_res else 600
# ) {

#   stopifnot(is.character(comparison), length(comparison) == 1)
#   stopifnot(is.character(cell_type),  length(cell_type)  == 1)

#   # ---- locate + read input files -------------------------------------------
#   de_file <- file.path(
#     de_output_prefix, comparison, cell_type,
#     sprintf("%s__%s__results_raw.tsv", comparison, cell_type)
#   )
#   fgsea_file <- file.path(
#     fgsea_output_prefix, comparison, cell_type,
#     sprintf("%s__%s__%s__fgsea_results.tsv", comparison, cell_type, pathway_name)
#   )

#   if (!file.exists(de_file))    stop("DE results file not found: ", de_file)
#   if (!file.exists(fgsea_file)) stop("fgsea results file not found: ", fgsea_file)

#   de_res    <- readr::read_tsv(de_file, show_col_types = FALSE)
#   fgsea_res <- readr::read_tsv(fgsea_file, show_col_types = FALSE)

#   for (col in c(log2fc_col, padj_col, label_col)) {
#     if (!col %in% colnames(de_res)) {
#       stop(sprintf("Column '%s' not found in DE results file: %s", col, de_file))
#     }
#   }
#   required_fgsea_cols <- c("pathway", "NES", "padj", "size", "leadingEdge")
#   missing_fg <- setdiff(required_fgsea_cols, colnames(fgsea_res))
#   if (length(missing_fg) > 0) {
#     stop(sprintf("fgsea results file is missing column(s): %s", paste(missing_fg, collapse = ", ")))
#   }
#   if (nrow(fgsea_res) == 0) stop("fgsea results file has no rows: ", fgsea_file)

#   # RunFgseaDE() writes without 'prettyname' (it's dropped before fwrite) --
#   # rebuild it the same way .make_lollipop()/LoadAndPlotFgsea() expect it.
#   if (!"prettyname" %in% colnames(fgsea_res)) {
#     if ("shortname" %in% colnames(fgsea_res)) {
#       fgsea_res$prettyname <- gsub("_", " ", fgsea_res$shortname)
#     } else {
#       fgsea_res$prettyname <- gsub("_", " ", fgsea_res$pathway)
#     }
#   }

#   # group1/group2 (higher/lower level) for coloring + title, same fallback
#   # logic as LoadAndPlotVolcano()/LoadAndPlotFgsea().
#   if (all(c("group1", "group2") %in% colnames(fgsea_res))) {
#     group1 <- unique(fgsea_res$group1)[1]
#     group2 <- unique(fgsea_res$group2)[1]
#   } else if (all(c("group1", "group2") %in% colnames(de_res))) {
#     group1 <- unique(de_res$group1)[1]
#     group2 <- unique(de_res$group2)[1]
#   } else {
#     parts  <- strsplit(comparison, "_vs_")[[1]]
#     group1 <- parts[1]
#     group2 <- parts[2]
#   }

#   # leadingEdge is a list-column in fgsea, but RunFgseaDE() wrote it via
#   # data.table::fwrite(sep2 = c("", " ", "")) -> one space-separated string
#   # per cell with no brackets/quotes. Parse it back into a list of vectors.
#   fgsea_res$leadingEdge <- lapply(fgsea_res$leadingEdge, function(x) {
#     x <- unlist(x, use.names = FALSE)
#     x <- as.character(x)
#     x <- x[!is.na(x) & nzchar(trimws(x))]
#     if (length(x) == 0) return(character(0))
#     unlist(strsplit(trimws(x), "\\s+"), use.names = FALSE)
#   })

#   # ---- filter / select pathways ---------------------------------------------
#   if (!is.null(padj_thresh)) {
#     fgsea_res <- fgsea_res %>% dplyr::filter(padj < padj_thresh)
#     if (nrow(fgsea_res) == 0) stop(sprintf("No pathways remain after padj < %.3g.", padj_thresh))
#   }

#   if (!is.null(top_n_pathways)) {
#     fgsea_res <- dplyr::bind_rows(
#       fgsea_res %>% dplyr::filter(NES > 0) %>% dplyr::slice_max(order_by = NES, n = top_n_pathways),
#       fgsea_res %>% dplyr::filter(NES < 0) %>% dplyr::slice_min(order_by = NES, n = top_n_pathways)
#     )
#   }
#   if (nrow(fgsea_res) == 0) stop("No pathways available to plot after filtering.")

#   # order facets by NES, highest at top; shared by both panels
#   fgsea_res <- fgsea_res %>% dplyr::arrange(dplyr::desc(NES))
#   pathway_levels <- fgsea_res$prettyname
#   fgsea_res <- fgsea_res %>%
#     dplyr::mutate(prettyname = factor(prettyname, levels = pathway_levels))

#   n_path <- nrow(fgsea_res)
#   padj_cap <- max(0.05, max(fgsea_res$padj, na.rm = TRUE))

#   lolli_title <- paste0(
#     "Signficant pathways", "  \n",
#     "Gene set collection: ", pathway_name
#   )

#   size_breaks <- scales::breaks_pretty(n = 3)(fgsea_res$size)
#   size_breaks <- unique(round(size_breaks))
#   size_breaks <- size_breaks[size_breaks > 0]

#   # ---- LEFT panel: lollipop, one facet row per pathway -----------------------
#   p_lolli <- ggplot(fgsea_res, aes(x = 0, y = NES)) +
#     geom_segment(aes(x = 0, xend = 0, y = 0, yend = NES, color = padj), linewidth = 1) +
#     geom_point(aes(color = padj, size = size)) +
#     geom_hline(yintercept = 0, color = "black") +
#     coord_flip() +
#     # facet_grid(prettyname ~ ., switch = "y") +
#     facet_grid(
#       prettyname ~ .,
#       switch = "y",
#       labeller = labeller(prettyname = label_wrap_gen(width = pathway_label_wrap))
#     ) +
#     scale_color_viridis_c(limits = c(0, padj_cap), direction = -1,
#                            option = "viridis", end = 0.9, begin = 0.25) +
#     scale_x_continuous(breaks = NULL, expand = expansion(mult = 0.6)) +
#     scale_size_continuous(range = c(2, 6), breaks = size_breaks) +
#     theme_light(base_size = text_size) +
#     theme(
#       plot.title = element_text(hjust = 0.7, face = "bold", size = text_size + 1),
#       plot.title.position = "plot",
#       panel.border      = element_rect(colour = "black"),
#       axis.ticks.x       = element_line(color = "black"),
#       axis.ticks.y       = element_blank(),
#       axis.title.y       = element_blank(),
#       axis.text.y        = element_blank(),
#       strip.background   = element_rect(fill = "grey90", color = "black"),
#       strip.text.y.left  = element_text(colour = "black", face = "bold",
#                                          size = text_size + 1, angle = 0, hjust = 1),
#       strip.placement     = "outside",
#       legend.key.height   = unit(0.5, "cm"),
#       legend.location       = "plot",
#       legend.position     = "left",
#       legend.justification = "left",
#       legend.box.just      = "left",
#       legend.box          = "vertical",
#       legend.title        = element_text(size = text_size - 1),
#       legend.text         = element_text(size = text_size - 1),
#       plot.margin         = margin(0.5, 0.2, 0.5, 1, "cm")
#     ) +
#     labs(
#       title = lolli_title,
#       y = "Normalized enrichment score\n(NES)",
#       color = "Adjusted\np-value",
#       size = "Genes in\npathway"
#     ) +
#     guides(
#       color = guide_colorbar(order = 1, direction = "vertical"),
#       size = guide_legend(order = 2, direction = "vertical")
#     )

#   # ---- RIGHT panel: volcano, same facet rows, leading-edge genes outlined ----
#   volcano_df <- purrr::map_dfr(seq_len(n_path), function(i) {
#     de_res %>%
#       dplyr::mutate(
#         prettyname = fgsea_res$prettyname[i],
#         is_leading = .data[[label_col]] %in% unlist(fgsea_res$leadingEdge[[i]], use.names = FALSE)
#       )
#   })

#   volcano_df <- volcano_df %>%
#     dplyr::mutate(direction = dplyr::case_when(
#       !!sym(log2fc_col) > fc_thresh  & !!sym(padj_col) < 0.05 ~ group1,
#       !!sym(log2fc_col) < -fc_thresh & !!sym(padj_col) < 0.05 ~ group2,
#       TRUE ~ "n.s."
#     ))

#   max_fc <- max(abs(volcano_df[[log2fc_col]]), na.rm = TRUE)
#   max_fc <- ceiling(max_fc); if (max_fc %% 2 != 0) max_fc <- max_fc + 1
#   if (max_fc == 0) max_fc <- 2
#   xlims <- c(-max_fc, max_fc)

#   color_map <- setNames(c("#FC8D62", "#56B4E9", "gray80"), c(group1, group2, "n.s."))

#   bg <- volcano_df %>% dplyr::filter(!is_leading)
#   le <- volcano_df %>% dplyr::filter(is_leading)

#   g1_nchar <- length(group1)
#   g2_nchar <- length(group2)

  

#   volc_title <- paste0(
#     "Differential gene expression", "  \n",
#     "<span style='color:#308fc6;'>Enriched in ", group2, "</span>",
#     "<span style='color:#ffffff;'>-------------------------------</span>",
#     "<span style='color:#e16a3b;'>Enriched in ", group1, "</span>"
#   )

#   volc_caption <- paste0(
#     "Leading edge genes from pathway are outlined with black circle."
#   )

#   p_volc <- ggplot(volcano_df, aes(x = !!sym(log2fc_col), y = -log10(!!sym(padj_col)))) +
#     geom_point(data = bg, aes(color = direction), size = 0.8, alpha = 0.5) +
#     geom_point(data = le, aes(fill = direction), shape = 21, color = "black",
#                size = 2, stroke = 0.4) +
#     geom_hline(yintercept = -log10(0.05), lty = 2, color = "gray50") +
#     geom_vline(xintercept = c(-fc_thresh, fc_thresh), lty = 2, color = "gray50") +
#     facet_grid(prettyname ~ .) +
#     scale_color_manual(values = color_map, guide = "none") +
#     scale_fill_manual(values = color_map, guide = "none") +
#     coord_cartesian(xlim = xlims, clip = "on") +
#     theme_minimal(base_size = text_size) +
#     theme(
#       plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = text_size + 1),
#       plot.caption      = element_text(hjust = 0.5),
#       panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.4),
#       strip.text.y       = element_blank(),
#       strip.background   = element_blank(),
#       axis.ticks.length.x = element_blank(),
#       axis.text.x         = element_text(margin = margin(t = -20)),
#       axis.title.x        = element_text(margin = margin(t = -20)),
#       plot.margin         = margin(0.5, 1, 0.1, 0.2, "cm")
#     ) +
#     labs(
#       title = volc_title,
#       caption = volc_caption,
#       x = bquote(~log[2] ~ "Fold Change"),
#       y = bquote(~-log[10] ~ "(adjusted p-value)")
#     )

#   gene_label_log2fc_thresh <- if (is.null(gene_label_log2fc_thresh)) fc_thresh else gene_label_log2fc_thresh

#   if (nrow(le) > 0 && !identical(top_n_gene_labels, 0)) {

#     label_df <- le %>%
#       dplyr::filter(
#         !!sym(padj_col) < gene_label_padj_thresh,
#         abs(!!sym(log2fc_col)) > gene_label_log2fc_thresh
#       )

#     if (!is.null(top_n_gene_labels) && nrow(label_df) > 0) {
#       label_df <- label_df %>%
#         dplyr::group_by(prettyname) %>%
#         dplyr::slice_max(order_by = abs(!!sym(log2fc_col)), n = top_n_gene_labels) %>%
#         dplyr::ungroup()
#     }

#     if (nrow(label_df) == 0) {
#       message(sprintf(
#         "No leading-edge genes pass padj < %.3g & |log2FC| > %.3g -- no gene labels drawn.",
#         gene_label_padj_thresh, gene_label_log2fc_thresh
#       ))
#     } else {

#       max_per_panel <- label_df %>% dplyr::count(prettyname) %>% dplyr::pull(n) %>% max()
#       if (max_per_panel > 40) {
#         message(sprintf(
#           paste0("Note: up to %d significant leading-edge genes are being labeled in a single facet. ",
#                  "Consider setting top_n_gene_labels to a smaller number if labels overlap too much."),
#           max_per_panel
#         ))
#       }

#       p_volc <- p_volc + ggrepel::geom_text_repel(
#         data = label_df,
#         aes(label = !!sym(label_col)),
#         size = gene_label_size + 1.5,
#         max.overlaps = Inf,
#         min.segment.length = 0.1,
#         segment.size = 0.25,
#         segment.alpha = 0.6,
#         box.padding = 0.25,
#         point.padding = 0.1,
#         force = 1,
#         seed = 42
#       )
#     }
#   }

#   # ---- combine -----------------------------------------------------------------
#   combo_title <- paste0(
#     cell_type, ": ", gsub("_", " ", comparison), "\n"
#   )

#   # combo <- p_lolli + patchwork::plot_spacer() + p_volc +
#   #   patchwork::plot_layout(widths = c(lollipop_width_ratio, 0.15, volcano_width_ratio)) +
#   #   patchwork::plot_annotation(title = combo_title) &
#   #   theme(plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = text_size + 2))

#   combo <- p_lolli + patchwork::plot_spacer() + p_volc +
#     patchwork::plot_layout(widths = c(lollipop_width_ratio, 0.1, volcano_width_ratio)) +
#     patchwork::plot_annotation(
#       title = combo_title,
#       theme = theme(plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = text_size + 4))
#     )

#   if (save) {

#     # Row height scales with how many *labeled* (significant leading-edge)
#     # genes need to fit in the busiest facet -- labels are clipped to their
#     # own panel, so a crowded panel needs more vertical room, not just more
#     # rows.
#     if (identical(top_n_gene_labels, 0) || nrow(le) == 0) {
#       max_genes_labeled <- 0
#     } else {
#       sig_le <- le %>%
#         dplyr::filter(
#           !!sym(padj_col) < gene_label_padj_thresh,
#           abs(!!sym(log2fc_col)) > gene_label_log2fc_thresh
#         )
#       genes_per_pathway <- if (nrow(sig_le) == 0) {
#         0
#       } else {
#         sig_le %>% dplyr::count(prettyname) %>% dplyr::pull(n)
#       }
#       max_genes_labeled <- if (!is.null(top_n_gene_labels)) {
#         min(max(genes_per_pathway, 0), top_n_gene_labels)
#       } else {
#         max(genes_per_pathway, 0)
#       }
#     }
#     per_row_height <- 0.55 + 0.035 * max_genes_labeled

#     if (is.null(height)) height <- max(8, n_path * per_row_height + 3)
#     if (is.null(width))  width  <- max(12, 4.5 * (lollipop_width_ratio + volcano_width_ratio) / 2)

#     if (is.null(filename)) {
#       out_dir <- file.path(fgsea_output_prefix, comparison, cell_type)
#       dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
#       filename <- file.path(
#         out_dir,
#         sprintf("%s__%s__%s__lollipop_volcano_combo", comparison, cell_type, pathway_name)
#       )
#     }

#     # Reuse plot_pdf_and_png() if the pipeline script happens to be sourced
#     # in this session; otherwise fall back to plain pdf()/png() so this
#     # function works standalone.
#     if (exists("plot_pdf_and_png", mode = "function")) {
#       plot_pdf_and_png(plot = combo, filename = filename, h = height, w = width, res = res)
#     } else {
#       grDevices::pdf(paste0(filename, ".pdf"), height = height, width = width)
#       print(combo)
#       grDevices::dev.off()

#       grDevices::png(paste0(filename, ".png"), height = height, width = width, res = res, units = "in")
#       print(combo)
#       grDevices::dev.off()
#     }

#     message(sprintf("Saved combo plot to %s.pdf and %s.png", filename, filename))
#   }

#   combo

# }





































































































# # =============================================================================
# # plot_pathway_volcano_combo.R
# #
# # Standalone add-on for the DE + fgsea pipeline. Does NOT modify or depend on
# # the pipeline script being sourced -- it only reads the files that
# # RunPairwiseDE() / LoadAndPlotVolcano() and RunFgseaDE() / LoadAndPlotFgsea()
# # already write to disk:
# #
# #   {de_output_prefix}/{comparison}/{cell_type}/{comparison}__{cell_type}__results_raw.tsv
# #   {fgsea_output_prefix}/{comparison}/{cell_type}/{comparison}__{cell_type}__{pathway_name}__fgsea_results.tsv
# #
# # It builds one combo figure:
# #   - LEFT:  lollipop plot, one facet row per pathway (NES, colored by padj,
# #            sized by gene-set size) -- same visual language as .make_lollipop()
# #   - RIGHT: volcano plot, same facet rows, background genes colored by
# #            up/down/n.s. as in gg_volcano(), with that pathway's leading-edge
# #            genes outlined in black on top of the background
# #
# # Usage (after your pipeline has been run at least once, so the result files
# # exist on disk):
# #
# #   source("plot_pathway_volcano_combo.R")
# #
# #   PlotPathwayVolcanoCombo(
# #     comparison = "CH22_vs_Control",
# #     cell_type  = "Naive B cell"
# #   )
# #
# #   # By default EVERY leading-edge gene is labeled on the volcano side, which
# #   # makes this a large figure -- if you're printing it (rather than saving)
# #   # size your graphics device accordingly, e.g.:
# #   #   dev.new(width = 14, height = 12)   # or quartz()/x11() with the same args
# #   #   print(PlotPathwayVolcanoCombo(comparison = "CH22_vs_Control", cell_type = "Naive B cell"))
# #
# #   # save to disk (PDF + PNG) -- height/width are auto-computed from the
# #   # number of pathways AND how many leading-edge genes need labeling, but
# #   # can be overridden with height=/width=:
# #   PlotPathwayVolcanoCombo(
# #     comparison = "CH22_vs_Control",
# #     cell_type  = "Naive B cell",
# #     save = TRUE
# #   )
# #
# #   # cap dense pathways to their 5 most extreme leading-edge genes instead of
# #   # labeling all of them, and cap to top 8 pathways per direction:
# #   PlotPathwayVolcanoCombo(
# #     comparison = "CH22_vs_Control",
# #     cell_type  = "Naive B cell",
# #     top_n_pathways    = 8,
# #     top_n_gene_labels = 5,
# #     save = TRUE
# #   )
# #
# # All *_prefix / column-name / threshold arguments default to CFG$... if a
# # CFG list happens to be in your environment (from the pipeline script), but
# # nothing here requires CFG or the pipeline functions to exist -- pass the
# # arguments explicitly and this runs in a fresh R session.
# # =============================================================================

# suppressPackageStartupMessages({
#   library(dplyr)
#   library(ggplot2)
#   library(patchwork)
#   library(purrr)
#   library(readr)
#   library(ggtext)
#   library(ggrepel)
# })

# #' Combine a per-pathway lollipop plot with a per-pathway volcano plot
# #'
# #' Reads the DE results table and the fgsea results table already written to
# #' disk by the pipeline for one comparison / cell type, and draws them as a
# #' single combo figure: pathways as lollipops on the left, one facet row
# #' each, and the same rows repeated on the right as volcano plots with that
# #' pathway's leading-edge genes outlined.
# #'
# #' @param comparison Character. e.g. "CH22_vs_Control", matching the
# #'   `{group1}_vs_{group2}` folder/file naming used by the pipeline.
# #' @param cell_type Character. Cell type label used in the pipeline's output
# #'   folder/file names.
# #' @param de_output_prefix,fgsea_output_prefix,pathway_name Locate the input
# #'   files; default to `CFG$de_output_prefix` / `CFG$fgsea_output_prefix` /
# #'   `CFG$pathway_name` if `CFG` exists in your environment.
# #' @param log2fc_col,padj_col,label_col Column names in the DE results table.
# #' @param fc_thresh log2FC threshold used for the dashed vertical lines and
# #'   up/down coloring on the volcano panel (does not refilter genes).
# #' @param padj_thresh Optional additional padj filter applied to the
# #'   (already-significant) fgsea results before plotting. NULL = no extra
# #'   filter.
# #' @param top_n_pathways Integer or NULL. Keep at most this many pathways per
# #'   NES direction (positive/negative), as in `.make_lollipop()`. NULL keeps
# #'   every pathway in the file -- can get tall.
# #' @param top_n_gene_labels Integer or NULL. Number of leading-edge genes to
# #'   label (by |log2FC|, among those passing the significance thresholds
# #'   below) per pathway panel on the volcano side. Default NULL labels every
# #'   significant leading-edge gene in that pathway; pass an integer to cap
# #'   dense pathways.
# #' @param gene_label_padj_thresh Only leading-edge genes with `padj_col` below
# #'   this are labeled. Default 0.05.
# #' @param gene_label_log2fc_thresh Only leading-edge genes with
# #'   `abs(log2fc_col)` above this are labeled. Default NULL reuses
# #'   `fc_thresh` (the same cutoff drawn as the dashed vertical lines).
# #' @param gene_label_size Font size (in `geom_text_repel()` "mm" units, i.e.
# #'   ggplot2 `size` units) for the leading-edge gene labels.
# #' @param text_size,pathway_label_wrap Cosmetic controls for strip text.
# #' @param lollipop_width_ratio,volcano_width_ratio Relative panel widths
# #'   passed to `patchwork::plot_layout(widths = ...)`.
# #' @param save,filename,height,width,res As in the pipeline's other
# #'   `LoadAndPlot*()` helpers: if `save = TRUE` and `filename` is NULL, an
# #'   output path is generated under `fgsea_output_prefix`.
# #'
# #' @return The combined patchwork/ggplot object.
# #' @export
# PlotPathwayVolcanoCombo <- function(
#     comparison,
#     cell_type,
#     de_output_prefix     = if (exists("CFG")) CFG$de_output_prefix else stop("Supply 'de_output_prefix'."),
#     fgsea_output_prefix  = if (exists("CFG")) CFG$fgsea_output_prefix else stop("Supply 'fgsea_output_prefix'."),
#     pathway_name         = if (exists("CFG")) CFG$pathway_name else stop("Supply 'pathway_name'."),
#     log2fc_col           = if (exists("CFG")) CFG$log2fc_col else "avg_log2FC",
#     padj_col             = if (exists("CFG")) CFG$padj_col else "p_val_adj",
#     label_col            = if (exists("CFG")) CFG$label_col else "gene",
#     fc_thresh            = if (exists("CFG")) CFG$filter_log2fc else 0.25,
#     padj_thresh          = NULL,
#     top_n_pathways       = if (exists("CFG")) CFG$fgsea_top_n else 10,
#     top_n_gene_labels    = NULL,   # NULL = label every significant leading-edge gene; integer = cap per pathway (by |log2FC|)
#     gene_label_padj_thresh   = 0.05,     # only label leading-edge genes with padj < this
#     gene_label_log2fc_thresh = NULL,     # only label leading-edge genes with |log2FC| > this; NULL reuses fc_thresh
#     gene_label_size      = 3,
#     text_size            = 12,
#     pathway_label_wrap   = 10,
#     lollipop_width_ratio = 1,
#     volcano_width_ratio  = 5,
#     save                 = TRUE,
#     filename             = NULL,
#     height               = NULL,
#     width                = NULL,
#     res                  = if (exists("CFG")) CFG$fgsea_res else 600
# ) {

#   stopifnot(is.character(comparison), length(comparison) == 1)
#   stopifnot(is.character(cell_type),  length(cell_type)  == 1)

#   # ---- locate + read input files -------------------------------------------
#   de_file <- file.path(
#     de_output_prefix, comparison, cell_type,
#     sprintf("%s__%s__results_raw.tsv", comparison, cell_type)
#   )
#   fgsea_file <- file.path(
#     fgsea_output_prefix, comparison, cell_type,
#     sprintf("%s__%s__%s__fgsea_results.tsv", comparison, cell_type, pathway_name)
#   )

#   if (!file.exists(de_file))    stop("DE results file not found: ", de_file)
#   if (!file.exists(fgsea_file)) stop("fgsea results file not found: ", fgsea_file)

#   de_res    <- readr::read_tsv(de_file, show_col_types = FALSE)
#   fgsea_res <- readr::read_tsv(fgsea_file, show_col_types = FALSE)

#   for (col in c(log2fc_col, padj_col, label_col)) {
#     if (!col %in% colnames(de_res)) {
#       stop(sprintf("Column '%s' not found in DE results file: %s", col, de_file))
#     }
#   }
#   required_fgsea_cols <- c("pathway", "NES", "padj", "size", "leadingEdge")
#   missing_fg <- setdiff(required_fgsea_cols, colnames(fgsea_res))
#   if (length(missing_fg) > 0) {
#     stop(sprintf("fgsea results file is missing column(s): %s", paste(missing_fg, collapse = ", ")))
#   }
#   if (nrow(fgsea_res) == 0) stop("fgsea results file has no rows: ", fgsea_file)

#   # RunFgseaDE() writes without 'prettyname' (it's dropped before fwrite) --
#   # rebuild it the same way .make_lollipop()/LoadAndPlotFgsea() expect it.
#   if (!"prettyname" %in% colnames(fgsea_res)) {
#     if ("shortname" %in% colnames(fgsea_res)) {
#       fgsea_res$prettyname <- gsub("_", " ", fgsea_res$shortname)
#     } else {
#       fgsea_res$prettyname <- gsub("_", " ", fgsea_res$pathway)
#     }
#   }

#   # group1/group2 (higher/lower level) for coloring + title, same fallback
#   # logic as LoadAndPlotVolcano()/LoadAndPlotFgsea().
#   if (all(c("group1", "group2") %in% colnames(fgsea_res))) {
#     group1 <- unique(fgsea_res$group1)[1]
#     group2 <- unique(fgsea_res$group2)[1]
#   } else if (all(c("group1", "group2") %in% colnames(de_res))) {
#     group1 <- unique(de_res$group1)[1]
#     group2 <- unique(de_res$group2)[1]
#   } else {
#     parts  <- strsplit(comparison, "_vs_")[[1]]
#     group1 <- parts[1]
#     group2 <- parts[2]
#   }

#   # leadingEdge is a list-column in fgsea, but RunFgseaDE() wrote it via
#   # data.table::fwrite(sep2 = c("", " ", "")) -> one space-separated string
#   # per cell with no brackets/quotes. Parse it back into a list of vectors.
#   fgsea_res$leadingEdge <- lapply(fgsea_res$leadingEdge, function(x) {
#     x <- unlist(x, use.names = FALSE)
#     x <- as.character(x)
#     x <- x[!is.na(x) & nzchar(trimws(x))]
#     if (length(x) == 0) return(character(0))
#     unlist(strsplit(trimws(x), "\\s+"), use.names = FALSE)
#   })

#   # ---- filter / select pathways ---------------------------------------------
#   if (!is.null(padj_thresh)) {
#     fgsea_res <- fgsea_res %>% dplyr::filter(padj < padj_thresh)
#     if (nrow(fgsea_res) == 0) stop(sprintf("No pathways remain after padj < %.3g.", padj_thresh))
#   }

#   if (!is.null(top_n_pathways)) {
#     fgsea_res <- dplyr::bind_rows(
#       fgsea_res %>% dplyr::filter(NES > 0) %>% dplyr::slice_max(order_by = NES, n = top_n_pathways),
#       fgsea_res %>% dplyr::filter(NES < 0) %>% dplyr::slice_min(order_by = NES, n = top_n_pathways)
#     )
#   }
#   if (nrow(fgsea_res) == 0) stop("No pathways available to plot after filtering.")

#   # order facets by NES, highest at top; shared by both panels
#   fgsea_res <- fgsea_res %>% dplyr::arrange(dplyr::desc(NES))
#   pathway_levels <- fgsea_res$prettyname
#   fgsea_res <- fgsea_res %>%
#     dplyr::mutate(prettyname = factor(prettyname, levels = pathway_levels))

#   n_path <- nrow(fgsea_res)
#   padj_cap <- max(0.05, max(fgsea_res$padj, na.rm = TRUE))

#   lolli_title <- paste0(
#     "Signficant pathways", "  \n",
#     "Gene set collection: ", pathway_name
#   )

#   size_breaks <- scales::breaks_pretty(n = 3)(fgsea_res$size)
#   size_breaks <- unique(round(size_breaks))
#   size_breaks <- size_breaks[size_breaks > 0]

#   # ---- LEFT panel: lollipop, one facet row per pathway -----------------------
#   p_lolli <- ggplot(fgsea_res, aes(x = 0, y = NES)) +
#     geom_segment(aes(x = 0, xend = 0, y = 0, yend = NES, color = padj), linewidth = 1) +
#     geom_point(aes(color = padj, size = size)) +
#     geom_hline(yintercept = 0, color = "black") +
#     coord_flip() +
#     # facet_grid(prettyname ~ ., switch = "y") +
#     facet_grid(
#       prettyname ~ .,
#       switch = "y",
#       labeller = labeller(prettyname = label_wrap_gen(width = pathway_label_wrap))
#     ) +
#     scale_color_viridis_c(limits = c(0, padj_cap), direction = -1,
#                            option = "viridis", end = 0.9, begin = 0.25) +
#     scale_x_continuous(breaks = NULL, expand = expansion(mult = 0.6)) +
#     scale_size_continuous(range = c(2, 6), breaks = size_breaks) +
#     theme_light(base_size = text_size) +
#     theme(
#       # plot.title = element_text(hjust = 0.7, face = "bold", size = text_size + 1),
#       plot.title.position = "plot",
#       panel.border      = element_rect(colour = "black"),
#       axis.ticks.x       = element_line(color = "black"),
#       axis.ticks.y       = element_blank(),
#       axis.title.y       = element_blank(),
#       axis.text.y        = element_blank(),
#       strip.background   = element_rect(fill = "grey90", color = "black"),
#       strip.text.y.left  = element_text(colour = "black", face = "bold",
#                                          size = text_size + 1, angle = 0, hjust = 1),
#       strip.placement     = "outside",
#       legend.key.height   = unit(0.5, "cm"),
#       legend.location       = "plot",
#       legend.position     = "left",
#       legend.justification = "left",
#       legend.box.just      = "left",
#       legend.box          = "vertical",
#       legend.title        = element_text(size = text_size - 1),
#       legend.text         = element_text(size = text_size - 1),
#       plot.margin         = margin(0.5, 0.2, 0.5, 1, "cm")
#     ) +
#     labs(
#       # title = lolli_title,
#       y = "Normalized enrichment score\n(NES)",
#       color = "Adjusted\np-value",
#       size = "Genes in\npathway"
#     ) +
#     guides(
#       color = guide_colorbar(order = 1, direction = "vertical"),
#       size = guide_legend(order = 2, direction = "vertical")
#     )

#     lolli_title_strip <- ggplot() +
#       ggtext::geom_richtext(
#         aes(x = 0, y = 0, label = lolli_title),
#         hjust = 0.5, size = (text_size + 1) / .pt,
#         fill = NA, label.color = NA, fontface = "bold"
#       ) +
#       xlim(-1, 1) + ylim(-1, 1) +
#       theme_void()

#     lolli_spacer_strip <- patchwork::plot_spacer()

#     p_lolli <- lolli_title_strip / lolli_spacer_strip / p_lolli +
#       patchwork::plot_layout(heights = c(0.05, 0.06, 1))

#   # ---- RIGHT panel: volcano, same facet rows, leading-edge genes outlined ----
#   volcano_df <- purrr::map_dfr(seq_len(n_path), function(i) {
#     de_res %>%
#       dplyr::mutate(
#         prettyname = fgsea_res$prettyname[i],
#         is_leading = .data[[label_col]] %in% unlist(fgsea_res$leadingEdge[[i]], use.names = FALSE)
#       )
#   })

#   volcano_df <- volcano_df %>%
#     dplyr::mutate(direction = dplyr::case_when(
#       !!sym(log2fc_col) > fc_thresh  & !!sym(padj_col) < 0.05 ~ group1,
#       !!sym(log2fc_col) < -fc_thresh & !!sym(padj_col) < 0.05 ~ group2,
#       TRUE ~ "n.s."
#     ))

#   max_fc <- max(abs(volcano_df[[log2fc_col]]), na.rm = TRUE)
#   max_fc <- ceiling(max_fc); if (max_fc %% 2 != 0) max_fc <- max_fc + 1
#   if (max_fc == 0) max_fc <- 2
#   xlims <- c(-max_fc, max_fc)

#   color_map <- setNames(c("#FC8D62", "#56B4E9", "gray80"), c(group1, group2, "n.s."))

#   bg <- volcano_df %>% dplyr::filter(!is_leading)
#   le <- volcano_df %>% dplyr::filter(is_leading)

#   g1_nchar <- length(group1)
#   g2_nchar <- length(group2)

#   volc_title <- paste0(
#     "Differential gene expression" #, "  \n",
#     # "<span style='color:#308fc6;'>Enriched in ", group2, "</span> | ",
#     # "<span style='color:#e16a3b;'>Enriched in C", group1, "</span>"
#   )

#   volc_caption <- paste0(
#     "Leading edge genes from pathway are outlined with black circle."
#   )

#   p_volc <- ggplot(volcano_df, aes(x = !!sym(log2fc_col), y = -log10(!!sym(padj_col)))) +
#     geom_point(data = bg, aes(color = direction), size = 0.8, alpha = 0.5) +
#     geom_point(data = le, aes(fill = direction), shape = 21, color = "black",
#                size = 2, stroke = 0.4) +
#     geom_hline(yintercept = -log10(0.05), lty = 2, color = "gray50") +
#     geom_vline(xintercept = c(-fc_thresh, fc_thresh), lty = 2, color = "gray50") +
#     facet_grid(prettyname ~ .) +
#     scale_color_manual(values = color_map, guide = "none") +
#     scale_fill_manual(values = color_map, guide = "none") +
#     coord_cartesian(xlim = xlims, clip = "on") +
#     theme_minimal(base_size = text_size) +
#     theme(
#       # plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = text_size + 1),
#       plot.caption      = element_text(hjust = 0.5),
#       panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.4),
#       strip.text.y       = element_blank(),   # pathway names already shown on the left panel
#       strip.background   = element_blank(),
#       axis.ticks.length.x = unit(2, "pt"),
#       axis.text.x         = element_text(margin = margin(t = 0)),
#       axis.title.x        = element_text(margin = margin(t = 2)),
#       plot.margin         = margin(0.5, 1, 0.1, 0.2, "cm")
#     ) +
#     labs(
#       # title = volc_title,
#       caption = volc_caption,
#       x = bquote(~log[2] ~ "fold change"),
#       y = bquote(~-log[10] ~ "(adjusted p-value)")
#     )


#   direction_strip <- ggplot() +
#     ggtext::geom_richtext(
#       aes(x = xlims[1] * 0.5, y = 0,
#           label = paste0("<span style='color:#56B4E9;'>Enriched in ", group2, "</span>")),
#       hjust = 0.5, size = text_size / .pt, fill = NA, label.color = NA, fontface = "bold"
#     ) +
#     ggtext::geom_richtext(
#       aes(x = xlims[2] * 0.5, y = 0,
#           label = paste0("<span style='color:#FC8D62;'>Enriched in ", group1, "</span>")),
#       hjust = 0.5, size = text_size / .pt, fill = NA, label.color = NA, fontface = "bold"
#     ) +
#     coord_cartesian(xlim = xlims, clip = "off") +
#     ylim(-1, 1) +
#     theme_void()

#   volc_title_strip <- ggplot() +
#     ggtext::geom_richtext(
#       aes(x = 0, y = 0, label = "Differential gene expression"),
#       hjust = 0.5, size = (text_size + 1) / .pt,
#       fill = NA, label.color = NA, fontface = "bold"
#     ) +
#     xlim(-1, 1) + ylim(-1, 1) +
#     theme_void()

#   p_volc <- volc_title_strip / direction_strip / p_volc +
#     patchwork::plot_layout(heights = c(0.05, 0.06, 1))

#   gene_label_log2fc_thresh <- if (is.null(gene_label_log2fc_thresh)) fc_thresh else gene_label_log2fc_thresh

#   if (nrow(le) > 0 && !identical(top_n_gene_labels, 0)) {

#     label_df <- le %>%
#       dplyr::filter(
#         !!sym(padj_col) < gene_label_padj_thresh,
#         abs(!!sym(log2fc_col)) > gene_label_log2fc_thresh
#       )

#     if (!is.null(top_n_gene_labels) && nrow(label_df) > 0) {
#       label_df <- label_df %>%
#         dplyr::group_by(prettyname) %>%
#         dplyr::slice_max(order_by = abs(!!sym(log2fc_col)), n = top_n_gene_labels) %>%
#         dplyr::ungroup()
#     }

#     if (nrow(label_df) == 0) {
#       message(sprintf(
#         "No leading-edge genes pass padj < %.3g & |log2FC| > %.3g -- no gene labels drawn.",
#         gene_label_padj_thresh, gene_label_log2fc_thresh
#       ))
#     } else {

#       max_per_panel <- label_df %>% dplyr::count(prettyname) %>% dplyr::pull(n) %>% max()
#       if (max_per_panel > 40) {
#         message(sprintf(
#           paste0("Note: up to %d significant leading-edge genes are being labeled in a single facet. ",
#                  "Consider setting top_n_gene_labels to a smaller number if labels overlap too much."),
#           max_per_panel
#         ))
#       }

#       p_volc <- p_volc + ggrepel::geom_text_repel(
#         data = label_df,
#         aes(label = !!sym(label_col)),
#         size = gene_label_size + 1.5,
#         max.overlaps = Inf,
#         min.segment.length = 0.1,
#         segment.size = 0.25,
#         segment.alpha = 0.6,
#         box.padding = 0.25,
#         point.padding = 0.1,
#         force = 1,
#         seed = 42
#       )
#     }
#   }

#   # ---- combine -----------------------------------------------------------------
#   combo_title <- paste0(
#     cell_type, ": ", gsub("_", " ", comparison), "\n"
#   )

#   # combo <- p_lolli + patchwork::plot_spacer() + p_volc +
#   #   patchwork::plot_layout(widths = c(lollipop_width_ratio, 0.15, volcano_width_ratio)) +
#   #   patchwork::plot_annotation(title = combo_title) &
#   #   theme(plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = text_size + 2))

#   # combo <- p_lolli + patchwork::plot_spacer() + p_volc +
#   #   patchwork::plot_layout(widths = c(lollipop_width_ratio, 0.1, volcano_width_ratio)) +
#   #   patchwork::plot_annotation(
#   #     title = combo_title,
#   #     theme = theme(plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = text_size + 4))
#   #   )

#   combo <- patchwork::wrap_plots(
#     list(p_lolli, patchwork::plot_spacer(), p_volc),
#     ncol   = 3,
#     widths = c(lollipop_width_ratio, 0.1, volcano_width_ratio)
#   ) +
#     patchwork::plot_annotation(
#       title = combo_title,
#       theme = theme(plot.title = ggtext::element_markdown(hjust = 0.5, face = "bold", size = text_size + 4))
#     )

#   if (save) {

#     # Row height scales with how many *labeled* (significant leading-edge)
#     # genes need to fit in the busiest facet -- labels are clipped to their
#     # own panel, so a crowded panel needs more vertical room, not just more
#     # rows.
#     if (identical(top_n_gene_labels, 0) || nrow(le) == 0) {
#       max_genes_labeled <- 0
#     } else {
#       sig_le <- le %>%
#         dplyr::filter(
#           !!sym(padj_col) < gene_label_padj_thresh,
#           abs(!!sym(log2fc_col)) > gene_label_log2fc_thresh
#         )
#       genes_per_pathway <- if (nrow(sig_le) == 0) {
#         0
#       } else {
#         sig_le %>% dplyr::count(prettyname) %>% dplyr::pull(n)
#       }
#       max_genes_labeled <- if (!is.null(top_n_gene_labels)) {
#         min(max(genes_per_pathway, 0), top_n_gene_labels)
#       } else {
#         max(genes_per_pathway, 0)
#       }
#     }
#     per_row_height <- 0.55 + 0.035 * max_genes_labeled

#     if (is.null(height)) height <- max(8, n_path * per_row_height + 3)
#     if (is.null(width))  width  <- max(12, 4.5 * (lollipop_width_ratio + volcano_width_ratio) / 2)

#     if (is.null(filename)) {
#       out_dir <- file.path(fgsea_output_prefix, comparison, cell_type)
#       dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
#       filename <- file.path(
#         out_dir,
#         sprintf("%s__%s__%s__lollipop_volcano_combo", comparison, cell_type, pathway_name)
#       )
#     }

#     # Reuse plot_pdf_and_png() if the pipeline script happens to be sourced
#     # in this session; otherwise fall back to plain pdf()/png() so this
#     # function works standalone.
#     if (exists("plot_pdf_and_png", mode = "function")) {
#       plot_pdf_and_png(plot = combo, filename = filename, h = height, w = width, res = res)
#     } else {
#       grDevices::pdf(paste0(filename, ".pdf"), height = height, width = width)
#       print(combo)
#       grDevices::dev.off()

#       grDevices::png(paste0(filename, ".png"), height = height, width = width, res = res, units = "in")
#       print(combo)
#       grDevices::dev.off()
#     }

#     message(sprintf("Saved combo plot to %s.pdf and %s.png", filename, filename))
#   }

#   combo

# }

# # =============================================================================
# # Example / batch usage:
# #
# #   source("plot_pathway_volcano_combo.R")
# #
# #   PlotPathwayVolcanoCombo(comparison = "CH22_vs_Control", cell_type = "Naive B cell")
# #
# #   # batch over everything already on disk (reuses list_fgsea_results() if
# #   # the pipeline script is sourced; otherwise build the same two-column
# #   # data frame yourself from your output folders):
# #   combos <- list_fgsea_results()
# #   purrr::pwalk(combos, function(comparison, cell_type) {
# #     PlotPathwayVolcanoCombo(comparison = comparison, cell_type = cell_type,
# #                              top_n_pathways = 8, save = TRUE)
# #   })
# # =============================================================================
# PlotPathwayVolcanoCombo(comparison = "CH22_vs_Control", cell_type = "Naive B cells", top_n_pathways = 10)
# PlotPathwayVolcanoCombo(comparison = "CH22_vs_Control", cell_type = "Exhausted B cells", top_n_pathways = 10)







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
  # cache_stan_model_dir <- "/home/user/.cmdstan/cmdstan-2.39.0"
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
analysis_name = 'BCELL_ANALYSIS_v3.5'
# analysis_name = 'SUB_ANALYSIS'
# seu_obj = qs::qread(
#   paste0(
#     'output/22q_5prime_V3.1/results/04_analysis/',
#     analysis_name, '_ALL/objects/22q_5prime_V3.1__',
#     analysis_name, '_ALL__Seurat.qs'
#   )
# )

# seu_obj_tcr = qs::qread(
#   paste0('output/22q_5prime_V3.1/results/04_analysis/',
#     analysis_name, '_TCR/objects/22q_5prime_V3.1__',
#     analysis_name, '_TCR__Seurat.qs'
#   )
# )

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

seu_sub@meta.data$Monaco_celltype_level_4 <- factor(
  seu_sub@meta.data$Monaco_celltype_level_4,
  levels = c("Naive B cells", "Non-switched memory B cells", "Switched memory B cells", "Exhausted B cells", "Plasmablasts")
)


# -- CELL TYPES -------------------------------------------------------------
# ALL CONDITIONS
composition_test(
  seurat_obj = seu_sub,
  meta_col = meta_col,
  meta_col_orig = meta_col_orig,
  meta_relevel = metadata_relevel,
  cell_group_col = cell_type_col,
  sample_col = sample_id_col,
  pal = c('#979797', '#093ec7', '#df4573'),
  remove_outliers = TRUE,
  test_name = paste0(analysis_name, "__22qSCZ_v_22qNP_v_Control")
)

# 22q11.2DS v. CONTROL
composition_test(
  seurat_obj = seu_sub,
  meta_col = meta_col,
  meta_col_orig = "Condition",
  meta_relevel = list(Control = "Control", CH22 = "22q11.2DS"),
  cell_group_col = cell_type_col,
  sample_col = sample_id_col,
  pal = c('#979797', '#633fdc'),
  remove_outliers = TRUE,
  test_name = paste0(analysis_name, "__22q_v_Control")
)

# 22q11.2DS SCZ v. 22q11.2DS NP
seu_obj_22q = subset(seu_sub, subset = Condition == "CH22")
composition_test(
  seurat_obj = seu_obj_22q,
  meta_col = meta_col,
  meta_col_orig = meta_col_orig,
  meta_relevel = metadata_relevel[2:3],
  cell_group_col = cell_type_col,
  sample_col = sample_id_col,
  pal = c('#093ec7', '#df4573'),
  remove_outliers = FALSE,
  test_name = paste0(analysis_name, "__22qSCZ_v_22qNP")
)










# 22q11.2DS SCZ v. 22q11.2DS NP
seu_main_22q = subset(seu, subset = Condition == "CH22")
composition_test(
  seurat_obj = seu_main_22q,
  meta_col = meta_col,
  meta_col_orig = meta_col_orig,
  meta_relevel = metadata_relevel[2:3],
  cell_group_col = cell_type_col,
  sample_col = sample_id_col,
  pal = c('#093ec7', '#df4573'),
  remove_outliers = FALSE,
  test_name = paste0("MAIN_ANALYSIS_v3.5", "__22qSCZ_v_22qNP")
)

# # -- CLONE SIZE GROUPS ----------------------------------------------------
# # clone_size_relevel = list(
# #   `Single (0 < X <= 1)`            = "Single",
# #   `Small (1 < X <= 5)`             = "Small",
# #   `Medium (5 < X <= 20)`           = "Medium",
# #   `Large (20 < X <= 100)`          = "Large",
# #   `Hyperexpanded (100 < X <= 565)` = "Hyperexpanded"
# # )
# clone_size_relevel = list(
#   `Single (0 < X <= 1)`            = "Single\n(0 < X <= 1)",
#   `Small (1 < X <= 5)`             = "Small\n(1 < X <= 5)",
#   `Medium (5 < X <= 20)`           = "Medium\n(5 < X <= 20)",
#   `Large (20 < X <= 100)`          = "Large\n(20 < X <= 100)",
#   `Hyperexpanded (100 < X <= 565)` = "Hyperexpanded\n(100 < X <= 565)"
# )
# composition_test(
#   seurat_obj = seu_obj_tcr,
#   meta_col = meta_col,
#   meta_col_orig = meta_col_orig,
#   meta_relevel = metadata_relevel,
#   cell_group_col = "cloneSize",
#   sample_col = sample_id_col,
#   pal = c('#979797', '#093ec7', '#df4573'),
#   lab_x = "Clone size",
#   remove_outliers = TRUE,
#   test_name = paste0(analysis_name, "__22qSCZ_v_22qNP_v_Control_cloneSize"),
#   y_max_adj = 0.2,
#   spacing_div_val = 2
# )







check <- seu_main_22q@meta.data |>
  group_by(sample.name, Full_Condition) |>
  summarise(
    naiveB   = sum(Monaco_celltype_level_4 == "Naive B cells"),
    all_cells = n(),
    .groups = "drop"
  ) |>
  mutate(prop_all = naiveB / all_cells)

b_check <- seu_obj_22q@meta.data |>
  group_by(sample.name) |>
  summarise(b_cells = n(), naiveB_b = sum(Monaco_celltype_level_4 == "Naive B cells")) |>
  mutate(prop_b = naiveB_b / b_cells)

left_join(check, b_check, by = "sample.name") |>
  group_by(Full_Condition) |>
  summarise(
    median_all = median(prop_all),
    median_b   = median(prop_b),
    median_Bfraction_of_all = median(b_cells / all_cells)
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









seurat_obj = seu_main_22q
meta_col = meta_col
meta_col_orig = meta_col_orig
meta_relevel = metadata_relevel
cell_group_col = cell_type_col
sample_col = sample_id_col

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


library(dplyr); library(tidyr)

meta <- seurat_obj@meta.data   # full object, one row per cell
meta$sample_id = meta[[sample_id_col]]
meta$group = meta[[meta_col]]
meta$cell_type = meta[[cell_group_col]]


# Counts per sample, with zeros kept
cnt <- meta |>
  count(sample_id, group, cell_type) |>
  complete(nesting(sample_id, group), cell_type, fill = list(n = 0))

# Lineage totals per sample (edit these vectors to match your annotation names)
cd4_types <- c("Naive CD4 T cells", "Th1 cells", "Th1/Th17 cells", "Th17 cells", "Th2 cells", "Terminal effector CD4 T cells", "Follicular helper T cells", "T regulatory cells")
b_types   <- c("Naive B cells",  "Non-switched memory B cells", "Switched memory B cells", "Exhausted B cells", "Plasmablasts")

wide <- cnt |>
  pivot_wider(names_from = cell_type, values_from = n, values_fill = 0)

df <- wide |>
  mutate(
    n_cd4 = rowSums(across(all_of(cd4_types))),
    n_b   = rowSums(across(all_of(b_types))),
    tfh_frac   = `Follicular helper T cells` / n_cd4,
    naive_frac = `Naive CD4 T cells` / n_cd4,
    swmem_frac = `Switched memory B cells` / n_b
  ) |>
  filter(n_cd4 >= 50, n_b >= 50)   # pre-specify a minimum; report who is dropped

library(ggplot2)
ggplot(df, aes(tfh_frac, swmem_frac, color = group)) +
  geom_point() + geom_smooth(method = "lm", se = TRUE)

df |>
  group_by(group) |>
  summarise(
    rho = cor(tfh_frac, swmem_frac, method = "spearman"),
    p   = cor.test(tfh_frac, swmem_frac, method = "spearman")$p.value,
    n   = n()
  )

# logit-transform proportions (squeeze away from 0/1 first)
logit <- function(p, n) { p <- (p * n + 0.5) / (n + 1); log(p / (1 - p)) }
df <- df |>
  mutate(tfh_l = logit(tfh_frac, n_cd4),
         sw_l  = logit(swmem_frac, n_b))

fit <- lm(sw_l ~ tfh_l * group, data = df)   # add + age + sex etc. if available
summary(fit)

m1 <- lm(sw_l ~ group, df)
m2 <- lm(sw_l ~ group + tfh_l, df)

df$tfh_c <- df$tfh_l - mean(df$tfh_l)
fit_c <- lm(sw_l ~ tfh_c * group, df)

library(emmeans)
emtrends(fit_c, ~ group, var = "tfh_c") |> summary(infer = TRUE)  # slope + CI in each group
confint(fit_c)





ggplot(df, aes(naive_frac, swmem_frac, color = group)) +
  geom_point() + geom_smooth(method = "lm", se = TRUE)

df |>
  group_by(group) |>
  summarise(
    rho = cor(naive_frac, swmem_frac, method = "spearman"),
    p   = cor.test(naive_frac, swmem_frac, method = "spearman")$p.value,
    n   = n()
  )

# logit-transform proportions (squeeze away from 0/1 first)
logit <- function(p, n) { p <- (p * n + 0.5) / (n + 1); log(p / (1 - p)) }
df <- df |>
  mutate(tfh_l = logit(naive_frac, n_cd4),
         sw_l  = logit(swmem_frac, n_b))

fit <- lm(sw_l ~ tfh_l * group, data = df)   # add + age + sex etc. if available
summary(fit)

m1 <- lm(sw_l ~ group, df)
m2 <- lm(sw_l ~ group + tfh_l, df)
