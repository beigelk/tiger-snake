###############################################################################
# File:     de.R
# Purpose:  Pairwise single-cell DE (FindMarkers) and volcano plots
#
# Description:
#   From utils/de_and_fgsea.R (and its copies in dev/bcells*.R). RunPairwiseDE()
#   tests every cell type x pair of condition levels and writes
#   <prefix>/<comparison>/<cell_type>/<comparison>__<cell_type>__results_{raw,filtered}
#   tables and a volcano plot; pseudobulk.R and pseudobulk_clone.R write the
#   same layout, so the volcano, fgsea and chord functions read all three.
#
#   Every argument that used to default to a CFG list field is now an
#   explicit argument (required where it was a path or column, the old CFG
#   value otherwise). log_message(), write_table() and plot_pdf_and_png()
#   come from snake-core (core/R), loaded by snake_init().
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "de.R"))
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
})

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
    log2fc_col = "avg_log2FC", padj_col = "p_val_adj", label_col = "gene",
    fc_thresh = 0.25, label_thresh = fc_thresh,
    top_n_labels = 10,
    xlims = NULL, ylims = NULL,
    save = FALSE, filename = NULL,
    height = 5, width = 6, res = 600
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
    plot_pdf_and_png(plot = volcano_plot, filename = filename,
                     caption = paste0("Volcano plot of differential expression (", basename(filename), "): log2 fold change against -log10 adjusted p-value; labelled genes pass the significance thresholds."), h = height, w = width, res = res)
  }

  volcano_plot
}


#' Load a saved DE results table and plot its volcano
#'
#' Reads a `results_raw`/`results_filtered` table written by `RunPairwiseDE()`
#' back from disk and builds a volcano plot from it -- no Seurat object or
#' in-memory results list required. All path/threshold arguments default to
#' explicit arguments; a call needs the output_prefix, `comparison` and `cell_type`.
#'
#' @export
LoadAndPlotVolcano <- function(
    comparison, cell_type,
    output_prefix,
    which = c("raw", "filtered"), format = c("tsv", "xlsx"),
    log2fc_col = "avg_log2FC", padj_col = "p_val_adj", label_col = "gene",
    fc_thresh = 0.25, label_thresh = fc_thresh,
    top_n_labels = 10,
    xlims = NULL, ylims = NULL,
    save = FALSE, filename = NULL,
    height = 5, width = 6, res = 600
) {

  which  <- match.arg(which)
  format <- match.arg(format)

  file_prefix <- gsub(" ", "_", paste(comparison, gsub(" |/", "_", cell_type), sep = "__"))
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
list_de_results <- function(output_prefix) {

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
#' cell type. Every setting is an argument (the old CFG list and RunDE()
#' wrapper are gone; the de_sc rule passes the config values).
#'
#' @param comparison_prefix Prefix of every comparison name, e.g. "CD8_" when the
#'   object was split by another column first (the clone-size DE names its
#'   comparisons the same way). Default "".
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
    comparison_prefix = "", verbose = TRUE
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
      comp_name <- sprintf("%s%s_vs_%s", comparison_prefix, higher_lv, lower_lv)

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

      out_dir <- gsub(" ", "_", file.path(output_prefix, comp_name, ct))
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      file_prefix <- gsub(" ", "_", paste(comp_name, gsub(" |/", "_", ct), sep = "__"))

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
          caption = sprintf("Differentially expressed genes for %s (|log2FC| > %s, adjusted p < %s).", file_prefix, filter_log2fc, filter_padj),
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
            caption = paste0("Volcano plot of single-cell differential expression (FindMarkers) for ", file_prefix, ": log2 fold change against -log10 adjusted p-value."),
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
