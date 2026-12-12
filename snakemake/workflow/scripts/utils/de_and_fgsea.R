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

    file_prefix <- gsub(" ", "_", paste(comp_name, gsub(" |/", "_", ct), pathway_name, sep = "__"))
    out_dir <- gsub(" ", "_", file.path(output_prefix, comp_name, ct))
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

  file_prefix <- gsub(" ", "_", paste(comparison, gsub(" |/", "_", cell_type), pathway_name, sep = "__"))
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
#     top_n_gene_labels    = 30,
#     gene_label_padj_thresh   = 0.05,
#     gene_label_log2fc_thresh = NULL,
#     gene_label_size      = 3,
#     text_size            = 12,
#     pathway_label_wrap   = 18,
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
#     stop(sprintf(
#       "fgsea results file is missing column(s): %s",
#       paste(missing_fg, collapse = ", ")
#     ))
#   }

#   if (nrow(fgsea_res) == 0) {
#     stop("fgsea results file has no rows: ", fgsea_file)
#   }

#   # ---- pretty pathway names -----------------------------------------------
#   if (!"prettyname" %in% colnames(fgsea_res)) {
#     if ("shortname" %in% colnames(fgsea_res)) {
#       fgsea_res$prettyname <- gsub("_", " ", fgsea_res$shortname)
#     } else {
#       fgsea_res$prettyname <- gsub("_", " ", fgsea_res$pathway)
#     }
#   }

#   # ---- group1/group2 -------------------------------------------------------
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

#   # ---- parse leadingEdge ---------------------------------------------------
#   fgsea_res$leadingEdge <- lapply(fgsea_res$leadingEdge, function(x) {
#     x <- unlist(x, use.names = FALSE)
#     x <- as.character(x)
#     x <- x[!is.na(x) & nzchar(trimws(x))]

#     if (length(x) == 0) {
#       return(character(0))
#     }

#     unlist(strsplit(trimws(x), "\\s+"), use.names = FALSE)
#   })

#   # ---- filter / select pathways --------------------------------------------
#   if (!is.null(padj_thresh)) {
#     fgsea_res <- fgsea_res %>%
#       dplyr::filter(padj < padj_thresh)

#     if (nrow(fgsea_res) == 0) {
#       stop(sprintf(
#         "No pathways remain after padj < %.3g.",
#         padj_thresh
#       ))
#     }
#   }

#   if (!is.null(top_n_pathways)) {
#     fgsea_res <- dplyr::bind_rows(
#       fgsea_res %>%
#         dplyr::filter(NES > 0) %>%
#         dplyr::slice_max(order_by = NES, n = top_n_pathways),

#       fgsea_res %>%
#         dplyr::filter(NES < 0) %>%
#         dplyr::slice_min(order_by = NES, n = top_n_pathways)
#     )
#   }

#   if (nrow(fgsea_res) == 0) {
#     stop("No pathways available to plot after filtering.")
#   }

#   # order facets by NES, highest at top
#   fgsea_res <- fgsea_res %>%
#     dplyr::arrange(dplyr::desc(NES))

#   pathway_levels <- fgsea_res$prettyname

#   fgsea_res <- fgsea_res %>%
#     dplyr::mutate(
#       prettyname = factor(
#         prettyname,
#         levels = pathway_levels
#       )
#     )

#   n_path <- nrow(fgsea_res)

#   padj_cap <- max(
#     0.05,
#     max(fgsea_res$padj, na.rm = TRUE)
#   )

#   # ---- LEFT panel: lollipop -----------------------------------------------
#   lolli_title <- paste0(
#     "Signficant (padj<0.05) pathways", "  \n",
#     "Gene set collection: ", pathway_name
#   )

#   lolli_caption = paste0(
#     "Top ", top_n_pathways, " patways up and down by NES are shown."
#   )

#   size_breaks <- scales::breaks_pretty(n = 3)(fgsea_res$size)
#   size_breaks <- unique(round(size_breaks))
#   size_breaks <- size_breaks[size_breaks > 0]

#   p_lolli <- ggplot(
#     fgsea_res,
#     aes(x = 0, y = NES)
#   ) +
#     geom_segment(
#       aes(
#         x = 0,
#         xend = 0,
#         y = 0,
#         yend = NES,
#         color = padj
#       ),
#       linewidth = 1
#     ) +
#     geom_point(
#       aes(
#         color = padj,
#         size = size
#       )
#     ) +
#     geom_hline(
#       yintercept = 0,
#       color = "black"
#     ) +
#     coord_flip() +
#     facet_grid(
#       prettyname ~ .,
#       switch = "y",
#       labeller = labeller(
#         prettyname = label_wrap_gen(
#           width = pathway_label_wrap
#         )
#       )
#     ) +
#     scale_color_viridis_c(
#       limits = c(0, padj_cap),
#       direction = -1,
#       option = "viridis",
#       end = 0.9,
#       begin = 0.25
#     ) +
#     scale_x_continuous(
#       breaks = NULL,
#       expand = expansion(mult = 0.6)
#     ) +
#     scale_size_continuous(
#       range = c(2, 6),
#       breaks = size_breaks
#     ) +
#     theme_light(base_size = text_size) +
#     theme(
#       plot.title = element_text(
#         hjust = 0.7,
#         face = "bold",
#         size = text_size + 1
#       ),
#       plot.title.position = "plot",
#       plot.caption = element_text(
#         hjust = 0.5
#       ),
#       plot.caption.position = "plot",
#       panel.border = element_rect(
#         colour = "black"
#       ),
#       axis.ticks.x = element_line(
#         color = "black"
#       ),
#       axis.ticks.y = element_blank(),
#       axis.title.y = element_blank(),
#       axis.text.y = element_blank(),
#       strip.background = element_rect(
#         fill = "grey90",
#         color = "black"
#       ),
#       strip.text.y.left = element_text(
#         colour = "black",
#         face = "bold",
#         size = text_size + 1,
#         angle = 0,
#         hjust = 1
#       ),
#       strip.placement = "outside",
#       legend.key.height = unit(0.5, "cm"),
#       legend.location = "plot",
#       legend.position = "left",
#       legend.justification = "left",
#       legend.box.just = "left",
#       legend.box = "vertical",
#       legend.title = element_text(
#         size = text_size - 1
#       ),
#       legend.text = element_text(
#         size = text_size - 1
#       ),
#       plot.margin = margin(
#         0.5, 0.2, 0.5, 1,
#         "cm"
#       )
#     ) +
#     labs(
#       title = lolli_title,
#       caption = lolli_caption,
#       y = "Normalized enrichment score\n(NES)",
#       color = "Adjusted\np-value",
#       size = "Genes in\npathway"
#     ) +
#     guides(
#       color = guide_colorbar(
#         order = 1,
#         direction = "vertical"
#       ),
#       size = guide_legend(
#         order = 2,
#         direction = "vertical"
#       )
#     )

#   # ---- RIGHT panel: volcano -----------------------------------------------
#   volcano_df <- purrr::map_dfr(seq_len(n_path), function(i) {

#     de_res %>%
#       dplyr::mutate(
#         prettyname = fgsea_res$prettyname[i],
#         is_leading =
#           .data[[label_col]] %in%
#           unlist(
#             fgsea_res$leadingEdge[[i]],
#             use.names = FALSE
#           )
#       )
#   })

#   volcano_df <- volcano_df %>%
#     dplyr::mutate(
#       direction = dplyr::case_when(
#         !!sym(log2fc_col) > fc_thresh &
#           !!sym(padj_col) < 0.05 ~ group1,

#         !!sym(log2fc_col) < -fc_thresh &
#           !!sym(padj_col) < 0.05 ~ group2,

#         TRUE ~ "n.s."
#       )
#     )

#   max_fc <- max(
#     abs(volcano_df[[log2fc_col]]),
#     na.rm = TRUE
#   )

#   max_fc <- ceiling(max_fc)

#   if (max_fc %% 2 != 0) {
#     max_fc <- max_fc + 1
#   }

#   if (max_fc == 0) {
#     max_fc <- 2
#   }

#   xlims <- c(-max_fc, max_fc)

#   color_map <- setNames(
#     c("#FC8D62", "#56B4E9", "gray80"),
#     c(group1, group2, "n.s.")
#   )

#   bg <- volcano_df %>%
#     dplyr::filter(!is_leading)

#   le <- volcano_df %>%
#     dplyr::filter(is_leading)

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

#   p_volc <- ggplot(
#     volcano_df,
#     aes(
#       x = !!sym(log2fc_col),
#       y = -log10(!!sym(padj_col))
#     )
#   ) +
#     geom_point(
#       data = bg,
#       aes(color = direction),
#       size = 0.8,
#       alpha = 0.5
#     ) +
#     geom_point(
#       data = le,
#       aes(fill = direction),
#       shape = 21,
#       color = "black",
#       size = 2,
#       stroke = 0.4
#     ) +
#     geom_hline(
#       yintercept = -log10(0.05),
#       lty = 2,
#       color = "gray50"
#     ) +
#     geom_vline(
#       xintercept = c(-fc_thresh, fc_thresh),
#       lty = 2,
#       color = "gray50"
#     ) +
#     facet_grid(
#       prettyname ~ .
#     ) +
#     scale_color_manual(
#       values = color_map,
#       guide = "none"
#     ) +
#     scale_fill_manual(
#       values = color_map,
#       guide = "none"
#     ) +
#     coord_cartesian(
#       xlim = xlims,
#       clip = "on"
#     ) +
#     theme_minimal(
#       base_size = text_size
#     ) +
#     theme(
#       plot.title = ggtext::element_markdown(
#         hjust = 0.5,
#         face = "bold",
#         size = text_size + 1
#       ),
#       plot.caption = element_text(
#         hjust = 0.5
#       ),
#       panel.border = element_rect(
#         colour = "black",
#         fill = NA,
#         linewidth = 0.4
#       ),
#       strip.text.y = element_blank(),
#       strip.background = element_blank(),
#       axis.ticks.length.x = unit(0.15, "cm"),
#       axis.text.x = element_text(
#         vjust = 2
#       ),
#       axis.title.x = element_text(
#         margin = margin(t = -24)
#       ),
#       plot.margin = margin(
#         0.5, 1, 0.1, 0.2,
#         "cm"
#       )
#     ) +
#     labs(
#       title = volc_title,
#       caption = volc_caption,
#       x = bquote(~log[2] ~ "Fold Change"),
#       y = bquote(~-log[10] ~ "(adjusted p-value)")
#     )

#   # ---- volcano gene labels -------------------------------------------------
#   gene_label_log2fc_thresh <-
#     if (is.null(gene_label_log2fc_thresh)) {
#       fc_thresh
#     } else {
#       gene_label_log2fc_thresh
#     }

#   if (nrow(le) > 0 && !identical(top_n_gene_labels, 0)) {

#     label_df <- le %>%
#       dplyr::filter(
#         !!sym(padj_col) < gene_label_padj_thresh,
#         abs(!!sym(log2fc_col)) > gene_label_log2fc_thresh
#       )

#     if (!is.null(top_n_gene_labels) && nrow(label_df) > 0) {
#       label_df <- label_df %>%
#         dplyr::group_by(prettyname) %>%
#         dplyr::slice_max(
#           order_by = abs(!!sym(log2fc_col)),
#           n = top_n_gene_labels
#         ) %>%
#         dplyr::ungroup()
#     }

#     if (nrow(label_df) == 0) {

#       message(sprintf(
#         "No leading-edge genes pass padj < %.3g & |log2FC| > %.3g -- no gene labels drawn.",
#         gene_label_padj_thresh,
#         gene_label_log2fc_thresh
#       ))

#     } else {

#       max_per_panel <-
#         label_df %>%
#         dplyr::count(prettyname) %>%
#         dplyr::pull(n) %>%
#         max()

#       if (max_per_panel > 40) {
#         message(sprintf(
#           paste0(
#             "Note: up to %d significant leading-edge genes are being labeled ",
#             "in a single facet. Consider setting top_n_gene_labels to a ",
#             "smaller number if labels overlap too much."
#           ),
#           max_per_panel
#         ))
#       }

#       p_volc <- p_volc +
#         ggrepel::geom_text_repel(
#           data = label_df,
#           aes(label = !!sym(label_col)),
#           size = gene_label_size + 1.5,
#           max.overlaps = Inf,
#           min.segment.length = 0.1,
#           segment.size = 0.25,
#           segment.alpha = 0.6,
#           box.padding = 0.25,
#           point.padding = 0.1,
#           force = 1,
#           seed = 42
#         )
#     }
#   }

#     # ==========================================================================
#   # THIRD PANEL: FGSEA-STYLE RUNNING ENRICHMENT PLOT
#   #
#   # This reproduces the visual style of fgsea::plotEnrichment(), but as one
#   # faceted ggplot so that pathway rows line up exactly with the lollipop
#   # and volcano panels.
#   #
#   # The ranking statistic is log2FC, matching the fgsea ranking described
#   # above. Leading-edge genes are colored using the same direction/significance
#   # definitions as the volcano plot.
#   # ==========================================================================

#   # Reconstruct the ranked statistics used for fgsea.
#   #
#   # IMPORTANT:
#   # This assumes fgsea was run using log2FC, as discussed above.
#   stats <- de_res[[log2fc_col]]
#   names(stats) <- de_res[[label_col]]

#   # Remove missing values.
#   keep_stats <- !is.na(stats) & !is.na(names(stats)) & nzchar(names(stats))
#   stats <- stats[keep_stats]

#   # If duplicate gene names exist, retain the entry with the largest
#   # absolute log2FC. This prevents ambiguous matching between the DE table
#   # and the fgsea leading-edge genes.
#   stats_df <- tibble::tibble(
#     gene = names(stats),
#     stat = as.numeric(stats)
#   ) %>%
#     dplyr::group_by(gene) %>%
#     dplyr::slice_max(
#       order_by = abs(stat),
#       n = 1,
#       with_ties = FALSE
#     ) %>%
#     dplyr::ungroup()

#   stats <- stats_df$stat
#   names(stats) <- stats_df$gene

#   # fgsea ranks from high to low for the supplied statistic.
#   stats <- sort(stats, decreasing = TRUE)

#   # --------------------------------------------------------------------------
#   # Calculate the running enrichment score for every selected pathway.
#   #
#   # This follows the weighted running-sum logic used by fgsea/plotEnrichment:
#   #
#   #   hit contribution  = |stat|^gseaParam / sum(|stat_hit|^gseaParam)
#   #   miss contribution = 1 / (N - Nh)
#   #
#   # gseaParam = 1 corresponds to the standard weighted enrichment score.
#   # --------------------------------------------------------------------------

#   gseaParam <- 1

#   enrichment_df <- purrr::map_dfr(seq_len(n_path), function(i) {

#     pathway_genes <- unique(
#       unlist(
#         fgsea_res$leadingEdge[[i]],
#         use.names = FALSE
#       )
#     )

#     # We need the complete pathway here, not just the leading edge.
#     # fgsea's TSV doesn't retain the original pathway membership, so use the
#     # leading-edge genes for the enrichment trace if no complete pathway list
#     # is available.
#     #
#     # NOTE: If your fgsea pathway definitions are available in the environment,
#     # this can be replaced with the complete pathway gene set. See note below.
#     pathway_genes <- pathway_genes[
#       pathway_genes %in% names(stats)
#     ]

#     N <- length(stats)
#     hit <- names(stats) %in% pathway_genes
#     Nh <- sum(hit)

#     if (Nh == 0 || Nh == N) {
#       return(NULL)
#     }

#     weights <- abs(stats[hit])^gseaParam
#     weights[!is.finite(weights)] <- 0

#     if (sum(weights) == 0) {
#       weights <- rep(1, Nh)
#     }

#     hit_increment <- weights / sum(weights)
#     miss_increment <- 1 / (N - Nh)

#     running_es <- numeric(N)

#     hit_counter <- 0

#     for (j in seq_len(N)) {

#       if (hit[j]) {

#         hit_counter <- hit_counter + 1

#         running_es[j] <-
#           if (j == 1) 0 else running_es[j - 1]

#         running_es[j] <-
#           running_es[j] + hit_increment[hit_counter]

#       } else {

#         running_es[j] <-
#           if (j == 1) 0 else running_es[j - 1]

#         running_es[j] <-
#           running_es[j] - miss_increment
#       }
#     }

#     tibble::tibble(
#       prettyname = fgsea_res$prettyname[i],
#       rank = seq_len(N),
#       gene = names(stats),
#       stat = as.numeric(stats),
#       is_pathway_gene = hit,
#       running_es = running_es
#     )
#   })

#   # --------------------------------------------------------------------------
#   # Identify which genes in the enrichment trace belong to the leading edge
#   # and classify them using EXACTLY the same rules as the volcano plot.
#   # --------------------------------------------------------------------------

#   if (nrow(enrichment_df) > 0) {

#     leading_edge_lookup <- purrr::map_dfr(seq_len(n_path), function(i) {

#       le_genes <- unique(
#         unlist(
#           fgsea_res$leadingEdge[[i]],
#           use.names = FALSE
#         )
#       )

#       if (length(le_genes) == 0) {
#         return(tibble::tibble(
#           prettyname = character(0),
#           gene = character(0),
#           is_leading_edge = logical(0)
#         ))
#       }

#       tibble::tibble(
#         prettyname = fgsea_res$prettyname[i],
#         gene = le_genes,
#         is_leading_edge = TRUE
#       )
#     })

#     enrichment_df <- enrichment_df %>%
#       dplyr::left_join(
#         leading_edge_lookup,
#         by = c("prettyname", "gene")
#       ) %>%
#       dplyr::mutate(
#         is_leading_edge = dplyr::coalesce(
#           is_leading_edge,
#           FALSE
#         )
#       )

#     # Bring in DE significance/direction.
#     de_direction <- de_res %>%
#       dplyr::transmute(
#         gene = .data[[label_col]],
#         de_log2fc = .data[[log2fc_col]],
#         de_padj = .data[[padj_col]]
#       ) %>%
#       dplyr::group_by(gene) %>%
#       dplyr::slice_max(
#         order_by = abs(de_log2fc),
#         n = 1,
#         with_ties = FALSE
#       ) %>%
#       dplyr::ungroup() %>%
#       dplyr::mutate(
#         direction = dplyr::case_when(
#           de_log2fc > fc_thresh &
#             de_padj < 0.05 ~ group1,

#           de_log2fc < -fc_thresh &
#             de_padj < 0.05 ~ group2,

#           TRUE ~ "n.s."
#         )
#       ) %>%
#       dplyr::select(
#         gene,
#         direction
#       )

#     enrichment_df <- enrichment_df %>%
#       dplyr::left_join(
#         de_direction,
#         by = "gene"
#       ) %>%
#       dplyr::mutate(
#         direction = dplyr::coalesce(
#           direction,
#           "n.s."
#         )
#       )
#   }

#   # --------------------------------------------------------------------------
#   # Build the enrichment plot.
#   #
#   # The pathway facets use EXACTLY the same factor levels as p_lolli and
#   # p_volc, so every pathway occupies the same row in all three panels.
#   # --------------------------------------------------------------------------

#   if (nrow(enrichment_df) > 0) {

#     # All pathway-gene positions get a subtle gray tick.
#     pathway_hits <- enrichment_df %>%
#       dplyr::filter(is_pathway_gene)

#     # Leading-edge positions get colored ticks.
#     leading_hits <- enrichment_df %>%
#       dplyr::filter(is_leading_edge)

#     p_leading <- ggplot(
#       enrichment_df,
#       aes(
#         x = rank,
#         y = running_es
#       )
#     ) +

#       # Zero line, as in plotEnrichment().
#       geom_hline(
#         yintercept = 0,
#         color = "gray50",
#         linewidth = 0.4
#       ) +

#       # Running enrichment score.
#       geom_line(
#         color = "black",
#         linewidth = 0.65
#       ) +

#       # All pathway genes: subtle gray ticks.
#       geom_rug(
#         data = pathway_hits,
#         sides = "b",
#         color = "gray75",
#         linewidth = 0.35,
#         length = grid::unit(0.035, "npc")
#       ) +

#       # Leading-edge genes: colored ticks.
#       geom_rug(
#         data = leading_hits,
#         aes(
#           color = direction
#         ),
#         sides = "b",
#         linewidth = 1.1,
#         length = grid::unit(0.075, "npc")
#       ) +

#       facet_grid(
#         prettyname ~ .,
#         scales = "free_y"
#       ) +

#       scale_color_manual(
#         values = color_map,
#         breaks = c(group1, group2, "n.s."),
#         drop = FALSE,
#         name = NULL
#       ) +

#       theme_minimal(
#         base_size = text_size
#       ) +

#       theme(
#         panel.border = element_rect(
#           colour = "black",
#           fill = NA,
#           linewidth = 0.4
#         ),

#         panel.grid.major.x = element_blank(),
#         panel.grid.minor = element_blank(),
#         panel.grid.major.y = element_line(
#           color = "gray92",
#           linewidth = 0.3
#         ),

#         strip.text.y = element_blank(),
#         strip.background = element_blank(),

#         axis.title.y = element_blank(),
#         axis.text.y = element_blank(),
#         axis.ticks.y = element_blank(),

#         axis.ticks.length.x = unit(0.15, "cm"),

#         axis.text.x = element_text(
#           vjust = 2
#         ),
#         axis.title.x = element_text(
#           margin = margin(t = -24)
#         ),
#         legend.position = "right",
#         legend.box = "vertical",
#         legend.justification = "left",
#         legend.text = element_text(
#           size = text_size - 1
#         ),
#         legend.title = element_text(
#           size = text_size - 1
#         ),

#         plot.title = element_text(
#           hjust = 0.5,
#           face = "bold",
#           size = text_size + 1
#         ),

#         plot.caption = element_text(
#           hjust = 0.5
#         ),

#         plot.margin = margin(
#           0.5, 0.5, 0.1, 0.2,
#           "cm"
#         )
#       ) +

#       labs(
#         title = "Leading edge enrichment",
#         caption = "Genes are colored by group in which they are enriched.",
#         x = "Rank in log2FC-sorted gene list",
#         y = "Running enrichment score",
#         color = "Enrichment"
#       )

#   } else {

#     p_leading <- ggplot() +
#       annotate(
#         "text",
#         x = 0,
#         y = 0,
#         label = "No leading-edge genes found",
#         size = text_size / 3
#       ) +
#       theme_void(
#         base_size = text_size
#       ) +
#       theme(
#         plot.title = element_text(
#           hjust = 0.5,
#           face = "bold",
#           size = text_size + 1
#         ),
#         plot.margin = margin(
#           0.5, 0.5, 0.1, 0.2,
#           "cm"
#         )
#       ) +
#       labs(
#         title = "Leading edge enrichment"
#       )
#   }

#   # ---- combine -------------------------------------------------------------
#   combo_title <- paste0(
#     cell_type, ": ",
#     gsub("_", " ", comparison),
#     "\n"
#   )

#   combo <- p_lolli +
#     patchwork::plot_spacer() +
#     p_volc +
#     p_leading +
#     patchwork::plot_layout(
#       widths = c(
#         lollipop_width_ratio,
#         0.1,
#         volcano_width_ratio,
#         3
#       ),
#       guides = "keep"
#     ) +
#     patchwork::plot_annotation(
#       title = combo_title,
#       theme = theme(
#         plot.title = ggtext::element_markdown(
#           hjust = 0.5,
#           face = "bold",
#           size = text_size + 4
#         )
#       )
#     )

#   # ---- save ----------------------------------------------------------------
#   if (save) {

#     if (
#       identical(top_n_gene_labels, 0) ||
#       nrow(le) == 0
#     ) {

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

#         sig_le %>%
#           dplyr::count(prettyname) %>%
#           dplyr::pull(n)
#       }

#       max_genes_labeled <- if (!is.null(top_n_gene_labels)) {

#         min(
#           max(genes_per_pathway, 0),
#           top_n_gene_labels
#         )

#       } else {

#         max(genes_per_pathway, 0)
#       }
#     }

#     per_row_height <- 0.55 +
#       0.035 * max_genes_labeled

#     if (is.null(height)) {
#       height <- max(
#         8,
#         n_path * per_row_height + 3
#       )
#     }

#     if (is.null(width)) {
#       width <- max(
#         15,
#         4.5 *
#           (
#             lollipop_width_ratio +
#               volcano_width_ratio
#           ) / 2 +
#           4
#       )
#     }

#     if (is.null(filename)) {

#       out_dir <- file.path(
#         fgsea_output_prefix,
#         comparison,
#         cell_type
#       )

#       dir.create(
#         out_dir,
#         recursive = TRUE,
#         showWarnings = FALSE
#       )

#       filename <- file.path(
#         out_dir,
#         sprintf(
#           "%s__%s__%s__lollipop_volcano_combo",
#           comparison,
#           cell_type,
#           pathway_name
#         )
#       )
#     }

#     if (
#       exists(
#         "plot_pdf_and_png",
#         mode = "function"
#       )
#     ) {

#       plot_pdf_and_png(
#         plot = combo,
#         filename = filename,
#         h = height,
#         w = width,
#         res = res
#       )

#     } else {

#       grDevices::pdf(
#         paste0(filename, ".pdf"),
#         height = height,
#         width = width
#       )

#       print(combo)

#       grDevices::dev.off()

#       grDevices::png(
#         paste0(filename, ".png"),
#         height = height,
#         width = width,
#         res = res,
#         units = "in"
#       )

#       print(combo)

#       grDevices::dev.off()
#     }

#     message(
#       sprintf(
#         "Saved combo plot to %s.pdf and %s.png",
#         filename,
#         filename
#       )
#     )
#   }

#   combo
# }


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

      out_dir <- gsub(" ", "_", file.path(
        fgsea_output_prefix,
        comparison,
        cell_type
      ))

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
