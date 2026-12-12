# Adding working library while renv restores in 
.libPaths(c(.libPaths(), "/mnt/isilon/Sullivan_Lab/DBHi/22q_beigelk/5prime/22q_5prime_SeuratAnalysis_V3/renv/library/linux-rhel-8.10/R-4.5/x86_64-pc-linux-gnu"))

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------

# proportion testing and differential expression in B cells
seurat_infile = 'output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs'

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  "tidyverse",
  "Seurat",
  "qs"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package %s is not installed.", pkg))
  } else {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}
# ------------------------------------------------------------------------------

# Functions
# ------------------------------------------------------------------------------

#' Log a message with a timestamp and level
#'
#' Prints a formatted log message to the console including a timestamp and a log level.
#'
#' @param msg A character string containing the message to log.
#' @param level A character string specifying the log level (e.g., "INFO", "ERROR", "DEBUG"). Default is "INFO".
#' @param con A connection (e.g., a log file) specifying where the log should be written. Default: stdout().
#'
#' @return NULL. Called for side effects (prints to console).
#'
#' @examples
#' log_message("Starting analysis")
#' log_message("File not found", level = "ERROR")
# log_message = function(msg, level = "INFO") {
#   timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
#   cat(sprintf("[%s] [%s] %s\n", timestamp, level, msg))
# }
log_message = function(msg, level = "INFO", con = stdout()) {

  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  
  # ANSI color codes
  colors = c(
    "START" = "\033[33m",
    "INFO" = "\033[97m",
    "PLOT" = "\033[38;5;240m",
    "WARN" = "\033[38;5;208m",
    "ERROR" = "\033[31m",
    "DEBUG" = "\033[34m",
    "MSG" = "\033[77m",
    "DONE" = "\033[32m"
  )
  
  reset = "\033[0m"  # reset color

  level = toupper(level)
  level_fmt = sprintf("%5s", level)
  
  # Pick color for the level, default to white
  color = colors[[level]]
  if (is.null(color)) color = "\033[37m"
  
  line = sprintf("%s[%s] [%s] %s%s\n", color, timestamp, level_fmt, msg, reset)

  # Print colored message
  if (!is.null(con)) {
    cat(line, file = con, append = TRUE)
    flush(con)
  }
}


#' Save a plot as both PDF and PNG
#'
#' Saves a graphical object (e.g., ggplot or base R plot) to disk in both
#' PDF and PNG formats with consistent dimensions.
#'
#' The function accepts either `h`/`w` or `height`/`width` for convenience,
#' and normalizes them internally.
#'
#' @param plot A plot object to print (ggplot or base R plot).
#' @param filename Character. Output file path without extension.
#' @param h Numeric. Plot height (in inches). Alternative to `height`.
#' @param w Numeric. Plot width (in inches). Alternative to `width`.
#' @param height Numeric. Plot height (in inches). Overrides `h` if provided.
#' @param width Numeric. Plot width (in inches). Overrides `w` if provided.
#' @param res Numeric. Resolution for PNG output (dpi). Default is 600.
#'
#' @return Invisibly returns NULL. Called for its side effect of writing files.
#'
#' @details
#' If both `h` and `height` are provided, `height` takes precedence.
#' If both `w` and `width` are provided, `width` takes precedence.
#'
#' The function creates two files:
#' \itemize{
#'   \item PDF: high-quality vector output
#'   \item PNG: raster image suitable for reports or Notion
#' }
#'
#' @examples
#' \dontrun{
#' library(ggplot2)
#'
#' p <- ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point()
#'
#' plot_pdf_and_png(
#'   plot = p,
#'   filename = "figures/scatter",
#'   h = 4,
#'   w = 6
#' )
#' }
#'
#' @export
plot_pdf_and_png <- function(
  plot,
  filename,
  h = NULL,
  w = NULL,
  height = NULL,
  width = NULL,
  res = 600,
  log = TRUE
) {
  # --- Normalize arguments ---
  h <- if (!is.null(height)) height else h
  w <- if (!is.null(width))  width  else w

  if (is.null(h) || is.null(w)) {
    stop("You must supply height/width (h/w or height/width).")
  }

  tryCatch({

    # --- PDF ---
    pdf_file <- paste0(filename, ".pdf")
    grDevices::pdf(pdf_file, height = h, width = w)
    print(plot)
    grDevices::dev.off()

    # --- PNG ---
    png_file <- paste0(filename, ".png")
    grDevices::png(png_file, height = h, width = w, res = res, units = "in")
    print(plot)
    grDevices::dev.off()

    if (log == TRUE) {
      log_message(sprintf(
        "Saved plot to %s and %s",
        pdf_file, png_file
      ), level = "INFO")
    }


  }, error = function(e) {

    log_message(sprintf(
      "Could not write plot: %s",
      filename
    ), level = "ERROR")

    log_message(e$message, level = "ERROR")

    stop(e)
  })
}


#' Save a data frame to TSV and/or Excel
#'
#' Writes a data frame (or named list of data frames) to disk as a `.tsv`
#' and/or `.xlsx` file, with consistent logging and error handling.
#'
#' @param df A data frame, tibble, or named list of data frames. A named list
#'   is only valid when `xlsx = TRUE`; each element is written to its own
#'   sheet using the list names as sheet names.
#' @param filename Character. Output file path without extension.
#' @param tsv Logical. Write a `.tsv` file? Default is `TRUE`.
#' @param xlsx Logical. Write an `.xlsx` file? Default is `TRUE`.
#' @param log Logical. Whether to log a message on success. Default is `TRUE`.
#' @param tsv_args A named list of extra arguments passed to [readr::write_tsv()].
#' @param xlsx_args A named list of extra arguments passed to [openxlsx::write.xlsx()].
#'
#' @return Invisibly returns `df`. Called for its side effect of writing files.
#'
#' @examples
#' \dontrun{
#' # Both formats (default)
#' write_data(mtcars, "output/mtcars")
#'
#' # Excel only, multiple sheets
#' write_data(
#'   list(cars = mtcars, iris = iris),
#'   "output/datasets",
#'   tsv = FALSE
#' )
#'
#' # TSV only
#' write_data(mtcars, "output/mtcars", xlsx = FALSE)
#' }
#'
#' @export
write_table <- function(
  df,
  filename,
  tsv  = TRUE,
  xlsx = TRUE,
  log  = TRUE,
  tsv_args  = list(),
  xlsx_args = list()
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
      log_message(sprintf(
        "Saved [%s] to %s",
        dims, paste(written, collapse = " and ")
      ), level = "INFO")
    }

    invisible(df)

  }, error = function(e) {

    log_message(sprintf(
      "Could not write data: %s",
      filename
    ), level = "ERROR")

    log_message(e$message, level = "ERROR")

    stop(e)
  })
}
# =============================================================================
# Internal helper: build a volcano plot for one cell type / comparison
# =============================================================================

#' Build a volcano plot from a FindMarkers result
#'
#' Internal helper used by `RunPairwiseDE()`. Creates a volcano plot using
#' `gg_volcano()` and automatically determines sensible axis limits when
#' they are not supplied.
#'
#' @param de_res Data frame returned by `FindMarkers()`, with a `gene`
#'   column added by `RunPairwiseDE()`.
#' @param group1 Character scalar. The `ident.1` group, corresponding to
#'   positive log2 fold-change values.
#' @param group2 Character scalar. The `ident.2` group, corresponding to
#'   negative log2 fold-change values.
#' @param comp_name Character scalar. Comparison name used in the plot title.
#' @param ct Character scalar. Cell type used in the plot title.
#' @param log2fc_col Character scalar. Column containing log2 fold-change.
#' @param padj_col Character scalar. Column containing adjusted p-values.
#' @param label_col Character scalar. Column containing gene labels.
#' @param fc_thresh Numeric scalar. Absolute log2FC threshold used to define
#'   significant genes.
#' @param label_thresh Numeric scalar. Absolute log2FC threshold used to
#'   highlight and label genes.
#' @param xlims Numeric vector of length 2 or NULL. Volcano x-axis limits.
#' @param ylims Numeric vector of length 2 or NULL. Volcano y-axis limits.
#'
#' @return A ggplot object.
#'
#' @keywords internal
.make_pairwise_volcano <- function(
    de_res,
    group1,
    group2,
    comp_name,
    ct,
    log2fc_col = "avg_log2FC",
    padj_col = "p_val_adj",
    label_col = "gene",
    fc_thresh = 0.25,
    label_thresh = 0.25,
    xlims = NULL,
    ylims = NULL
) {

  vol_data <- de_res

  # Prevent -log10(0) from becoming Inf.
  vol_data[[padj_col]][
    vol_data[[padj_col]] == 0
  ] <- .Machine$double.xmin

  neglog10p <- -log10(
    vol_data[[padj_col]]
  )

  neglog10p <- neglog10p[
    is.finite(neglog10p)
  ]

  # --------------------------------------------------------------------------
  # X axis
  # --------------------------------------------------------------------------

  if (is.null(xlims)) {

    max_fc <- max(
      abs(vol_data[[log2fc_col]]),
      na.rm = TRUE
    )

    max_fc <- ceiling(max_fc)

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
  }

  # --------------------------------------------------------------------------
  # Y axis
  # --------------------------------------------------------------------------

  if (is.null(ylims)) {

    top_y <- if (length(neglog10p) > 0) {

      max(
        neglog10p,
        na.rm = TRUE
      )

    } else {

      1
    }

    ylims <- c(
      0,
      top_y * 1.05
    )
  }

  anno_ypos <- ylims[2] * 0.97

  # --------------------------------------------------------------------------
  # Number of significant genes
  # --------------------------------------------------------------------------

  n_up <- sum(
    vol_data[[log2fc_col]] > fc_thresh &
      vol_data[[padj_col]] < 0.05,
    na.rm = TRUE
  )

  n_down <- sum(
    vol_data[[log2fc_col]] < -fc_thresh &
      vol_data[[padj_col]] < 0.05,
    na.rm = TRUE
  )

  # --------------------------------------------------------------------------
  # Plot
  # --------------------------------------------------------------------------

  gg_volcano(
    ident_1 = group1,
    ident_2 = group2,

    vol_data = vol_data,

    log2fc = log2fc_col,
    label = label_col,
    padj = padj_col,

    plot_version = comp_name,
    plot_name = ct,

    plot_title = sprintf(
      "%s: %s",
      ct,
      gsub(
        "_",
        " ",
        comp_name
      )
    ),

    anno_down = sprintf(
      "%d higher in %s",
      n_down,
      group2
    ),

    anno_up = sprintf(
      "%d higher in %s",
      n_up,
      group1
    ),

    xlims = xlims,
    ylims = ylims,

    anno_ypos = anno_ypos,

    fc_thresh = fc_thresh,

    label_thresh_1 = label_thresh,
    label_thresh_2 = label_thresh
  )
}



gg_volcano = function(
    ident_1,
    ident_2,
    vol_data,
    log2fc,
    label,
    padj,
    plot_version,
    plot_name,
    plot_title,
    anno_down,
    anno_up,
    xlims,
    ylims,
    anno_ypos,
    fc_thresh,
    label_thresh_1,
    label_thresh_2
) {
    library(ggrepel)
    vol_data = vol_data %>%
        mutate(color = case_when(
            !!sym(log2fc) > fc_thresh & !!sym(padj) < 0.05 ~ ident_1,
            !!sym(log2fc) < -fc_thresh & !!sym(padj) < 0.05 ~ ident_2,
            .default = 'n.s.'
        )
    ) %>%
    filter(!is.na(!!sym(padj)))

    vol_data = vol_data %>%
    mutate(
        !!sym(padj) := ifelse(!!sym(padj) == 0, .Machine$double.xmin, !!sym(padj))
    )

    # to_label = c(
    #     vol_data %>% filter(!!sym(padj) < 0.05) %>% filter(!!sym(log2fc) < -fc_thresh) %>% pull(!!sym(label)), #  %>% slice_min(order_by = !!sym(log2fc), n = 10)
    #     vol_data %>% filter(!!sym(padj) < 0.05) %>% filter(!!sym(log2fc) > fc_thresh) %>% pull(!!sym(label)) #, slice_max(order_by = !!sym(log2fc), n = 10) %>% 
    #     # vol_data %>% filter(!!sym(padj) < 0.05) %>% filter(!!sym(log2fc) < -fc_thresh) %>% slice_min(order_by = !!sym(padj), n = 10) %>% pull(!!sym(label)),
    #     # vol_data %>% filter(!!sym(padj) < 0.05) %>% filter(!!sym(log2fc) > fc_thresh) %>% slice_max(order_by = !!sym(padj), n = 10) %>% pull(!!sym(label))
    # ) #%>% unique()

    to_label = c(
        vol_data %>%
          filter(!!sym(padj) < 0.05, !!sym(log2fc) < -fc_thresh) %>%
          slice_min(order_by = !!sym(log2fc), n = 10) %>%
          pull(!!sym(label)),
        vol_data %>%
          filter(!!sym(padj) < 0.05, !!sym(log2fc) > fc_thresh) %>%
          slice_max(order_by = !!sym(log2fc), n = 10) %>%
          pull(!!sym(label))
    )

    lab_up = mean(c(xlims[2], fc_thresh))
    lab_down = mean(c(xlims[1], -fc_thresh))

    ggvol = vol_data %>%
        ggplot(aes(x = !!sym(log2fc), y = -log10(!!sym(padj)))) + # for labeling points: label = !!sym(label)
            geom_point(aes(colour = color), size = 1.2, alpha = 0.9) +
            geom_point(
                data = vol_data %>% filter(!!sym(padj) < 0.05) %>% filter(!!sym(log2fc) < -label_thresh_2),
                size = 1.2,
                shape = 21,
                # colour = "black",
                colour = "#308fc6",
                fill = "#56B4E9",
                stroke = 0.5
            ) +
            geom_point(
                data = vol_data %>% filter(!!sym(padj) < 0.05) %>% filter(!!sym(log2fc) > label_thresh_2),
                size = 1.2,
                shape = 21,
                # colour = "black",
                colour = "#e16a3b",
                fill = "#FC8D62", 
                stroke = 0.5
            ) +
            theme_minimal() +
            geom_hline(yintercept = -log10(0.05), lty = 2, color = "gray50") +
            geom_vline(xintercept = -fc_thresh, lty = 2, color = "gray50") +
            geom_vline(xintercept = fc_thresh, lty = 2, color = "gray50") +
            scale_color_manual(
                breaks = c(ident_2, ident_1),
                values = c(ident_1 = "#FC8D62", 'n.s.' = "gray80", ident_2 = "#56B4E9")) +
            # geom_text_repel() +
            xlab(bquote(~log[2]~ Fold ~Change)) +
            ylab(bquote(~-log[10]~'(adjusted p-value)')) +
            ggtitle(plot_title) +
            theme(
                # plot.margin = unit(c(0.3, 0.5, 0.3, 0.3), "cm"),
                plot.margin = unit(c(0.3, 0.3, 0.3, 0.3), "lines"),
                text = element_text(size = 12), 
                legend.position = 'none',
                # legend.text = element_text(size = 8),
                axis.title.x = element_text(hjust = 0.5),
                axis.text.x = element_text(size = 12),
                axis.text.y = element_text(size = 12),
                plot.title = element_text(hjust = 0.5),
                panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4)
            ) +
        # xlim(xlims) +
        # ylim(ylims) +
        # scale_x_continuous(
        #     breaks = seq(xlims[1], xlims[2], 2),
        #     limits = xlims
        # ) +
        # coord_cartesian(clip = 'off', ylim = ylims) +
        scale_x_continuous(
            breaks = seq(xlims[1], xlims[2], 2)
        ) +
        coord_cartesian(
            xlim = xlims,
            ylim = ylims,
            clip = 'off'
        ) +
        annotate(geom = "text", x = lab_down, y = anno_ypos,
                label = paste0(anno_down),
                color = "#56B4E9", fontface = "bold", size = 4, vjust = 1, lineheight = 0.8) +
        annotate(geom = "text", x = lab_up, y = anno_ypos,
                label = paste0(anno_up),
                color = "#FC8D62", fontface = "bold", size = 4, vjust = 1, lineheight = 0.8)

     ggvol = ggvol +
        geom_text_repel(
            data = vol_data[vol_data %>% pull(!!sym(label)) %in% to_label, ] %>%
                filter(!!sym(log2fc) < -label_thresh_2),
            aes(label = !!sym(label)),
            # min.segment.length = 0,
            # # arrow = arrow(length = unit(0.01, "npc")),
            # segment.ncp = 3,
            # size = 3,
            # # nudge_y = 0,
            # # nudge_x = -2,
            # point.padding = 0,
            # box.padding = 0,
            # max.overlaps = 8
            size = 3,
            max.overlaps = 8,
            box.padding = 0.3,      # was 0 — a little breathing room reduces forced long pushes
            point.padding = 0.1,    # was 0
            force = 1,              # lower = less aggressive repulsion
            max.time = 1,
            segment.size = 0.3,
            segment.alpha = 0.5,    # fainter lines are less "ugly" even if long
            min.segment.length = 0.1  # was 0 — skip drawing a segment for tiny/no displacement
        ) +
        geom_text_repel(
            data = vol_data[vol_data %>% pull(!!sym(label)) %in% to_label, ] %>%
                filter(!!sym(log2fc) > label_thresh_2),
            aes(label = !!sym(label)),
            # min.segment.length = 0,
            # # arrow = arrow(length = unit(0.01, "npc")),
            # segment.ncp = 3,
            # size = 3,
            # # nudge_y = 0,
            # # nudge_x = 4,
            # point.padding = 0,
            # box.padding = 0,
            # max.overlaps = 8
            size = 3,
            max.overlaps = 8,
            box.padding = 0.3,      # was 0 — a little breathing room reduces forced long pushes
            point.padding = 0.1,    # was 0
            force = 1,              # lower = less aggressive repulsion
            max.time = 1,
            segment.size = 0.3,
            segment.alpha = 0.5,    # fainter lines are less "ugly" even if long
            min.segment.length = 0.1  # was 0 — skip drawing a segment for tiny/no displacement
        ) 
    return(ggvol)
}



#' Run pairwise differential expression across cell types and conditions
#'
#' Runs Seurat::FindMarkers() for every cell type and every pairwise
#' combination of condition levels. The condition levels are explicitly
#' ordered, with the first level treated as the reference. Comparisons are
#' generated in the following order:
#'
#'   disease1 vs control
#'   disease2 vs control
#'   disease2 vs disease1
#'
#' for condition levels:
#'
#'   c("control", "disease1", "disease2")
#'
#' The function performs the DE analysis without Seurat's default feature
#' pre-filtering by explicitly using:
#'
#'   min.pct = 0
#'   logfc.threshold = 0
#'
#' and all genes present in the selected assay. Thus, the raw output contains
#' all genes returned by FindMarkers rather than only genes passing a
#' minimum-expression or log-fold-change threshold.
#'
#' For each cell type/comparison combination, the function creates a directory
#' structured as:
#'
#'   output_prefix/
#'     comparison/
#'       cell_type/
#'         results_raw.tsv
#'         results_raw.xlsx
#'         results_filtered.tsv
#'         results_filtered.xlsx
#'         volcano.pdf
#'         volcano.png
#'
#' The filtered results are defined using user-supplied thresholds for
#' absolute log2 fold-change and adjusted p-value.
#'
#' Volcano plots are generated from the complete raw results. Genes are
#' highlighted according to the supplied filtering thresholds.
#'
#' Progress and errors are reported using log_message().
#'
#' @param seurat_obj A Seurat object.
#'
#' @param celltype_col Character string. Name of the metadata column
#'   containing cell type annotations.
#'
#' @param condition_col Character string. Name of the metadata column
#'   containing condition labels.
#'
#' @param condition_levels Character vector specifying the desired ordering
#'   of condition levels. The first level is the reference. If NULL, an
#'   existing factor's levels are used. If the column is not a factor,
#'   condition_levels must be supplied.
#'
#' @param output_prefix Character string specifying the root directory for
#'   all output files. All required subdirectories are created recursively.
#'
#' @param assay Character string specifying the assay to use for
#'   differential expression. Default is "RNA".
#'
#' @param test.use Character string specifying the DE test passed to
#'   Seurat::FindMarkers(). Default is "wilcox".
#'
#' @param only.pos Logical. Whether to return only genes positive in
#'   ident.1. Default is FALSE.
#'
#' @param latent.vars Character vector of metadata variables to include as
#'   latent variables. Passed to FindMarkers(). Default is NULL.
#'
#' @param min_cells Integer specifying the minimum number of cells required
#'   in each condition within each cell type. Comparisons failing this
#'   requirement are skipped. Default is 3.
#'
#' @param filter_log2fc Numeric. Minimum absolute log2 fold-change used to
#'   define the filtered results and significant genes on volcano plots.
#'   Default is 0.25.
#'
#' @param filter_padj Numeric. Maximum adjusted p-value used to define the
#'   filtered results and significant genes on volcano plots. Default is 0.05.
#'
#' @param log2fc_col Character string specifying the name of the log2 fold
#'   change column returned by FindMarkers(). Default is "avg_log2FC".
#'
#' @param padj_col Character string specifying the adjusted p-value column
#'   returned by FindMarkers(). Default is "p_val_adj".
#'
#' @param label_col Character string specifying the column containing gene
#'   names in the output. If this column does not already exist, gene names
#'   are taken from the row names of the FindMarkers result.
#'   Default is "gene".
#'
#' @param write_tsv Logical. Whether to write TSV files. Default is TRUE.
#'
#' @param write_xlsx Logical. Whether to write Excel files. Default is TRUE.
#'
#' @param make_volcano Logical. Whether to generate volcano plots.
#'   Default is TRUE.
#'
#' @param volcano_label_thresh Numeric. Absolute log2FC threshold used to
#'   highlight and label genes on volcano plots. If NULL, filter_log2fc is
#'   used.
#'
#' @param volcano_xlims Optional numeric vector of length two specifying
#'   fixed x-axis limits. If NULL, limits are calculated independently for
#'   each plot.
#'
#' @param volcano_ylims Optional numeric vector of length two specifying
#'   fixed y-axis limits. If NULL, limits are calculated independently for
#'   each plot.
#'
#' @param volcano_height Numeric plot height in inches. Default is 5.
#'
#' @param volcano_width Numeric plot width in inches. Default is 6.
#'
#' @param volcano_res Numeric PNG resolution in dpi. Default is 600.
#'
#' @param verbose Logical. Whether to print progress messages.
#'   Default is TRUE.
#'
#' @return A list containing:
#'   \describe{
#'     \item{combined}{A data frame containing all successfully completed
#'     DE results.}
#'     \item{by_comparison}{A named list containing individual result data
#'     frames for each cell type/comparison combination.}
#'   }
#'
#' @details
#' The function deliberately separates the concept of "raw" DE results from
#' "filtered" results. FindMarkers() is run with min.pct = 0 and
#' logfc.threshold = 0 so that genes are not removed before statistical
#' testing. The raw tables therefore preserve the complete result set.
#'
#' The filtered tables are subsequently generated using:
#'
#'   abs(log2FC) > filter_log2fc
#'   adjusted p-value < filter_padj
#'
#' For example, with filter_log2fc = 0.25 and filter_padj = 0.05, a gene must
#' have an absolute log2 fold-change greater than 0.25 and an adjusted
#' p-value below 0.05 to appear in the filtered table.
#'
#' The direction of the comparison is always:
#'
#'   group1 = later condition level
#'   group2 = earlier condition level
#'
#' Thus, positive log2FC values indicate higher expression in group1.
#'
#' @examples
#' \dontrun{
#'
#' results <- RunPairwiseDE(
#'   seurat_obj = my_seurat,
#'   celltype_col = "cell_type",
#'   condition_col = "condition",
#'   condition_levels = c(
#'     "control",
#'     "disease1",
#'     "disease2"
#'   ),
#'   output_prefix = "results/pairwise_DE"
#' )
#'
#' }
#'
#' @export
RunPairwiseDE <- function(
    seurat_obj,
    celltype_col,
    condition_col,
    output_prefix,
    condition_levels = NULL,
    assay = "RNA",
    test.use = "wilcox",
    only.pos = FALSE,
    latent.vars = NULL,
    min_cells = 3,
    filter_log2fc = 0.25,
    filter_padj = 0.05,
    log2fc_col = "avg_log2FC",
    padj_col = "p_val_adj",
    label_col = "gene",
    write_tsv = TRUE,
    write_xlsx = TRUE,
    make_volcano = TRUE,
    volcano_label_thresh = NULL,
    volcano_xlims = NULL,
    volcano_ylims = NULL,
    volcano_height = 5,
    volcano_width = 6,
    volcano_res = 600,
    verbose = TRUE
) {

  # ==========================================================================
  # Validation
  # ==========================================================================

  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("The 'Seurat' package is required.")
  }

  if (missing(output_prefix) ||
      is.null(output_prefix) ||
      !nzchar(output_prefix)) {
    stop("'output_prefix' must be supplied.")
  }

  if (!celltype_col %in% colnames(seurat_obj@meta.data)) {
    stop(
      sprintf(
        "celltype_col '%s' was not found in Seurat metadata.",
        celltype_col
      )
    )
  }

  if (!condition_col %in% colnames(seurat_obj@meta.data)) {
    stop(
      sprintf(
        "condition_col '%s' was not found in Seurat metadata.",
        condition_col
      )
    )
  }

  if (!assay %in% names(seurat_obj@assays)) {
    stop(
      sprintf(
        "Assay '%s' was not found in the Seurat object.",
        assay
      )
    )
  }

  if (length(filter_log2fc) != 1 ||
      !is.numeric(filter_log2fc) ||
      filter_log2fc < 0) {
    stop("'filter_log2fc' must be a single non-negative numeric value.")
  }

  if (length(filter_padj) != 1 ||
      !is.numeric(filter_padj) ||
      filter_padj < 0 ||
      filter_padj > 1) {
    stop("'filter_padj' must be a single numeric value between 0 and 1.")
  }

  if (length(min_cells) != 1 ||
      !is.numeric(min_cells) ||
      min_cells < 1) {
    stop("'min_cells' must be a single positive numeric value.")
  }

  if (is.null(volcano_label_thresh)) {
    volcano_label_thresh <- filter_log2fc
  }

  # ==========================================================================
  # Output directory
  # ==========================================================================

  dir.create(
    output_prefix,
    recursive = TRUE,
    showWarnings = FALSE
  )

  log_message(
    sprintf(
      "Output directory: %s",
      normalizePath(output_prefix, mustWork = FALSE)
    ),
    level = "START"
  )

  # ==========================================================================
  # Condition levels
  # ==========================================================================

  cond_vals <- seurat_obj@meta.data[[condition_col]]

  if (is.null(condition_levels)) {

    if (is.factor(cond_vals)) {

      condition_levels <- levels(cond_vals)

    } else {

      stop(
        "condition_col is not a factor. Please provide ",
        "'condition_levels' explicitly in the desired order."
      )
    }
  }

  condition_levels <- as.character(condition_levels)

  if (length(condition_levels) < 2) {
    stop("At least two condition levels are required.")
  }

  if (anyDuplicated(condition_levels)) {
    stop("'condition_levels' contains duplicated values.")
  }

  observed <- unique(as.character(cond_vals))

  unknown <- setdiff(
    observed,
    condition_levels
  )

  if (length(unknown) > 0) {

    stop(
      sprintf(
        "The following values in '%s' are not present in ",
        condition_col
      ),
      "'condition_levels': ",
      paste(unknown, collapse = ", ")
    )
  }

  missing_levels <- setdiff(
    condition_levels,
    observed
  )

  if (length(missing_levels) > 0) {

    log_message(
      sprintf(
        "Condition levels with no cells: %s",
        paste(missing_levels, collapse = ", ")
      ),
      level = "WARN"
    )
  }

  # Explicitly set factor ordering in the object.
  seurat_obj@meta.data[[condition_col]] <- factor(
    as.character(cond_vals),
    levels = condition_levels
  )

  # ==========================================================================
  # Generate pairwise comparisons
  # ==========================================================================

  comparison_pairs <- combn(
    condition_levels,
    2,
    simplify = FALSE
  )

  celltypes <- sort(
    unique(
      as.character(
        seurat_obj@meta.data[[celltype_col]]
      )
    )
  )

  log_message(
    sprintf(
      "Found %d cell types and %d condition comparisons.",
      length(celltypes),
      length(comparison_pairs)
    ),
    level = "START"
  )

  # Show comparison order explicitly.
  for (i in seq_along(comparison_pairs)) {

    pair <- comparison_pairs[[i]]

    log_message(
      sprintf(
        "Comparison %d: %s vs %s",
        i,
        pair[2],
        pair[1]
      ),
      level = "DEBUG"
    )
  }

  # ==========================================================================
  # Set identities
  # ==========================================================================

  Seurat::Idents(seurat_obj) <- celltype_col

  # ==========================================================================
  # Determine all genes
  # ==========================================================================

  all_genes <- rownames(
    Seurat::GetAssayData(
      seurat_obj,
      assay = assay,
      layer = "data"
    )
  )

  if (length(all_genes) == 0) {
    stop(
      sprintf(
        "No genes were found in assay '%s'.",
        assay
      )
    )
  }

  log_message(
    sprintf(
      "Using %d genes for unfiltered DE testing.",
      length(all_genes)
    ),
    level = "INFO"
  )

  # ==========================================================================
  # Results containers
  # ==========================================================================

  results_list <- list()

  n_run <- 0
  n_skipped <- 0
  n_failed <- 0

  t0 <- Sys.time()

  # ==========================================================================
  # Main loops
  # ==========================================================================

  for (ct in celltypes) {

    log_message(
      sprintf(
        "============================================================"
      ),
      level = "INFO"
    )

    log_message(
      sprintf(
        "Cell type: %s",
        ct
      ),
      level = "INFO"
    )

    # ------------------------------------------------------------------------
    # Subset to cell type
    # ------------------------------------------------------------------------

    ct_cells <- Seurat::WhichCells(
      seurat_obj,
      idents = ct
    )

    ct_subset <- subset(
      seurat_obj,
      cells = ct_cells
    )

    # Set identities to condition.
    Seurat::Idents(ct_subset) <- condition_col

    for (pair in comparison_pairs) {

      lower_lv  <- pair[1]
      higher_lv <- pair[2]

      comp_name <- sprintf(
        "%s_vs_%s",
        higher_lv,
        lower_lv
      )

      # ----------------------------------------------------------------------
      # Count cells
      # ----------------------------------------------------------------------

      condition_values <-
        ct_subset@meta.data[[condition_col]]

      n1 <- sum(
        condition_values == higher_lv,
        na.rm = TRUE
      )

      n2 <- sum(
        condition_values == lower_lv,
        na.rm = TRUE
      )

      if (n1 < min_cells || n2 < min_cells) {

        log_message(
          sprintf(
            "Skipping %s / %s: %s has %d cells; %s has %d cells. Minimum = %d.",
            ct,
            comp_name,
            higher_lv,
            n1,
            lower_lv,
            n2,
            min_cells
          ),
          level = "WARN"
        )

        n_skipped <- n_skipped + 1

        next
      }

      # ----------------------------------------------------------------------
      # Output directory
      # ----------------------------------------------------------------------

      out_dir <- file.path(
        output_prefix,
        comp_name,
        ct
      )

      dir.create(
        out_dir,
        recursive = TRUE,
        showWarnings = FALSE
      )

      # Use the comparison and cell type in every output filename.
      file_prefix <- paste(
        comp_name,
        ct,
        sep = "__"
      )

      # ----------------------------------------------------------------------
      # Run FindMarkers
      # ----------------------------------------------------------------------

      log_message(
        sprintf(
          "Running %s: %s (n=%d) vs %s (n=%d)",
          ct,
          higher_lv,
          n1,
          lower_lv,
          n2
        ),
        level = "INFO"
      )

      de_res <- tryCatch({

        Seurat::FindMarkers(
          ct_subset,

          ident.1 = higher_lv,
          ident.2 = lower_lv,

          assay = assay,

          # IMPORTANT:
          # Explicitly prevent FindMarkers from pre-filtering genes.
          features = all_genes,
          min.pct = 0,
          logfc.threshold = 0,

          test.use = test.use,

          only.pos = only.pos,

          latent.vars = latent.vars,

          verbose = FALSE
        )

      }, error = function(e) {

        log_message(
          sprintf(
            "FindMarkers failed for %s / %s: %s",
            ct,
            comp_name,
            conditionMessage(e)
          ),
          level = "ERROR"
        )

        NULL
      })

      # ----------------------------------------------------------------------
      # Handle failed / empty result
      # ----------------------------------------------------------------------

      if (is.null(de_res)) {

        n_failed <- n_failed + 1

        next
      }

      if (nrow(de_res) == 0) {

        log_message(
          sprintf(
            "No results returned for %s / %s.",
            ct,
            comp_name
          ),
          level = "WARN"
        )

        n_skipped <- n_skipped + 1

        next
      }

      # ----------------------------------------------------------------------
      # Add metadata columns
      # ----------------------------------------------------------------------

      de_res[[label_col]] <- rownames(de_res)

      de_res$cell_type <- ct

      de_res$comparison <- comp_name

      de_res$group1 <- higher_lv

      de_res$group2 <- lower_lv

      rownames(de_res) <- NULL

      # Put gene column first.
      first_cols <- c(
        label_col,
        "cell_type",
        "comparison",
        "group1",
        "group2"
      )

      remaining_cols <- setdiff(
        colnames(de_res),
        first_cols
      )

      de_res <- de_res[
        ,
        c(first_cols, remaining_cols),
        drop = FALSE
      ]

      # ----------------------------------------------------------------------
      # Store result
      # ----------------------------------------------------------------------

      key <- paste(
        ct,
        comp_name,
        sep = "__"
      )

      results_list[[key]] <- de_res

      n_run <- n_run + 1

      log_message(
        sprintf(
          "%s / %s: %d genes returned.",
          ct,
          comp_name,
          nrow(de_res)
        ),
        level = "DONE"
      )

      # =========================================================================
      # Raw results
      # =========================================================================

      if (write_tsv || write_xlsx) {

        write_table(
          de_res,
          filename = file.path(
            out_dir,
            paste0(file_prefix, "__results_raw")
          ),
          tsv = write_tsv,
          xlsx = write_xlsx,
          log = verbose
        )
      }

      # =========================================================================
      # Filtered results
      # =========================================================================

      filtered_res <- de_res[
        !is.na(de_res[[log2fc_col]]) &
          !is.na(de_res[[padj_col]]) &
          abs(de_res[[log2fc_col]]) > filter_log2fc &
          de_res[[padj_col]] < filter_padj,
        ,
        drop = FALSE
      ]

      if (write_tsv || write_xlsx) {

        write_table(
          filtered_res,
          filename = file.path(
            out_dir,
            paste0(file_prefix, "__results_filtered")
          ),
          tsv = write_tsv,
          xlsx = write_xlsx,
          log = verbose
        )
      }

      log_message(
        sprintf(
          "%s / %s: %d genes pass filter (|log2FC| > %.2f, padj < %.3g).",
          ct,
          comp_name,
          nrow(filtered_res),
          filter_log2fc,
          filter_padj
        ),
        level = "INFO"
      )

      # =========================================================================
      # Volcano plot
      # =========================================================================

      if (make_volcano) {

        log_message(
          sprintf(
            "Building volcano plot: %s / %s",
            ct,
            comp_name
          ),
          level = "PLOT"
        )

        volcano_plot <- tryCatch({

          .make_pairwise_volcano(
            de_res = de_res,

            group1 = higher_lv,
            group2 = lower_lv,

            comp_name = comp_name,
            ct = ct,

            log2fc_col = log2fc_col,
            padj_col = padj_col,
            label_col = label_col,

            fc_thresh = filter_log2fc,
            label_thresh = volcano_label_thresh,

            xlims = volcano_xlims,
            ylims = volcano_ylims
          )

        }, error = function(e) {

          log_message(
            sprintf(
              "Volcano plot failed for %s / %s: %s",
              ct,
              comp_name,
              conditionMessage(e)
            ),
            level = "ERROR"
          )

          NULL
        })

        if (!is.null(volcano_plot)) {

          plot_pdf_and_png(
            plot = volcano_plot,
            filename = file.path(
              out_dir,
              paste0(file_prefix, "__volcano")
            ),
            h = volcano_height,
            w = volcano_width,
            res = volcano_res,
            log = verbose
          )
        }
      }
    }
  }

  # ==========================================================================
  # Combine results
  # ==========================================================================

  combined_results <- if (length(results_list) > 0) {

    do.call(
      rbind,
      results_list
    )

  } else {

    data.frame()
  }

  # ==========================================================================
  # Summary
  # ==========================================================================

  elapsed <- round(
    difftime(
      Sys.time(),
      t0,
      units = "secs"
    ),
    1
  )

  log_message(
    sprintf(
      paste0(
        "Finished pairwise DE: ",
        "%d comparisons completed, ",
        "%d skipped, ",
        "%d failed, ",
        "in %s seconds."
      ),
      n_run,
      n_skipped,
      n_failed,
      elapsed
    ),
    level = "DONE"
  )

  # ==========================================================================
  # Return
  # ==========================================================================

  invisible(
    list(
      combined = combined_results,
      by_comparison = results_list
    )
  )
}

#' Load a saved DE results table and plot its volcano
#'
#' Reads a `results_raw` (or `results_filtered`) table written by
#' `RunPairwiseDE()` back from disk and builds a volcano plot from it,
#' without needing the Seurat object or the original results list in memory.
#'
#' Expects the folder layout created by `RunPairwiseDE()`:
#'
#'   output_prefix/comparison/cell_type/comparison__cell_type__results_raw.tsv
#'
#' @param output_prefix Character. Same root directory passed to
#'   `RunPairwiseDE()`.
#' @param comparison Character. Comparison folder name, e.g. "disease1_vs_control".
#' @param cell_type Character. Cell type folder name, e.g. "Tcell".
#' @param which Character. "raw" or "filtered" — which saved table to read.
#'   Default "raw".
#' @param format Character. "tsv" or "xlsx". Default "tsv".
#' @param log2fc_col,padj_col,label_col Column names, as in RunPairwiseDE().
#' @param fc_thresh,label_thresh,xlims,ylims Passed to `PlotVolcano()`.
#' @param save,filename,height,width,res Passed to `PlotVolcano()`. If
#'   `save = TRUE` and `filename` is NULL, defaults to overwriting the
#'   existing volcano.pdf/.png in the same folder.
#'
#' @return A ggplot object (invisibly re-plotted / optionally re-saved).
#'
#' @examples
#' \dontrun{
#' p <- LoadAndPlotVolcano(
#'   output_prefix = "results/pairwise_DE",
#'   comparison = "disease1_vs_control",
#'   cell_type = "Tcell",
#'   fc_thresh = 0.5,
#'   xlims = c(-4, 4)
#' )
#' }
#'
#' @export
LoadAndPlotVolcano <- function(
    output_prefix,
    comparison,
    cell_type,
    which = c("raw", "filtered"),
    format = c("tsv", "xlsx"),
    log2fc_col = "avg_log2FC",
    padj_col = "p_val_adj",
    label_col = "gene",
    fc_thresh = 0.25,
    label_thresh = fc_thresh,
    xlims = NULL,
    ylims = NULL,
    save = FALSE,
    filename = NULL,
    height = 5,
    width = 6,
    res = 600
) {

  which  <- match.arg(which)
  format <- match.arg(format)

  file_prefix <- paste(comparison, cell_type, sep = "__")

  in_dir <- file.path(output_prefix, comparison, cell_type)

  in_file <- file.path(
    in_dir,
    sprintf("%s__results_%s.%s", file_prefix, which, format)
  )

  if (!file.exists(in_file)) {
    stop(sprintf("File not found: %s", in_file))
  }

  de_res <- if (format == "tsv") {
    readr::read_tsv(in_file, show_col_types = FALSE)
  } else {
    openxlsx::read.xlsx(in_file)
  }

  de_res <- as.data.frame(de_res)

  # group1/group2 were written as columns by RunPairwiseDE(); fall back to
  # parsing the comparison name ("higher_vs_lower") if they're missing.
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
    de_res,
    group1 = group1,
    group2 = group2,
    comp_name = comparison,
    ct = cell_type,
    log2fc_col = log2fc_col,
    padj_col = padj_col,
    label_col = label_col,
    fc_thresh = fc_thresh,
    label_thresh = label_thresh,
    xlims = xlims,
    ylims = ylims,
    save = save,
    filename = filename,
    height = height,
    width = width,
    res = res
  )
}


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

results <- RunPairwiseDE(
  seurat_obj = seu_sub,

  celltype_col = anno_var,

  condition_col = condition_var,

  condition_levels = c(
    "Control",
    "CH22",
    "CH22 + Psychosis"
  ),

  write_xlsx = FALSE,

  output_prefix = "results/pairwise_DE/MAIN_ANALYSIS_ALL/"
)

# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------


# Plot UMAPS with scplotter
# ---------------------------------------------------------------------------------------------
# Plotting with scplotter to make publication-ready plots
plot_umaps = function(
  seu.obj,
  cluster.col,
  id.col,
  group.col,
  plot.name,
  group1,
  group2,
  lab.dist,
  palette.cols
) {
  # # Get the cell type proportions using speckle::propeller()
  # cell_info = seu@meta.data
  # prop_res = run_propeller(cell_info, cluster.col, id.col, group.col)

  # # Add to the Seurat obect
  # prop_res_pivot = prop_res %>%
  #   select(1, 3, 4) %>%
  #   pivot_longer(cols = colnames(prop_res)[grep('^PropMean', colnames(prop_res))]) %>%
  #   dplyr::rename(Condition = 'name', Proportion = 'value', Celltype = 'BaselineProp.clusters') %>%
  #   mutate(Condition = gsub('\\.', ' ', gsub('PropMean.', '', Condition))) %>%
  #   unite('Condition_Celltype', c(Condition, Celltype), remove = FALSE)

  # props = cell_info %>%
  #   dplyr::select(group.col, cluster.col) %>%
  #   dplyr::rename(Condition = 'Condition', Celltype = cluster.col) %>%
  #   unite('Condition_Celltype', all_of(c('Condition', 'Celltype')), remove = FALSE) %>%
  #   left_join(prop_res_pivot, by = join_by('Condition_Celltype', 'Condition', 'Celltype')) %>%
  #   mutate(Proportion_Percent = round(Proportion * 100)) %>%
  #   unite('Condition_Celltype_Prop', all_of(c('Condition_Celltype', 'Proportion_Percent')), sep = '\n', remove = FALSE)

  # props_plot = props %>%
  #   dplyr::rename(Condition = !!sym(group.col)) %>%
  #   dplyr::select(Condition, Celltype, Proportion_Percent) %>%
  #   distinct()
  # print(props_plot)
  
  # seu.obj@meta.data$Proportion_Percent = props$Proportion_Percent
  # seu.obj@meta.data$Celltype = props$Celltype
  # seu.obj@meta.data$Condition = props$Condition
  # seu.obj@meta.data$Condition_Celltype = props$Condition_Celltype
  # seu.obj@meta.data$Condition_Celltype_Prop = props$Condition_Celltype_Prop

  # seu.obj@meta.data$Celltype = factor(
  #   seu.obj@meta.data$Celltype,
  #   levels = rev(levels(seu.obj@meta.data$Celltype))
  # )

  # seu.obj@meta.data[, cluster.col] = factor(
  #   seu.obj@meta.data[, cluster.col],
  #   levels = levels(seu.obj@meta.data[, cluster.col])
  # )


  # seu_group1 = subset(seu.obj, subset = Condition == group1)
  # seu_group2 = subset(seu.obj, subset = Condition == group2)
  seu_group1 = subset(seu.obj, subset = !!sym(group.col) == group1)
  seu_group2 = subset(seu.obj, subset = !!sym(group.col) == group2)


  # palette.cols = c(brewer.pal(n = 12, name = "Paired"))#[c(2, 3, 4, 7, 8, 6, 10, 12)]
  # palette.cols = c(brewer.pal(n = 12, name = "Paired"))[c(2, 3, 4, 7, 8, 6, 10, 12)]
  p1 = CellDimPlot(seu_group1,
        split.by = group.col,
        group_by = cluster.col,
        # split.by = 'Condition', group_by = 'Celltype',
        # label = TRUE, label_size = 4,
        pt_size = 0.7,
        # label_insitu = FALSE, label_bg_r = 0.15, label_repel = TRUE,
        palcolor = palette.cols,
        title = group1,
        # raster = FALSE
        raster_dpi = 600
      ) +
    theme(
      # strip.text.x = element_text(size = 30, face = "bold"),
      plot.title = element_text(size = 14, face = 'bold'),
      plot.subtitle = element_text(size = 12),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 10)
      ) +
      guides(
        color = guide_legend(ncol = 1)
      ) +
      labs(color = "Cell type") +
      NoLegend()

  p2 = CellDimPlot(seu_group2,
        split.by = group.col, group_by = cluster.col,
        # split.by = 'Condition', group_by = 'Celltype',
        # label = TRUE, label_size = 4,
        pt_size = 0.7,
        # label_insitu = FALSE, label_bg_r = 0.15, label_repel = TRUE,
        palcolor = palette.cols,
        title = group2,
        # raster = FALSE
        raster_dpi = 600
      ) +
    theme(
      # strip.text.x = element_text(size = 30, face = "bold"),
      plot.title = element_text(size = 14, face = 'bold'),
      plot.subtitle = element_text(size = 12),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 10)
      ) +
      guides(
        color = guide_legend(ncol = 1)
      ) +
      labs(color = "Cell type")

  # p1 = fix_umap(p1, props_plot %>% filter(Condition == group1), lab.dist)
  # p2 = fix_umap(p2, props_plot %>% filter(Condition == group2), lab.dist)

  p_combo = p1 + p2
  plot_pdf_and_png(
    plot = p_combo,
    filename = paste0(plot.name),
    height = 5,
    width = 12
  )

}

fix_umap = function(
  umap.plot,
  custom.label.tab,
  lab.dist
) {
  umap.data = ggplot_build(umap.plot)

  # Extract the data for labels
  label.data = umap.data$data[[2]]  # This usually contains the label positions

  # Filter out the rows that contain labels
  label.coords = label.data[label.data$label != "", c("x", "y", "label")]

  custom.labels = label.coords %>%
    left_join(custom.label.tab, by = join_by('label' == 'Celltype')) %>%
    pull(Proportion_Percent)

  additional.text = data.frame(
      x = label.coords$x,  # adjust x position as needed
      y = label.coords$y - lab.dist,  # adjust y position as needed
      label = paste0(custom.labels, '%') 
  )

  final.plot = umap.plot +
      geom_text(data = additional.text, aes(x = x, y = y, label = label), 
                color = 'black', fontface = 'bold', size = 4)

  return(final.plot)
}


# ############################################################################################


# ############################################################################################
library(RColorBrewer)
library(scplotter)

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
seu_sub@meta.data[, anno_var] = factor(
  seu_sub@meta.data[, anno_var],
  levels = levels(seu_sub@meta.data[, anno_var])[unique(seu_sub@meta.data[, anno_var])]
)
DimPlot(seu_sub, group.by = anno_var)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# seu_sub = FindVariableFeatures(seu_sub)
# seu_sub = ScaleData(seu_sub)
seu_sub = RunPCA(seu_sub)
seu_sub = RunUMAP(seu_sub, dims = 1:30)
# ------------------------------------------------------------------------------

# Make UMAPS
# ------------------------------------------------------------------------------
umap_1 = 'bcells/umap1'
umap_2 = 'bcells/umap2'
dir.create(umap_1, recursive = TRUE, showWarnings = FALSE)
n.cluster = seu_sub@meta.data[, anno_var] %>% unique() %>% length()
# color.pal = c(brewer.pal(n = 12, name = "Paired")[c(1)], '#468CB2', brewer.pal(n = 12, name = "Paired"))
# color.pal = c(brewer.pal(n = 12, name = "Paired"))
color.pal = scales::viridis_pal(option = 'viridis')(5)
plot_umaps(
  seu = seu_sub,
  cluster.col = anno_var,
  id.col = 'Full_ID',
  group.col = 'Condition',
  plot.name = 'Bcells__22q_v_Control',
  group1 = 'Control',
  group2 = 'CH22',
  lab.dist = 0.7,
  palette.cols = color.pal
)

plot_umaps(
  seu = seu_sub,
  cluster.col = anno_var,
  id.col = 'Full_ID',
  group.col = 'Full_Condition',
  plot.name = 'Bcells__22qSCZ_v_22qNP',
  group1 = 'CH22',
  group2 = 'CH22 + Psychosis',
  lab.dist = 0.7,
  palette.cols = color.pal
)













# Differential expression across conditions
# ------------------------------------------------------------------------------
# meta_var = "Full_Condition"
# conditions = levels(seu_sub@meta.data[['meta_var']])


# for (condition in conditions) {
#     seu_sub_cond = subset(
#         seu_sub,
#         subset = Full_Condition == condition
#     )

#     Idents(seu_sub_cond) = meta_var
#     ident1 = epitope_spp[1]
#     ident2 = epitope_spp[2]

#     de = FindMarkers(
#         object = seu_sub_cond,
#         ident.1 = ident1,
#         ident.2 = ident2,
#         logfc.threshold = 0,
#         min.pct = 0
#     ) %>%
#     rownames_to_column("gene") %>%
#     dplyr::select("gene", "pct.1", "pct.2", "avg_log2FC", "p_val", "p_val_adj") %>%
#     arrange(p_val_adj)

#     outfile_raw = paste0(
#         '22q_5prime_V3.3__MAIN_ANALYSIS_ALL__', condition, '__', 
#         meta_var, "__", ident1, "_v_", ident2, ".tsv"
#     )
#     outfile_raw = gsub(' ', '_', outfile_raw)
#     write.table(de, outfile_raw, sep = "\t", quote = FALSE, row.names = FALSE)

#     outfile_sig = paste0(
#         '22q_5prime_V3.3__MAIN_ANALYSIS_ALL__', condition, '__', 
#         meta_var, "__", ident1, "_v_", ident2, "_pvaladj_0.05.tsv"
#     )
#     outfile_sig = gsub(' ', '_', outfile_sig)
#     write.table(
#         de
#             %>% filter(p_val_adj < 0.05)
#             %>% arrange(desc(avg_log2FC)),
#         outfile_sig,
#         sep = "\t",
#         quote = FALSE,
#         row.names = FALSE
#     )
# }