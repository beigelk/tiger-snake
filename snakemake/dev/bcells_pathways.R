# =============================================================================
# fgsea pathway analysis + lollipop plotting
# =============================================================================

#' Retrieve MSigDB gene sets formatted for fgsea
#'
#' Thin wrapper around `msigdbr::msigdbr()` that returns pathways as a named
#' list of gene symbol vectors, ready to pass to `run_fgsea()` / `RunFgseaDE()`.
#'
#' @param species Character. Passed to `msigdbr::msigdbr()`. Default "Homo sapiens".
#' @param category Character. MSigDB collection, e.g. "H", "C2", "C5". Default "H".
#' @param subcategory Character or NULL. MSigDB subcategory, e.g. "CP:KEGG", "GO:BP".
#'
#' @return A named list of character vectors (gene symbols), one per pathway.
#'
#' @examples
#' \dontrun{
#' hallmark <- get_msigdb_pathways(category = "H")
#' gobp     <- get_msigdb_pathways(category = "C5", subcategory = "GO:BP")
#' }
#'
#' @export
get_msigdb_pathways <- function(
    species = "Homo sapiens",
    category = "H",
    subcategory = NULL
) {

  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("The 'msigdbr' package is required.")
  }

  msig_df <- tryCatch({

    msigdbr::msigdbr(
      species = species,
      collection = category,
      subcollection = subcategory
    )

  }, error = function(e) {

    log_message(
      sprintf("Could not retrieve MSigDB gene sets: %s", conditionMessage(e)),
      level = "ERROR"
    )

    stop(e)
  })

  pathways <- split(msig_df$gene_symbol, msig_df$gs_name)

  log_message(
    sprintf(
      "Retrieved %d pathways (%s%s).",
      length(pathways),
      category,
      if (!is.null(subcategory)) paste0(" / ", subcategory) else ""
    ),
    level = "INFO"
  )

  pathways
}


#' Run fgsea on a single differential expression results table
#'
#' Ranks genes from a DE results table (e.g. one comparison/cell type from
#' `RunPairwiseDE()`), runs `fgsea::fgsea()`, and returns the significant
#' pathways with parsed database/pretty-name columns for plotting.
#'
#' @param de_res Data frame of DE results (one comparison/cell type).
#' @param rank_metric Character. Column in `de_res` used to rank genes
#'   (e.g. "avg_log2FC"). Default "avg_log2FC".
#' @param gene_col Character. Column in `de_res` containing gene symbols.
#'   Default "gene".
#' @param pathways Named list of gene sets, e.g. from `get_msigdb_pathways()`.
#' @param min_size,max_size Passed to `fgsea::fgsea()`. Defaults 30 / 500.
#' @param padj_thresh Numeric. Adjusted p-value cutoff used to filter the
#'   returned results. Default 0.05.
#' @param seed Integer. Set before `fgsea()` for reproducibility. Default 2345678.
#' @param verbose Logical. Whether to log progress. Default TRUE.
#'
#' @return A data frame of significant fgsea results with added `database`,
#'   `shortname`, and `prettyname` columns, or `NULL` on failure.
#'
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

  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop("The 'fgsea' package is required.")
  }

  if (!rank_metric %in% colnames(de_res)) {
    stop(sprintf("Column '%s' not found in `de_res`.", rank_metric))
  }

  if (!gene_col %in% colnames(de_res)) {
    stop(sprintf("Column '%s' not found in `de_res`.", gene_col))
  }

  tryCatch({

    # ------------------------------------------------------------------------
    # Build ranked gene list
    # ------------------------------------------------------------------------

    de_res_ordered <- de_res %>%
      dplyr::filter(!is.na(!!sym(rank_metric))) %>%
      dplyr::arrange(dplyr::desc(!!sym(rank_metric)))

    gene_list <- de_res_ordered %>% dplyr::pull(!!sym(rank_metric))
    names(gene_list) <- de_res_ordered %>% dplyr::pull(!!sym(gene_col))

    # Drop duplicated gene names (fgsea requires a unique named vector).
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


# =============================================================================
# Internal helper: build a lollipop plot from fgsea results
# =============================================================================

#' Build a lollipop plot from fgsea results
#'
#' Internal helper used by `RunFgseaDE()` (and callable directly for
#' re-plotting). Builds the lollipop plot and computes appropriately scaled
#' PDF/PNG dimensions based on the number of pathways plotted and the length
#' of their labels.
#'
#' @param fgsea_res Data frame returned by `run_fgsea()` (must already have
#'   `prettyname` and `database` columns).
#' @param plot_title Character. Plot title.
#' @param group1,group2 Character or NULL. If supplied, adds a colored
#'   annotation to the title indicating which group each direction of NES
#'   is enriched in (group1 = positive NES, group2 = negative NES), using
#'   the same orange/blue palette as the volcano plots.
#' @param top_n Integer or NULL. If supplied, keeps only the top `top_n`
#'   pathways by NES in each direction. NULL (default) keeps all.
#' @param text_size Numeric. Base text size. Default 11.
#' @param label_wrap Integer. Character width to wrap pathway labels at.
#'   Default 60.
#'
#' @return A list with `plot` (ggplot object), `height`, and `width`
#'   (inches, for use with `plot_pdf_and_png()`).
#'
#' @keywords internal
.make_lollipop <- function(
    fgsea_res,
    plot_title,
    group1 = NULL,
    group2 = NULL,
    top_n = NULL,
    text_size = 11,
    label_wrap = 60
) {

  library(ggtext)

  plot_data <- fgsea_res

  if (!is.null(top_n)) {
    plot_data <- dplyr::bind_rows(
      plot_data %>% dplyr::filter(NES > 0) %>% dplyr::slice_max(order_by = NES, n = top_n),
      plot_data %>% dplyr::filter(NES < 0) %>% dplyr::slice_min(order_by = NES, n = top_n)
    )
  }

  n_path <- nrow(plot_data)

  if (n_path == 0) {
    return(NULL)
  }

  label_width <- max(nchar(plot_data$prettyname), na.rm = TRUE)

  # --------------------------------------------------------------------------
  # Auto-scaled dimensions based on number of pathways / label length
  # --------------------------------------------------------------------------

  height <- max(3, (0.1364 * n_path) + 2.1)
  width  <- max(6, (0.125 * label_width) + 3.5)

  right_margin <- ifelse(width < 7, 2, 1)

  lolli <- ggplot(
      plot_data,
      aes(x = reorder(prettyname, -NES), y = NES)
    ) +
    geom_segment(aes(
      x = reorder(prettyname, -NES),
      xend = reorder(prettyname, -NES),
      y = 0, yend = NES,
      color = padj
    )) +
    geom_point(aes(color = padj, size = size)) +
    scale_color_viridis_c(
      limits = c(0, 0.05),
      direction = 1,
      option = "turbo",
      end = 0.9, begin = 0.25
    ) +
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

  # Title, optionally annotated with group1 (orange, NES > 0) / group2
  # (blue, NES < 0) to match the volcano plot color scheme.
  if (!is.null(group1) && !is.null(group2)) {

    lolli <- lolli + labs(
      title = paste0(
        plot_title, "<br>",
        "<span style='color:#e16a3b;'>Enriched in ", group1, "</span> | ",
        "<span style='color:#308fc6;'>Enriched in ", group2, "</span>"
      )
    )

  } else {

    lolli <- lolli + labs(title = plot_title)
  }

  list(plot = lolli, height = height, width = width)
}


#' Run fgsea and generate lollipop plots across cell types and comparisons
#'
#' Takes the output of `RunPairwiseDE()` (or any compatible combined DE
#' results data frame) and runs `fgsea::fgsea()` for every cell type /
#' comparison combination, writing raw and filtered pathway tables plus
#' "all pathways" and "top N" lollipop plots for each.
#'
#' Expects `de_results` to contain (at minimum) columns matching
#' `rank_metric`, `gene_col`, and the grouping columns `cell_type`,
#' `comparison`, `group1`, `group2` — i.e. the structure produced by
#' `RunPairwiseDE()$combined`.
#'
#' For each cell type/comparison combination, output is written to:
#'
#'   output_prefix/
#'     comparison/
#'       cell_type/
#'         comparison__cell_type__pathway_name__fgsea_raw.tsv[.xlsx]
#'         comparison__cell_type__pathway_name__fgsea_filtered.tsv[.xlsx]
#'         comparison__cell_type__pathway_name__lollipop_all.pdf/.png
#'         comparison__cell_type__pathway_name__lollipop_top{N}.pdf/.png
#'
#' @param de_results Either the list returned by `RunPairwiseDE()` (its
#'   `$combined` element is used), or a combined data frame directly.
#' @param pathways Named list of gene sets, e.g. from `get_msigdb_pathways()`.
#' @param pathway_name Character. Short label for the gene set collection
#'   (e.g. "hallmark", "gobp"), used in filenames/titles.
#' @param output_prefix Character. Root output directory.
#' @param rank_metric Character. DE column used to rank genes for fgsea.
#'   Default "avg_log2FC".
#' @param gene_col Character. DE column containing gene symbols. Default "gene".
#' @param min_size,max_size Passed to `fgsea::fgsea()`. Defaults 30 / 500.
#' @param padj_thresh Numeric. Adjusted p-value cutoff for filtering
#'   significant pathways. Default 0.05.
#' @param top_n Integer. Number of top pathways per direction shown in the
#'   "top N" plot. Default 10.
#' @param write_tsv,write_xlsx Logical. Which table formats to write.
#'   Defaults TRUE.
#' @param make_plots Logical. Whether to generate lollipop plots. Default TRUE.
#' @param plot_height,plot_width Numeric or NULL. Fixed plot dimensions in
#'   inches. If NULL (default), dimensions are auto-scaled per plot based on
#'   the number of pathways and label length.
#' @param plot_res Numeric. PNG resolution (dpi). Default 600.
#' @param verbose Logical. Whether to print progress messages. Default TRUE.
#'
#' @return A list containing:
#'   \describe{
#'     \item{combined}{A data frame of all significant fgsea results across
#'     all cell type/comparison combinations.}
#'     \item{by_comparison}{A named list of individual fgsea result data
#'     frames, one per cell type/comparison combination.}
#'   }
#'
#' @export
RunFgseaDE <- function(
    de_results,
    pathways,
    pathway_name,
    output_prefix,
    rank_metric = "avg_log2FC",
    gene_col = "gene",
    min_size = 30,
    max_size = 500,
    padj_thresh = 0.05,
    top_n = 10,
    write_tsv = TRUE,
    write_xlsx = TRUE,
    make_plots = TRUE,
    plot_height = NULL,
    plot_width = NULL,
    plot_res = 600,
    verbose = TRUE
) {

  # ==========================================================================
  # Validation / input normalization
  # ==========================================================================

  if (is.list(de_results) && !is.data.frame(de_results) && "combined" %in% names(de_results)) {
    de_results <- de_results$combined
  }

  if (!is.data.frame(de_results) || nrow(de_results) == 0) {
    stop("'de_results' must be a non-empty data frame (or a RunPairwiseDE() list).")
  }

  required_cols <- c("cell_type", "comparison", "group1", "group2", rank_metric, gene_col)

  missing_cols <- setdiff(required_cols, colnames(de_results))

  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        "'de_results' is missing required column(s): %s",
        paste(missing_cols, collapse = ", ")
      )
    )
  }

  if (missing(output_prefix) || is.null(output_prefix) || !nzchar(output_prefix)) {
    stop("'output_prefix' must be supplied.")
  }

  dir.create(output_prefix, recursive = TRUE, showWarnings = FALSE)

  log_message(
    sprintf("fgsea output directory: %s", normalizePath(output_prefix, mustWork = FALSE)),
    level = "START"
  )

  # ==========================================================================
  # Identify cell type / comparison groups
  # ==========================================================================

  groups <- de_results %>%
    dplyr::distinct(cell_type, comparison, group1, group2)

  log_message(
    sprintf("Running fgsea (%s) across %d cell type/comparison groups.", pathway_name, nrow(groups)),
    level = "START"
  )

  results_list <- list()

  n_run <- 0
  n_skipped <- 0
  n_failed <- 0

  t0 <- Sys.time()

  # ==========================================================================
  # Main loop
  # ==========================================================================

  for (i in seq_len(nrow(groups))) {

    ct        <- groups$cell_type[i]
    comp_name <- groups$comparison[i]
    group1    <- groups$group1[i]
    group2    <- groups$group2[i]

    log_message(sprintf("Running fgsea: %s / %s", ct, comp_name), level = "INFO")

    de_sub <- de_results %>%
      dplyr::filter(cell_type == ct, comparison == comp_name)

    file_prefix <- paste(comp_name, ct, pathway_name, sep = "__")
    out_dir <- file.path(output_prefix, comp_name, ct)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    # --------------------------------------------------------------------------
    # Run fgsea
    # --------------------------------------------------------------------------

    fgsea_res <- run_fgsea(
      de_res = de_sub,
      rank_metric = rank_metric,
      gene_col = gene_col,
      pathways = pathways,
      min_size = min_size,
      max_size = max_size,
      padj_thresh = padj_thresh,
      verbose = verbose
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

    log_message(
      sprintf("%s / %s: %d significant pathways.", ct, comp_name, nrow(fgsea_res)),
      level = "DONE"
    )

    # --------------------------------------------------------------------------
    # Write results table
    # --------------------------------------------------------------------------

    if (write_tsv || write_xlsx) {

      write_table(
        fgsea_res %>% dplyr::select(-prettyname),
        filename = file.path(out_dir, paste0(file_prefix, "__fgsea_results")),
        tsv = write_tsv,
        xlsx = write_xlsx,
        log = verbose
      )
    }

    # --------------------------------------------------------------------------
    # Lollipop plots
    # --------------------------------------------------------------------------

    if (make_plots) {

      plot_title <- sprintf("%s: %s", ct, gsub("_", " ", comp_name))

      # "All pathways" plot -----------------------------------------------------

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
          res = plot_res,
          log = verbose
        )
      }

      # "Top N" plot -------------------------------------------------------------

      log_message(sprintf("Building lollipop plot (top %d): %s / %s", top_n, ct, comp_name), level = "PLOT")

      lolli_top <- tryCatch({
        .make_lollipop(
          fgsea_res,
          plot_title = plot_title,
          group1 = group1,
          group2 = group2,
          top_n = top_n
        )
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
          res = plot_res,
          log = verbose
        )
      }
    }
  }

  # ==========================================================================
  # Combine + summarize
  # ==========================================================================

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

#' Load a saved fgsea results table and rebuild its lollipop plot(s)
#'
#' Reads an `fgsea_results` table written by `RunFgseaDE()` back from disk
#' and rebuilds the lollipop plot from it, without needing to re-run
#' `fgsea::fgsea()`. Useful for tweaking `top_n`, thresholds, or plot styling
#' after the fact.
#'
#' Expects the folder layout created by `RunFgseaDE()`:
#'
#'   output_prefix/comparison/cell_type/comparison__cell_type__pathway_name__fgsea_results.tsv
#'
#' @param output_prefix Character. Same root directory passed to `RunFgseaDE()`.
#' @param comparison Character. Comparison folder name, e.g. "disease1_vs_control".
#' @param cell_type Character. Cell type folder name, e.g. "Tcell".
#' @param pathway_name Character. Same `pathway_name` used in `RunFgseaDE()`,
#'   e.g. "hallmark".
#' @param format Character. "tsv" or "xlsx". Default "tsv".
#' @param plot_title Character or NULL. Plot title. If NULL (default),
#'   built as "cell_type: comparison" (with underscores replaced by spaces),
#'   matching `RunFgseaDE()`'s default.
#' @param top_n Integer or NULL. If supplied, keeps only the top `top_n`
#'   pathways per direction (NES). NULL (default) plots all pathways.
#' @param padj_thresh Numeric or NULL. If supplied, re-filters the loaded
#'   table to `padj < padj_thresh` before plotting (useful for tightening
#'   the threshold without re-running fgsea; loosening it won't recover
#'   pathways that were already filtered out when `RunFgseaDE()` ran).
#' @param text_size,label_wrap Passed to `.make_lollipop()`.
#' @param save Logical. If TRUE, saves the plot via `plot_pdf_and_png()`.
#'   Default FALSE.
#' @param filename Character or NULL. Output path without extension, used
#'   if `save = TRUE`. If NULL, defaults to overwriting the existing
#'   lollipop plot in the same folder (`..._lollipop_all` or
#'   `..._lollipop_top{N}` depending on `top_n`).
#' @param height,width Numeric or NULL. Fixed plot dimensions in inches.
#'   If NULL (default), auto-scaled based on the (possibly re-filtered /
#'   top_n-limited) data, same as in `RunFgseaDE()`.
#' @param res Numeric. PNG resolution (dpi). Default 600.
#'
#' @return A ggplot object (also saved to disk if `save = TRUE`).
#'
#' @examples
#' \dontrun{
#' # quick re-plot, top 15 pathways per direction, no save
#' p <- LoadAndPlotFgsea(
#'   output_prefix = "results/fgsea",
#'   comparison    = "disease1_vs_control",
#'   cell_type     = "Tcell",
#'   pathway_name  = "hallmark",
#'   top_n         = 15
#' )
#'
#' # tighten padj threshold and overwrite the saved "all" plot
#' LoadAndPlotFgsea(
#'   output_prefix = "results/fgsea",
#'   comparison    = "disease1_vs_control",
#'   cell_type     = "Tcell",
#'   pathway_name  = "hallmark",
#'   padj_thresh   = 0.01,
#'   save          = TRUE
#' )
#' }
#'
#' @export
LoadAndPlotFgsea <- function(
    output_prefix,
    comparison,
    cell_type,
    pathway_name,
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
    res = 600
) {

  format <- match.arg(format)

  file_prefix <- paste(comparison, cell_type, pathway_name, sep = "__")

  in_dir <- file.path(output_prefix, comparison, cell_type)

  in_file <- file.path(
    in_dir,
    sprintf("%s__fgsea_results.%s", file_prefix, format)
  )

  if (!file.exists(in_file)) {
    stop(sprintf("File not found: %s", in_file))
  }

  fgsea_res <- if (format == "tsv") {
    readr::read_tsv(in_file, show_col_types = FALSE)
  } else {
    openxlsx::read.xlsx(in_file)
  }

  fgsea_res <- as.data.frame(fgsea_res)

  # `prettyname` is dropped before writing in RunFgseaDE() (it's derived
  # from `shortname`) — reconstruct it here since .make_lollipop() needs it.
  if (!"prettyname" %in% colnames(fgsea_res)) {

    if (!"shortname" %in% colnames(fgsea_res)) {
      stop("Loaded table is missing both 'prettyname' and 'shortname' columns.")
    }

    fgsea_res$prettyname <- gsub("_", " ", fgsea_res$shortname)
  }

  if (nrow(fgsea_res) == 0) {
    stop(sprintf("No pathways found in: %s", in_file))
  }

  # Optionally re-tighten the significance threshold.
  if (!is.null(padj_thresh)) {

    fgsea_res <- fgsea_res %>% dplyr::filter(padj < padj_thresh)

    if (nrow(fgsea_res) == 0) {
      stop(
        sprintf(
          "No pathways remain after filtering to padj < %.3g.",
          padj_thresh
        )
      )
    }
  }

  # group1/group2 were written as columns by RunFgseaDE(); fall back to
  # parsing the comparison name ("higher_vs_lower") if they're missing.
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

  if (is.null(lolli)) {
    stop("No pathways available to plot after filtering.")
  }

  if (save) {

    if (is.null(filename)) {

      suffix <- if (is.null(top_n)) "lollipop_all" else paste0("lollipop_top", top_n)

      filename <- file.path(in_dir, paste0(file_prefix, "__", suffix))
    }

    plot_pdf_and_png(
      plot = lolli$plot,
      filename = filename,
      h = if (!is.null(height)) height else lolli$height,
      w = if (!is.null(width))  width  else lolli$width,
      res = res
    )
  }

  lolli$plot
}

library(msigdbr)
hallmark <- get_msigdb_pathways(category = "H")

# Quick look with a different top_n, no files touched
p <- LoadAndPlotFgsea(
  output_prefix = "results/fgsea",
  comparison    = "disease1_vs_control",
  cell_type     = "Tcell",
  pathway_name  = "hallmark",
  top_n         = 15
)
p

# Happy with it -> overwrite the saved top15 plot on disk
LoadAndPlotFgsea(
  output_prefix = "results/fgsea",
  comparison    = "disease1_vs_control",
  cell_type     = "Tcell",
  pathway_name  = "hallmark",
  top_n         = 15,
  save          = TRUE
)