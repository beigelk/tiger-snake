###############################################################################
# File:     fgsea.R
# Purpose:  MSigDB gene sets, fgsea on DE results and lollipop plots
#
# Description:
#   From utils/de_and_fgsea.R. RunFgseaDE() ranks each DE table (by
#   sign(log2FC) * -log10(p)) and runs fgsea against get_msigdb_pathways();
#   LoadAndPlotFgsea() and list_fgsea_results() work from the files on disk.
#
#   Every argument that used to default to a CFG list field is now an
#   explicit argument (required where it was a path or column, the old CFG
#   value otherwise). log_message(), write_table() and plot_pdf_and_png()
#   come from snake-core (core/R), loaded by snake_init().
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "fgsea.R"))
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggtext)
})

# =============================================================================
# fgsea pathway analysis + lollipop plotting
# =============================================================================

#' Retrieve MSigDB gene sets formatted for fgsea
#'
#' @param species,category,subcategory msigdbr species and collection ("H",
#'   "C2" with "CP:KEGG", "C5" with "GO:BP", ...).
#' @param gmt Optional GMT file; when given, msigdbr is not used.
#' @param cache_dir Folder for msigdbr's gene-set download (msigdbr >= 26
#'   downloads MSigDB once from Zenodo and caches it under
#'   <cache_dir>/R/msigdbr). envs/create_module_envs.sh fills the default
#'   folder, so jobs on nodes without internet find it there. NULL keeps
#'   R's default cache (under ~/.cache).
#' @return Named list of gene vectors.
#' @export
get_msigdb_pathways <- function(
    species = "Homo sapiens", category = "H", subcategory = NULL, gmt = NULL, cache_dir = NULL
) {

  # A GMT file (e.g. downloaded once from MSigDB) avoids any download at run time
  if (!is.null(gmt)) {
    pathways <- fgsea::gmtPathways(gmt)
    log_message(sprintf("Read %d pathways from %s", length(pathways), gmt), level = "INFO")
    return(pathways)
  }

  if (!requireNamespace("msigdbr", quietly = TRUE)) stop("The 'msigdbr' package is required.")
  if (!is.null(cache_dir) && nzchar(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    Sys.setenv(R_USER_CACHE_DIR = normalizePath(cache_dir))
    log_message(sprintf("msigdbr gene-set cache: %s", tools::R_user_dir("msigdbr", "cache")), level = "INFO")
  }

  msig_df <- tryCatch({
    # msigdbr >= 10 renamed category/subcategory to collection/subcollection
    if (utils::packageVersion("msigdbr") >= "10.0.0") {
      msigdbr::msigdbr(species = species, collection = category, subcollection = subcategory)
    } else {
      msigdbr::msigdbr(species = species, category = category, subcategory = subcategory)
    }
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
          caption = paste0("fgsea results for ", file_prefix, ": normalized enrichment score of all significant gene sets; point size shows set size, colour shows adjusted p-value."),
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
          caption = paste0("fgsea results for ", file_prefix, ": top ", top_n, " gene sets per direction by normalized enrichment score."),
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

#' Load a saved fgsea results table and rebuild its lollipop plot
#'
#' Reads an `fgsea_results` table written by `RunFgseaDE()` back from disk
#' and rebuilds the lollipop plot -- no re-run of `fgsea()` required. A call
#' needs output_prefix, pathway_name, `comparison` and `cell_type`;
#' the thresholds have defaults.
#'
#' @export
LoadAndPlotFgsea <- function(
    comparison, cell_type,
    output_prefix,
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
      caption = paste0("fgsea lollipop plot (", basename(filename), "): normalized enrichment score per gene set."),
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
    output_prefix, pathway_name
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
