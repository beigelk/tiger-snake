# =============================================================================
# clusterProfiler PIPELINE (ORA + GSEA)
#
# Run this AFTER DE_fgsea_pipeline.R in the same session -- it reuses CFG,
# log_message(), plot_pdf_and_png(), write_table(), and the DE results
# object returned by RunDE() / RunPairwiseDE().
#
# Usage:
#   source("DE_fgsea_pipeline.R")
#   source("clusterProfiler_pipeline.R")
#
#   CFG$seurat_obj <- my_seurat
#   de_results <- RunDE()
#
#   ora_results  <- RunClusterProfilerORA(de_results)
#   gsea_results <- RunClusterProfilerGSEA(de_results)
# =============================================================================

library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)   # swap for the appropriate OrgDb if not human
library(forcats)


# =============================================================================
# CONFIG ADDITIONS -- appended to the existing CFG list from
# DE_fgsea_pipeline.R. Edit these, not the code below.
# =============================================================================

CFG$cp_output_prefix <- "results/clusterProfiler"

CFG$cp_orgdb    <- org.Hs.eg.db   # OrgDb for the organism, e.g. org.Mm.eg.db for mouse
CFG$cp_keytype  <- "SYMBOL"       # matches CFG$label_col ("gene") values
CFG$cp_ont      <- "BP"           # "BP", "MF", "CC", or "ALL"

CFG$cp_ora_padj_thresh <- 0.05    # padj cutoff used to build the ORA gene list
CFG$cp_ora_pvalue_cutoff <- 0.05  # pvalueCutoff passed to enrichGO()
CFG$cp_ora_simplify <- TRUE       # collapse redundant GO terms via simplify()
CFG$cp_ora_simplify_cutoff <- 0.7 # semantic similarity cutoff for simplify()

CFG$cp_gsea_seed <- 123
CFG$cp_gsea_pvalue_cutoff <- 0.05

CFG$cp_show_n <- 20     # categories shown in dotplot / lollipop
CFG$cp_res    <- 600    # PNG resolution


# =============================================================================
# Over-representation analysis (ORA)
# =============================================================================

#' Run GO over-representation analysis on one gene set
#'
#' Thin wrapper around `clusterProfiler::enrichGO()` with optional
#' redundancy reduction via `simplify()`, matching the parameters and
#' defaults used across the rest of this pipeline.
#'
#' @param genes Character vector of gene identifiers (matching `keytype`)
#'   considered "significant" -- typically the `label_col` values from a
#'   filtered DE results table.
#' @param universe Character vector of gene identifiers used as the
#'   background ("universe"). Typically every gene tested in the DE
#'   comparison (before filtering), not just the full genome.
#' @param orgdb An `OrgDb` object, e.g. `org.Hs.eg.db`.
#' @param keytype Character. Gene ID type in `genes`/`universe` (e.g.
#'   "SYMBOL", "ENSEMBL", "ENTREZID"). Default "SYMBOL".
#' @param ont Character. "BP", "MF", "CC", or "ALL". Default "BP".
#' @param pvalue_cutoff Numeric. Passed to `enrichGO()`. Default 0.05.
#' @param simplify Logical. Whether to reduce redundant GO terms via
#'   `clusterProfiler::simplify()`. Default TRUE.
#' @param simplify_cutoff Numeric. Semantic similarity cutoff for
#'   `simplify()`; terms above this similarity are collapsed. Default 0.7.
#' @param verbose Logical. Whether to log progress. Default TRUE.
#'
#' @return An `enrichResult` object, or `NULL` if the run failed or found
#'   no genes to test.
#'
#' @export
run_ora_go <- function(
    genes, universe, orgdb, keytype = "SYMBOL", ont = "BP",
    pvalue_cutoff = 0.05, simplify = TRUE, simplify_cutoff = 0.7,
    verbose = TRUE
) {

  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("The 'clusterProfiler' package is required.")
  }

  genes <- unique(genes[!is.na(genes) & nzchar(genes)])

  if (length(genes) == 0) {
    log_message("No genes supplied for ORA -- skipping.", level = "WARN")
    return(NULL)
  }

  tryCatch({

    ego <- clusterProfiler::enrichGO(
      gene = genes,
      OrgDb = orgdb,
      keyType = keytype,
      ont = ont,
      universe = universe,
      pvalueCutoff = pvalue_cutoff
    )

    if (is.null(ego) || nrow(ego) == 0) {
      if (isTRUE(verbose)) {
        log_message(sprintf("ORA: 0 enriched terms for %d input genes.", length(genes)), level = "WARN")
      }
      return(ego)
    }

    if (isTRUE(verbose)) {
      log_message(sprintf("ORA: %d enriched terms found (%d input genes).", nrow(ego), length(genes)), level = "INFO")
    }

    if (isTRUE(simplify) && ont != "ALL") {

      ego_simplified <- tryCatch({
        clusterProfiler::simplify(ego, cutoff = simplify_cutoff)
      }, error = function(e) {
        log_message(sprintf("simplify() failed, keeping unsimplified result: %s", conditionMessage(e)), level = "WARN")
        ego
      })

      if (isTRUE(verbose)) {
        log_message(sprintf("ORA: reduced to %d terms after simplify().", nrow(ego_simplified)), level = "INFO")
      }

      return(ego_simplified)
    }

    ego

  }, error = function(e) {

    log_message(sprintf("ORA failed: %s", conditionMessage(e)), level = "ERROR")
    NULL
  })
}


#' Internal helper: build a dotplot + lollipop plot pair from an ORA result
#' @keywords internal
.make_ora_plots <- function(ego, plot_title, show_n = 20) {

  if (is.null(ego) || nrow(ego) == 0) return(NULL)

  n_show <- min(show_n, nrow(ego))

  # --- Dotplot (clusterProfiler/enrichplot built-in) ------------------------

  dot <- enrichplot::dotplot(ego, showCategory = n_show, font.size = 10, label_format = 70) +
    scale_size_continuous(range = c(1, 7)) +
    theme_minimal() +
    ggtitle(plot_title)

  # --- Lollipop (ggplot2 built directly on the enrichResult, same style as
  #     the fgsea lollipop plots elsewhere in this pipeline) ----------------

  plot_df <- as.data.frame(ego) %>%
    dplyr::slice_min(order_by = p.adjust, n = n_show)

  # GeneRatio comes back as "k/n" -- convert to numeric for plotting.
  plot_df <- plot_df %>%
    dplyr::mutate(
      GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    )

  n_terms <- nrow(plot_df)
  label_width <- max(nchar(plot_df$Description), na.rm = TRUE)

  height <- max(3, (0.1364 * n_terms) + 2.1)
  width  <- max(6, (0.125 * label_width) + 3.5)

  lolli <- plot_df %>%
    ggplot(aes(GeneRatioNum, forcats::fct_reorder(Description, GeneRatioNum))) +
    geom_segment(aes(xend = 0, yend = Description)) +
    geom_point(aes(color = p.adjust, size = Count)) +
    scale_color_viridis_c(guide = guide_colorbar(reverse = TRUE)) +
    scale_size_continuous(range = c(1, 7)) +
    theme_minimal() +
    xlab("Gene Ratio") +
    ylab(NULL) +
    ggtitle(plot_title)

  list(dotplot = dot, lollipop = lolli, height = height, width = width)
}


#' Run GO ORA across cell types and comparisons, for up- and down-regulated
#' genes separately
#'
#' Takes DE results (from `RunPairwiseDE()`/`RunDE()`) and, for every cell
#' type/comparison combination, runs `enrichGO()` twice: once on genes
#' up in group1 (positive log2FC) and once on genes up in group2 (negative
#' log2FC), using all tested genes in that comparison as the background
#' universe.
#'
#' Output mirrors the folder structure used by `RunPairwiseDE()`/
#' `RunFgseaDE()`:
#'
#'   output_prefix/
#'     comparison/
#'       cell_type/
#'         comparison__cell_type__GO{ont}_up__results.tsv[.xlsx]
#'         comparison__cell_type__GO{ont}_up__dotplot.pdf/.png
#'         comparison__cell_type__GO{ont}_up__lollipop.pdf/.png
#'         comparison__cell_type__GO{ont}_down__... (same, for down-regulated)
#'
#' @param de_results Either the list returned by `RunPairwiseDE()` (its
#'   `$combined` element is used) or a combined data frame directly.
#' @param orgdb,keytype,ont,pvalue_cutoff,simplify,simplify_cutoff Passed to
#'   `run_ora_go()`.
#' @param output_prefix Character. Root output directory.
#' @param log2fc_col,padj_col,gene_col Column names in `de_results`.
#' @param filter_log2fc,padj_thresh Thresholds used to define "significant"
#'   up/down gene sets for ORA input (independent of the universe, which
#'   always uses every tested gene).
#' @param write_tsv,write_xlsx Logical. Which table formats to write.
#' @param make_plots Logical. Whether to generate dotplot/lollipop figures.
#' @param show_n Integer. Number of top terms shown per plot. Default 20.
#' @param res Numeric. PNG resolution. Default 600.
#' @param verbose Logical. Whether to print progress messages. Default TRUE.
#'
#' @return A list with `combined` (data frame of all ORA results, across
#'   directions/comparisons/cell types) and `by_comparison` (named list,
#'   one `enrichResult`-derived data frame per cell type/comparison/direction).
#'
#' @export
RunClusterProfilerORA <- function(
    de_results,
    orgdb = CFG$cp_orgdb, keytype = CFG$cp_keytype, ont = CFG$cp_ont,
    output_prefix = CFG$cp_output_prefix,
    log2fc_col = CFG$log2fc_col, padj_col = CFG$padj_col, gene_col = CFG$label_col,
    filter_log2fc = CFG$filter_log2fc, padj_thresh = CFG$cp_ora_padj_thresh,
    pvalue_cutoff = CFG$cp_ora_pvalue_cutoff,
    simplify = CFG$cp_ora_simplify, simplify_cutoff = CFG$cp_ora_simplify_cutoff,
    write_tsv = TRUE, write_xlsx = TRUE, make_plots = TRUE,
    show_n = CFG$cp_show_n, res = CFG$cp_res,
    verbose = CFG$verbose
) {

  if (is.list(de_results) && !is.data.frame(de_results) && "combined" %in% names(de_results)) {
    de_results <- de_results$combined
  }

  if (!is.data.frame(de_results) || nrow(de_results) == 0) {
    stop("'de_results' must be a non-empty data frame (or a RunPairwiseDE() list).")
  }

  required_cols <- c("cell_type", "comparison", "group1", "group2", log2fc_col, padj_col, gene_col)
  missing_cols <- setdiff(required_cols, colnames(de_results))

  if (length(missing_cols) > 0) {
    stop(sprintf("'de_results' is missing required column(s): %s", paste(missing_cols, collapse = ", ")))
  }

  dir.create(output_prefix, recursive = TRUE, showWarnings = FALSE)

  log_message(sprintf("ORA output directory: %s", normalizePath(output_prefix, mustWork = FALSE)), level = "START")

  groups <- de_results %>% dplyr::distinct(cell_type, comparison, group1, group2)

  log_message(sprintf("Running GO ORA (%s) across %d cell type/comparison groups.", ont, nrow(groups)), level = "START")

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

    de_sub <- de_results %>% dplyr::filter(cell_type == ct, comparison == comp_name)

    universe <- unique(de_sub[[gene_col]])

    up_genes <- de_sub %>%
      dplyr::filter(!is.na(!!sym(padj_col)), !is.na(!!sym(log2fc_col)),
                    !!sym(log2fc_col) > filter_log2fc, !!sym(padj_col) < padj_thresh) %>%
      dplyr::pull(!!sym(gene_col))

    down_genes <- de_sub %>%
      dplyr::filter(!is.na(!!sym(padj_col)), !is.na(!!sym(log2fc_col)),
                    !!sym(log2fc_col) < -filter_log2fc, !!sym(padj_col) < padj_thresh) %>%
      dplyr::pull(!!sym(gene_col))

    out_dir <- file.path(output_prefix, comp_name, ct)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    for (direction in c("up", "down")) {

      genes <- if (direction == "up") up_genes else down_genes
      enriched_in <- if (direction == "up") group1 else group2

      log_message(
        sprintf("Running ORA: %s / %s / %s (%d genes, enriched in %s)", ct, comp_name, direction, length(genes), enriched_in),
        level = "INFO"
      )

      if (length(genes) == 0) {
        log_message(sprintf("Skipping %s / %s / %s: no genes pass threshold.", ct, comp_name, direction), level = "WARN")
        n_skipped <- n_skipped + 1
        next
      }

      ego <- run_ora_go(
        genes = genes, universe = universe, orgdb = orgdb, keytype = keytype, ont = ont,
        pvalue_cutoff = pvalue_cutoff, simplify = simplify, simplify_cutoff = simplify_cutoff,
        verbose = verbose
      )

      if (is.null(ego)) {
        n_failed <- n_failed + 1
        next
      }

      ego_df <- as.data.frame(ego)

      if (nrow(ego_df) == 0) {
        n_skipped <- n_skipped + 1
        next
      }

      ego_df$cell_type   <- ct
      ego_df$comparison  <- comp_name
      ego_df$direction   <- direction
      ego_df$enriched_in <- enriched_in
      ego_df$ontology    <- ont

      key <- paste(ct, comp_name, direction, sep = "__")
      results_list[[key]] <- ego_df
      n_run <- n_run + 1

      log_message(sprintf("%s / %s / %s: %d enriched GO terms.", ct, comp_name, direction, nrow(ego_df)), level = "DONE")

      file_prefix <- paste(comp_name, ct, sprintf("GO%s_%s", ont, direction), sep = "__")

      if (write_tsv || write_xlsx) {
        write_table(
          ego_df,
          filename = file.path(out_dir, paste0(file_prefix, "__results")),
          tsv = write_tsv, xlsx = write_xlsx, log = verbose
        )
      }

      if (make_plots) {

        log_message(sprintf("Building ORA plots: %s / %s / %s", ct, comp_name, direction), level = "PLOT")

        plot_title <- sprintf(
          "%s: %s (%s, enriched in %s)",
          ct, gsub("_", " ", comp_name), direction, enriched_in
        )

        ora_plots <- tryCatch({
          .make_ora_plots(ego, plot_title = plot_title, show_n = show_n)
        }, error = function(e) {
          log_message(sprintf("ORA plot failed for %s / %s / %s: %s", ct, comp_name, direction, conditionMessage(e)), level = "ERROR")
          NULL
        })

        if (!is.null(ora_plots)) {

          plot_pdf_and_png(
            plot = ora_plots$dotplot,
            filename = file.path(out_dir, paste0(file_prefix, "__dotplot")),
            h = ora_plots$height, w = ora_plots$width, res = res, log = verbose
          )

          plot_pdf_and_png(
            plot = ora_plots$lollipop,
            filename = file.path(out_dir, paste0(file_prefix, "__lollipop")),
            h = ora_plots$height, w = ora_plots$width, res = res, log = verbose
          )
        }
      }
    }
  }

  combined_results <- if (length(results_list) > 0) do.call(rbind, results_list) else data.frame()

  elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)

  log_message(
    sprintf(
      "Finished GO ORA (%s): %d completed, %d skipped, %d failed, in %s seconds.",
      ont, n_run, n_skipped, n_failed, elapsed
    ),
    level = "DONE"
  )

  invisible(list(combined = combined_results, by_comparison = results_list))
}


# =============================================================================
# GSEA
# =============================================================================

#' Run GO GSEA on one ranked gene list
#'
#' Thin wrapper around `clusterProfiler::gseGO()`.
#'
#' @param ranked_genes A named numeric vector, sorted decreasing, with gene
#'   identifiers as names and the ranking metric (e.g. log2FC) as values.
#' @param orgdb An `OrgDb` object, e.g. `org.Hs.eg.db`.
#' @param keytype Character. Gene ID type. Default "SYMBOL".
#' @param ont Character. "BP", "MF", "CC", or "ALL". Default "BP".
#' @param pvalue_cutoff Numeric. Passed to `gseGO()`. Default 0.05.
#' @param seed Integer. Set before `gseGO()` for reproducibility. Default 123.
#' @param verbose Logical. Whether to log progress. Default TRUE.
#'
#' @return A `gseaResult` object, or `NULL` on failure.
#'
#' @export
run_gsea_go <- function(
    ranked_genes, orgdb, keytype = "SYMBOL", ont = "BP",
    pvalue_cutoff = 0.05, seed = 123, verbose = TRUE
) {

  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("The 'clusterProfiler' package is required.")
  }

  if (length(ranked_genes) == 0) {
    log_message("No ranked genes supplied for GSEA -- skipping.", level = "WARN")
    return(NULL)
  }

  tryCatch({

    set.seed(seed)

    gsea_res <- clusterProfiler::gseGO(
      geneList = ranked_genes,
      OrgDb = orgdb,
      keyType = keytype,
      ont = ont,
      pvalueCutoff = pvalue_cutoff,
      seed = TRUE
    )

    if (isTRUE(verbose)) {
      n_terms <- if (is.null(gsea_res)) 0 else nrow(gsea_res)
      log_message(sprintf("GSEA: %d significant GO terms (%d ranked genes).", n_terms, length(ranked_genes)), level = "INFO")
    }

    gsea_res

  }, error = function(e) {

    log_message(sprintf("GSEA failed: %s", conditionMessage(e)), level = "ERROR")
    NULL
  })
}


#' Internal helper: build a barplot from a GSEA result
#' @keywords internal
.make_gsea_barplot <- function(gsea_df, plot_title, show_n = 20) {

  if (is.null(gsea_df) || nrow(gsea_df) == 0) return(NULL)

  plot_df <- dplyr::bind_rows(
    gsea_df %>% dplyr::filter(NES > 0) %>% dplyr::slice_max(order_by = NES, n = ceiling(show_n / 2)),
    gsea_df %>% dplyr::filter(NES < 0) %>% dplyr::slice_min(order_by = NES, n = floor(show_n / 2))
  )

  n_terms <- nrow(plot_df)
  label_width <- max(nchar(plot_df$Description), na.rm = TRUE)

  height <- max(3, (0.1364 * n_terms) + 2.1)
  width  <- max(6, (0.125 * label_width) + 3.5)

  bar <- plot_df %>%
    ggplot(aes(NES, forcats::fct_reorder(Description, NES), fill = qvalue)) +
    geom_col() +
    geom_vline(xintercept = 0, linetype = "dashed", color = "blue", linewidth = 1) +
    scale_fill_gradientn(
      colours = c("#b3eebe", "#46bac2", "#371ea3"),
      guide = guide_colorbar(reverse = TRUE)
    ) +
    scale_x_continuous(expand = c(0, 0)) +
    theme_bw() +
    xlab("Normalized Enrichment Score") +
    ylab(NULL) +
    ggtitle(plot_title)

  list(plot = bar, height = height, width = width)
}


#' Run GO GSEA across cell types and comparisons
#'
#' Takes DE results (from `RunPairwiseDE()`/`RunDE()`) and, for every cell
#' type/comparison combination, ranks genes by `rank_metric` and runs
#' `gseGO()`. Positive NES = enriched toward group1 (higher log2FC); negative
#' NES = enriched toward group2.
#'
#' Output mirrors the folder structure used elsewhere in this pipeline:
#'
#'   output_prefix/
#'     comparison/
#'       cell_type/
#'         comparison__cell_type__GO{ont}_gsea__results.tsv[.xlsx]
#'         comparison__cell_type__GO{ont}_gsea__barplot.pdf/.png
#'
#' @param de_results Either the list returned by `RunPairwiseDE()` (its
#'   `$combined` element is used) or a combined data frame directly.
#' @param orgdb,keytype,ont,pvalue_cutoff,seed Passed to `run_gsea_go()`.
#' @param output_prefix Character. Root output directory.
#' @param rank_metric,gene_col Columns in `de_results` used to build the
#'   ranked gene list.
#' @param write_tsv,write_xlsx Logical. Which table formats to write.
#' @param make_plots Logical. Whether to generate barplot figures.
#' @param show_n Integer. Number of top terms shown per plot (split evenly
#'   between positive/negative NES). Default 20.
#' @param res Numeric. PNG resolution. Default 600.
#' @param verbose Logical. Whether to print progress messages. Default TRUE.
#'
#' @return A list with `combined` (data frame of all GSEA results across
#'   comparisons/cell types) and `by_comparison` (named list, one data
#'   frame per cell type/comparison).
#'
#' @export
RunClusterProfilerGSEA <- function(
    de_results,
    orgdb = CFG$cp_orgdb, keytype = CFG$cp_keytype, ont = CFG$cp_ont,
    output_prefix = CFG$cp_output_prefix,
    rank_metric = CFG$log2fc_col, gene_col = CFG$label_col,
    pvalue_cutoff = CFG$cp_gsea_pvalue_cutoff, seed = CFG$cp_gsea_seed,
    write_tsv = TRUE, write_xlsx = TRUE, make_plots = TRUE,
    show_n = CFG$cp_show_n, res = CFG$cp_res,
    verbose = CFG$verbose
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

  dir.create(output_prefix, recursive = TRUE, showWarnings = FALSE)

  log_message(sprintf("GSEA output directory: %s", normalizePath(output_prefix, mustWork = FALSE)), level = "START")

  groups <- de_results %>% dplyr::distinct(cell_type, comparison, group1, group2)

  log_message(sprintf("Running GO GSEA (%s) across %d cell type/comparison groups.", ont, nrow(groups)), level = "START")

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

    log_message(sprintf("Running GSEA: %s / %s", ct, comp_name), level = "INFO")

    de_sub <- de_results %>%
      dplyr::filter(cell_type == ct, comparison == comp_name) %>%
      dplyr::filter(!is.na(!!sym(rank_metric))) %>%
      dplyr::arrange(dplyr::desc(!!sym(rank_metric)))

    ranked_genes <- de_sub %>% dplyr::pull(!!sym(rank_metric))
    names(ranked_genes) <- de_sub %>% dplyr::pull(!!sym(gene_col))
    ranked_genes <- ranked_genes[!duplicated(names(ranked_genes))]

    out_dir <- file.path(output_prefix, comp_name, ct)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    gsea_res <- run_gsea_go(
      ranked_genes = ranked_genes, orgdb = orgdb, keytype = keytype, ont = ont,
      pvalue_cutoff = pvalue_cutoff, seed = seed, verbose = verbose
    )

    if (is.null(gsea_res)) {
      n_failed <- n_failed + 1
      next
    }

    gsea_df <- as.data.frame(gsea_res)

    if (nrow(gsea_df) == 0) {
      log_message(sprintf("No significant GSEA terms for %s / %s.", ct, comp_name), level = "WARN")
      n_skipped <- n_skipped + 1
      next
    }

    gsea_df$cell_type  <- ct
    gsea_df$comparison <- comp_name
    gsea_df$group1     <- group1
    gsea_df$group2     <- group2
    gsea_df$ontology   <- ont

    key <- paste(ct, comp_name, sep = "__")
    results_list[[key]] <- gsea_df
    n_run <- n_run + 1

    log_message(sprintf("%s / %s: %d significant GO terms.", ct, comp_name, nrow(gsea_df)), level = "DONE")

    file_prefix <- paste(comp_name, ct, sprintf("GO%s_gsea", ont), sep = "__")

    if (write_tsv || write_xlsx) {
      write_table(
        gsea_df,
        filename = file.path(out_dir, paste0(file_prefix, "__results")),
        tsv = write_tsv, xlsx = write_xlsx, log = verbose
      )
    }

    if (make_plots) {

      log_message(sprintf("Building GSEA barplot: %s / %s", ct, comp_name), level = "PLOT")

      plot_title <- sprintf(
        "%s: %s (green: %s | purple: %s)",
        ct, gsub("_", " ", comp_name), group1, group2
      )

      bar_plot <- tryCatch({
        .make_gsea_barplot(gsea_df, plot_title = plot_title, show_n = show_n)
      }, error = function(e) {
        log_message(sprintf("GSEA barplot failed for %s / %s: %s", ct, comp_name, conditionMessage(e)), level = "ERROR")
        NULL
      })

      if (!is.null(bar_plot)) {
        plot_pdf_and_png(
          plot = bar_plot$plot,
          filename = file.path(out_dir, paste0(file_prefix, "__barplot")),
          h = bar_plot$height, w = bar_plot$width, res = res, log = verbose
        )
      }
    }
  }

  combined_results <- if (length(results_list) > 0) do.call(rbind, results_list) else data.frame()

  elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)

  log_message(
    sprintf(
      "Finished GO GSEA (%s): %d completed, %d skipped (no sig. terms), %d failed, in %s seconds.",
      ont, n_run, n_skipped, n_failed, elapsed
    ),
    level = "DONE"
  )

  invisible(list(combined = combined_results, by_comparison = results_list))
}


# =============================================================================
# Disk-based re-plotters (same pattern as LoadAndPlotVolcano / LoadAndPlotFgsea)
# =============================================================================

#' Load a saved ORA results table and rebuild its dotplot/lollipop plots
#'
#' Reads an ORA `results` table written by `RunClusterProfilerORA()` back
#' from disk and rebuilds its plots without re-running `enrichGO()`.
#'
#' @export
LoadAndPlotORA <- function(
    comparison, cell_type, direction = c("up", "down"),
    output_prefix = CFG$cp_output_prefix, ont = CFG$cp_ont,
    format = c("tsv", "xlsx"),
    plot_title = NULL, show_n = CFG$cp_show_n,
    save = FALSE, filename_prefix = NULL, height = NULL, width = NULL, res = CFG$cp_res
) {

  direction <- match.arg(direction)
  format <- match.arg(format)

  tag <- sprintf("GO%s_%s", ont, direction)
  file_prefix <- paste(comparison, cell_type, tag, sep = "__")
  in_dir <- file.path(output_prefix, comparison, cell_type)
  in_file <- file.path(in_dir, sprintf("%s__results.%s", file_prefix, format))

  if (!file.exists(in_file)) stop(sprintf("File not found: %s", in_file))

  ego_df <- if (format == "tsv") {
    readr::read_tsv(in_file, show_col_types = FALSE)
  } else {
    openxlsx::read.xlsx(in_file)
  }
  ego_df <- as.data.frame(ego_df)

  if (nrow(ego_df) == 0) stop(sprintf("No terms found in: %s", in_file))

  enriched_in <- if ("enriched_in" %in% colnames(ego_df)) unique(ego_df$enriched_in)[1] else NA

  if (is.null(plot_title)) {
    plot_title <- sprintf(
      "%s: %s (%s%s)",
      cell_type, gsub("_", " ", comparison), direction,
      if (!is.na(enriched_in)) sprintf(", enriched in %s", enriched_in) else ""
    )
  }

  n_show <- min(show_n, nrow(ego_df))

  plot_df <- ego_df %>%
    dplyr::slice_min(order_by = p.adjust, n = n_show) %>%
    dplyr::mutate(
      GeneRatioNum = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
    )

  n_terms <- nrow(plot_df)
  label_width <- max(nchar(plot_df$Description), na.rm = TRUE)

  auto_height <- max(3, (0.1364 * n_terms) + 2.1)
  auto_width  <- max(6, (0.125 * label_width) + 3.5)

  lolli <- plot_df %>%
    ggplot(aes(GeneRatioNum, forcats::fct_reorder(Description, GeneRatioNum))) +
    geom_segment(aes(xend = 0, yend = Description)) +
    geom_point(aes(color = p.adjust, size = Count)) +
    scale_color_viridis_c(guide = guide_colorbar(reverse = TRUE)) +
    scale_size_continuous(range = c(1, 7)) +
    theme_minimal() +
    xlab("Gene Ratio") +
    ylab(NULL) +
    ggtitle(plot_title)

  if (save) {

    if (is.null(filename_prefix)) {
      filename_prefix <- file.path(in_dir, paste0(file_prefix, "__lollipop"))
    }

    plot_pdf_and_png(
      plot = lolli, filename = filename_prefix,
      h = if (!is.null(height)) height else auto_height,
      w = if (!is.null(width))  width  else auto_width,
      res = res
    )
  }

  lolli
}


#' Load a saved GSEA results table and rebuild its barplot
#'
#' Reads a GSEA `results` table written by `RunClusterProfilerGSEA()` back
#' from disk and rebuilds the barplot without re-running `gseGO()`.
#'
#' @export
LoadAndPlotGSEA <- function(
    comparison, cell_type,
    output_prefix = CFG$cp_output_prefix, ont = CFG$cp_ont,
    format = c("tsv", "xlsx"),
    plot_title = NULL, show_n = CFG$cp_show_n,
    save = FALSE, filename = NULL, height = NULL, width = NULL, res = CFG$cp_res
) {

  format <- match.arg(format)

  tag <- sprintf("GO%s_gsea", ont)
  file_prefix <- paste(comparison, cell_type, tag, sep = "__")
  in_dir <- file.path(output_prefix, comparison, cell_type)
  in_file <- file.path(in_dir, sprintf("%s__results.%s", file_prefix, format))

  if (!file.exists(in_file)) stop(sprintf("File not found: %s", in_file))

  gsea_df <- if (format == "tsv") {
    readr::read_tsv(in_file, show_col_types = FALSE)
  } else {
    openxlsx::read.xlsx(in_file)
  }
  gsea_df <- as.data.frame(gsea_df)

  if (nrow(gsea_df) == 0) stop(sprintf("No terms found in: %s", in_file))

  if (all(c("group1", "group2") %in% colnames(gsea_df))) {
    group1 <- unique(gsea_df$group1)[1]
    group2 <- unique(gsea_df$group2)[1]
  } else {
    parts <- strsplit(comparison, "_vs_")[[1]]
    group1 <- parts[1]
    group2 <- parts[2]
  }

  if (is.null(plot_title)) {
    plot_title <- sprintf(
      "%s: %s (green: %s | purple: %s)",
      cell_type, gsub("_", " ", comparison), group1, group2
    )
  }

  bar_plot <- .make_gsea_barplot(gsea_df, plot_title = plot_title, show_n = show_n)

  if (is.null(bar_plot)) stop("No terms available to plot.")

  if (save) {

    if (is.null(filename)) {
      filename <- file.path(in_dir, paste0(file_prefix, "__barplot"))
    }

    plot_pdf_and_png(
      plot = bar_plot$plot, filename = filename,
      h = if (!is.null(height)) height else bar_plot$height,
      w = if (!is.null(width))  width  else bar_plot$width,
      res = res
    )
  }

  bar_plot$plot
}


#' List available clusterProfiler GSEA result files under an output_prefix
#' @export
list_gsea_cp_results <- function(output_prefix = CFG$cp_output_prefix, ont = CFG$cp_ont) {

  tag <- sprintf("GO%s_gsea", ont)

  files <- list.files(
    output_prefix, pattern = paste0("__", tag, "__results\\.tsv$"),
    recursive = TRUE, full.names = FALSE
  )

  parts <- strsplit(dirname(files), "/")

  data.frame(
    comparison = vapply(parts, `[`, character(1), 1),
    cell_type  = vapply(parts, `[`, character(1), 2)
  )
}


#' List available clusterProfiler ORA result files under an output_prefix
#' @export
list_ora_results <- function(output_prefix = CFG$cp_output_prefix, ont = CFG$cp_ont) {

  files <- list.files(
    output_prefix, pattern = paste0("__GO", ont, "_(up|down)__results\\.tsv$"),
    recursive = TRUE, full.names = FALSE
  )

  parts <- strsplit(dirname(files), "/")
  direction <- ifelse(grepl("_up__results", files), "up", "down")

  data.frame(
    comparison = vapply(parts, `[`, character(1), 1),
    cell_type  = vapply(parts, `[`, character(1), 2),
    direction  = direction
  )
}


# =============================================================================
# END OF CLUSTERPROFILER PIPELINE DEFINITIONS
#
# Example usage (run right after DE_fgsea_pipeline.R):
#
#   de_results   <- RunDE()
#   ora_results  <- RunClusterProfilerORA(de_results)
#   gsea_results <- RunClusterProfilerGSEA(de_results)
#
# Re-plot from disk later:
#
#   LoadAndPlotORA(comparison = "disease1_vs_control", cell_type = "Tcell",
#                  direction = "up", show_n = 15)
#
#   LoadAndPlotGSEA(comparison = "disease1_vs_control", cell_type = "Tcell",
#                   show_n = 15)
# =============================================================================