# =============================================================================
# Pseudobulk differential expression (drop-in companion to RunPairwiseDE)
#
# Requires the functions from your utilities file to be loaded first:
#   log_message(), write_table(), plot_pdf_and_png(), .make_pairwise_volcano()
# and the packages: Matrix, edgeR, limma (and DESeq2 if method = "DESeq2").
#
# Output layout, file names and column names match RunPairwiseDE(), so these
# all work unchanged on the pseudobulk results:
#   PlotVolcano(), LoadAndPlotVolcano(), list_de_results(),
#   RunFgseaDE(), RunFgsea(), LoadAndPlotFgsea(), list_fgsea_results()
# =============================================================================

.pb_null <- function(x, y) if (is.null(x)) y else x


#' Pseudobulk pairwise DE across cell types and conditions, with covariates
#'
#' For every cell type: sums raw counts per biological sample, then for every
#' pairwise combination of `condition_levels` (first level = reference, same
#' convention as RunPairwiseDE) tests  ~ covariates + group  with edgeR
#' quasi-likelihood (default) or DESeq2. Samples, not cells, are the replicates.
#'
#' Convention (identical to RunPairwiseDE): comparison name = "<higher>_vs_<lower>",
#' `group1` = higher level (positive log2FC), `group2` = lower/reference level.
#'
#' Everything is written under `output_prefix`:
#'   <comparison>/<cell_type>/<comparison>__<cell_type>__results_raw.{tsv,xlsx}
#'   <comparison>/<cell_type>/<comparison>__<cell_type>__results_filtered.{tsv,xlsx}
#'   <comparison>/<cell_type>/<comparison>__<cell_type>__volcano.{pdf,png}
#'   <comparison>/<cell_type>/<comparison>__<cell_type>__pseudobulk_counts.tsv
#'   <comparison>/<cell_type>/<comparison>__<cell_type>__sample_metadata.tsv
#'   <comparison>/<cell_type>/<comparison>__<cell_type>__design_matrix.tsv
#'   pseudobulk_summary.tsv / .xlsx     tested/skipped status + reason per cell type & comparison
#'   pseudobulk_results_combined.tsv    every result in one table
#'   pseudobulk_run_log.txt             full log incl. the experimental design for every test
#'   pseudobulk_run_parameters.txt      arguments + sessionInfo()
#'   pseudobulk_de_object.rds           full R object
#'
#' @param sample_col   metadata column identifying the biological replicate.
#' @param covariates   sample-level metadata columns to adjust for, e.g.
#'   c("age", "sex", "medication"). Numeric -> centered/scaled; others -> factors.
#'   Covariates that are constant within a given cell type/comparison are dropped.
#' @param method       "edgeR" (QL F-test; default) or "DESeq2" (Wald).
#' @param min_cells    minimum cells for a sample x cell type pseudobulk to be used.
#' @param min_samples  minimum samples per condition for a comparison to be tested.
#' @param print_design Print the full experimental design for every test to the
#'   console (it is always written to the log file).
#' @export
RunPairwisePseudobulkDE <- function(
    seurat_obj, sample_col, celltype_col, condition_col, output_prefix,
    condition_levels = NULL, covariates = NULL,
    assay = "RNA", method = c("edgeR", "DESeq2"),
    min_cells = 10, min_samples = 3,
    filter_log2fc = 0.25, filter_padj = 0.05,
    log2fc_col = "avg_log2FC", padj_col = "p_val_adj",
    pval_col = "p_val", label_col = "gene",
    write_tsv = TRUE, write_xlsx = TRUE, write_pseudobulk = TRUE,
    make_volcano = TRUE,
    volcano_label_thresh = NULL, volcano_top_n_labels = 10,
    volcano_xlims = NULL, volcano_ylims = NULL,
    volcano_height = 5, volcano_width = 6, volcano_res = 600,
    print_design = TRUE, verbose = TRUE
) {

  method <- match.arg(method)
  covariates <- as.character(covariates)

  for (pkg in c("Matrix", "edgeR", "limma", if (method == "DESeq2") "DESeq2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop(sprintf("The '%s' package is required.", pkg))
  }

  if (missing(output_prefix) || is.null(output_prefix) || !nzchar(output_prefix)) {
    stop("'output_prefix' must be supplied.")
  }
  dir.create(output_prefix, recursive = TRUE, showWarnings = FALSE)

  # ---- logging: colored console via log_message() + plain-text log file -------
  log_file <- file.path(output_prefix, "pseudobulk_run_log.txt")
  cat("", file = log_file)

  lg <- function(msg, level = "INFO", console = TRUE) {
    if (console) log_message(msg, level = level)
    cat(sprintf("[%s] [%5s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), toupper(level), msg),
        file = log_file, append = TRUE)
  }

  # print a table/data.frame/matrix to the console (optional) AND the log file
  lg_block <- function(x, title, console = print_design) {
    lg(title, "INFO", console = console)
    out <- paste0("    ", capture.output(print(x)))
    cat(paste0(out, "\n"), file = log_file, append = TRUE, sep = "")
    if (console) cat(paste0(out, "\n"), sep = "")
  }

  # ---- validation --------------------------------------------------------------
  md <- seurat_obj@meta.data
  need <- c(sample_col, celltype_col, condition_col, covariates)
  if (any(!need %in% colnames(md)))
    stop("Missing metadata columns: ", paste(setdiff(need, colnames(md)), collapse = ", "))
  if (any(c("group", ".cond") %in% covariates)) stop("Covariates cannot be named 'group' or '.cond'.")
  if (any(c(sample_col, condition_col) %in% covariates))
    stop("'covariates' must not include sample_col or condition_col.")
  if (!assay %in% names(seurat_obj@assays)) stop(sprintf("Assay '%s' was not found in the Seurat object.", assay))
  if (is.null(volcano_label_thresh)) volcano_label_thresh <- filter_log2fc

  cond_vals <- md[[condition_col]]
  if (is.null(condition_levels)) {
    if (is.factor(cond_vals)) condition_levels <- levels(cond_vals)
    else stop("condition_col is not a factor. Please provide 'condition_levels' explicitly in the desired order.")
  }
  condition_levels <- as.character(condition_levels)
  if (length(condition_levels) < 2) stop("At least two condition levels are required.")
  if (anyDuplicated(condition_levels)) stop("'condition_levels' contains duplicated values.")

  observed <- unique(as.character(cond_vals[!is.na(cond_vals)]))
  unknown <- setdiff(observed, condition_levels)
  if (length(unknown) > 0)
    stop(sprintf("Values in '%s' not present in 'condition_levels': %s", condition_col,
                 paste(unknown, collapse = ", ")))
  missing_levels <- setdiff(condition_levels, observed)
  if (length(missing_levels) > 0)
    lg(sprintf("Condition levels with no cells: %s", paste(missing_levels, collapse = ", ")), "WARN")

  lg(sprintf("Output directory: %s", normalizePath(output_prefix, mustWork = FALSE)), "START")

  writeLines(c(
    "RunPairwisePseudobulkDE parameters", paste("date:", Sys.time()),
    paste("sample_col:", sample_col), paste("celltype_col:", celltype_col),
    paste("condition_col:", condition_col),
    paste("condition_levels:", paste(condition_levels, collapse = ", ")),
    paste("covariates:", paste(covariates, collapse = ", ")),
    paste("assay:", assay), paste("method:", method),
    paste("min_cells (per sample x cell type):", min_cells),
    paste("min_samples (per condition):", min_samples),
    paste("filter_log2fc:", filter_log2fc), paste("filter_padj:", filter_padj),
    "", capture.output(sessionInfo())
  ), file.path(output_prefix, "pseudobulk_run_parameters.txt"))

  # ---- raw counts --------------------------------------------------------------
  counts <- tryCatch(
    Seurat::GetAssayData(seurat_obj, assay = assay, layer = "counts"),
    error = function(e) Seurat::GetAssayData(seurat_obj, assay = assay, slot = "counts")
  )
  if (ncol(counts) != nrow(md))
    stop("Counts and metadata cell numbers differ. For Seurat v5 objects with split layers, ",
         "run seurat_obj <- JoinLayers(seurat_obj) first.")

  keep_cells <- !is.na(md[[sample_col]]) & !is.na(md[[condition_col]]) & !is.na(md[[celltype_col]])
  md <- md[keep_cells, , drop = FALSE]
  counts <- counts[, keep_cells, drop = FALSE]
  lg(sprintf("Using %d cells and %d genes.", ncol(counts), nrow(counts)), "INFO")

  # ---- sample-level metadata (must be constant within each sample) ------------
  sample_vars <- c(condition_col, covariates)
  smeta <- unique(md[, c(sample_col, sample_vars), drop = FALSE])
  # if (anyDuplicated(smeta[[sample_col]])) {
  #   bad <- unique(as.character(smeta[[sample_col]][duplicated(smeta[[sample_col]])]))
  #   stop("These samples have >1 value for condition/covariates (must be per-sample): ",
  #        paste(bad, collapse = ", "))
  # }
  rownames(smeta) <- as.character(smeta[[sample_col]])
  if (any(is.na(smeta[, sample_vars, drop = FALSE])))
    stop("NA values in condition/covariates at the sample level; remove or impute these samples.")
  write_table(smeta, file.path(output_prefix, "sample_metadata_all"), tsv = TRUE, xlsx = FALSE, log = FALSE)

  # ---- design report helper ----------------------------------------------------
  # `df` = sample-level data.frame with a factor column `group`
  design_report <- function(df, label, console = print_design) {
    lg(paste0("---- DESIGN REPORT: ", label, " ----"), "INFO", console = console)
    lg_block(table(group = df$group), "Samples per group:", console)
    is_num <- vapply(covariates, function(v) is.numeric(df[[v]]), logical(1))
    cat_covs <- covariates[!is_num]; num_covs <- covariates[is_num]
    for (v in cat_covs)
      lg_block(table(group = df$group, df[[v]], dnn = c("group", v)), paste0("group x ", v, ":"), console)
    if (length(cat_covs) > 1) {
      for (p in combn(cat_covs, 2, simplify = FALSE))
        lg_block(table(df[[p[1]]], df[[p[2]]], dnn = p),
                 paste0(p[1], " x ", p[2], " (check for confounding):"), console)
    }
    for (v in num_covs) {
      s <- do.call(rbind, tapply(df[[v]], df$group, function(x)
        c(n = length(x), mean = mean(x), sd = sd(x), min = min(x), max = max(x))))
      lg_block(round(s, 2), paste0(v, " (numeric) by group:"), console)
    }
  }

  comparison_pairs <- combn(condition_levels, 2, simplify = FALSE)
  celltypes <- sort(unique(as.character(md[[celltype_col]])))
  lg(sprintf("Found %d cell types and %d condition comparisons.", length(celltypes), length(comparison_pairs)), "START")
  for (i in seq_along(comparison_pairs))
    lg(sprintf("Comparison %d: %s vs %s", i, comparison_pairs[[i]][2], comparison_pairs[[i]][1]), "DEBUG")

  lg(sprintf("Model (per test): ~ %s", paste(c(covariates, "group"), collapse = " + ")), "INFO")
  dfg <- smeta
  dfg$group <- factor(as.character(smeta[[condition_col]]), levels = condition_levels)
  lg_block(dfg[, unique(c(sample_col, condition_col, covariates)), drop = FALSE], "Sample table (all samples):")
  design_report(dfg, "ALL SAMPLES")

  # ---- bookkeeping -------------------------------------------------------------
  results_list <- list(); pb_store <- list(); summ <- list()
  n_run <- 0; n_skipped <- 0; n_failed <- 0

  add_summary <- function(ct, comp, status, reason = "", n_higher = NA, n_lower = NA,
                          ngenes = NA, nsig = NA) {
    summ[[length(summ) + 1]] <<- data.frame(
      cell_type = ct, comparison = comp, status = status, reason = reason,
      n_samples_group1 = n_higher, n_samples_group2 = n_lower,
      n_genes_tested = ngenes, n_significant = nsig, stringsAsFactors = FALSE)
  }
  skip <- function(ct, comp, reason, n_higher = NA, n_lower = NA, failed = FALSE) {
    lg(sprintf("SKIPPED %s / %s: %s", ct, comp, reason), if (failed) "ERROR" else "WARN")
    add_summary(ct, comp, if (failed) "failed" else "skipped", reason, n_higher, n_lower)
    if (failed) n_failed <<- n_failed + 1 else n_skipped <<- n_skipped + 1
  }

  t0 <- Sys.time()

  # ============================ cell type loop ===================================
  for (ct in celltypes) {

    lg("============================================================", "INFO")
    lg(sprintf("Cell type: %s", ct), "INFO")

    cells_ct <- which(as.character(md[[celltype_col]]) == ct)
    samp_chr <- as.character(md[[sample_col]][cells_ct])
    ncell <- table(samp_chr)
    ok_samples <- names(ncell)[ncell >= min_cells]

    if (length(ok_samples) < 2) {
      for (pair in comparison_pairs)
        skip(ct, sprintf("%s_vs_%s", pair[2], pair[1]),
             sprintf("only %d sample(s) with >= %d cells", length(ok_samples), min_cells))
      next
    }

    # sum raw counts per sample (built by hand: sparse.model.matrix() errors with 1 level)
    keep_c <- samp_chr %in% ok_samples
    cells_ct <- cells_ct[keep_c]
    samp <- factor(samp_chr[keep_c], levels = ok_samples)
    ind <- Matrix::sparseMatrix(i = seq_along(samp), j = as.integer(samp), x = 1,
                                dims = c(length(samp), nlevels(samp)),
                                dimnames = list(NULL, levels(samp)))
    pb <- as.matrix(counts[, cells_ct, drop = FALSE] %*% ind)

    sm_ct <- smeta[colnames(pb), , drop = FALSE]
    sm_ct$n_cells <- as.integer(ncell[colnames(pb)])
    sm_ct$.cond <- factor(as.character(sm_ct[[condition_col]]), levels = condition_levels)

    # ========================== comparison loop ==================================
    for (pair in comparison_pairs) {

      lower_lv  <- pair[1]
      higher_lv <- pair[2]
      comp_name <- sprintf("%s_vs_%s", higher_lv, lower_lv)
      tag <- sprintf("%s / %s", ct, comp_name)

      sm <- sm_ct[sm_ct$.cond %in% c(lower_lv, higher_lv), , drop = FALSE]
      sm$group <- factor(as.character(sm$.cond), levels = c(lower_lv, higher_lv))
      n_lower  <- sum(sm$group == lower_lv)
      n_higher <- sum(sm$group == higher_lv)

      lg(sprintf("Running %s: %s (n=%d samples) vs %s (n=%d samples)",
                 tag, higher_lv, n_higher, lower_lv, n_lower), "INFO")

      # full experimental design for THIS test (raw covariate values, before scaling)
      lg_block(sm[, unique(c(sample_col, "group", covariates, "n_cells")), drop = FALSE],
               paste0("Samples included for ", tag, " (>= ", min_cells, " cells):"))
      design_report(sm, tag)

      if (n_lower < min_samples || n_higher < min_samples) {
        skip(ct, comp_name, sprintf("too few samples (%s=%d, %s=%d; minimum %d)",
                                    higher_lv, n_higher, lower_lv, n_lower, min_samples),
             n_higher, n_lower)
        next
      }

      # covariates usable in this subset of samples
      cov_use <- character(0)
      for (v in covariates) {
        x <- sm[[v]]
        if (is.numeric(x)) {
          if (length(unique(x)) > 1) { sm[[v]] <- as.numeric(scale(x)); cov_use <- c(cov_use, v) }
        } else {
          x <- droplevels(factor(as.character(x)))
          sm[[v]] <- x
          if (nlevels(x) > 1) cov_use <- c(cov_use, v)
        }
      }
      if (length(cov_use) < length(covariates))
        lg(sprintf("Dropped constant covariate(s) for %s: %s", tag,
                   paste(setdiff(covariates, cov_use), collapse = ", ")), "WARN")

      form <- as.formula(paste("~", paste(c(cov_use, "group"), collapse = " + ")))
      design <- tryCatch(model.matrix(form, data = sm), error = function(e) e)
      if (inherits(design, "error")) {
        lg(paste("model.matrix error:", conditionMessage(design)), "ERROR")
        lg(paste("Model data structure:",
                 paste(capture.output(str(sm[, c(cov_use, "group"), drop = FALSE])), collapse = "\n")),
           "ERROR")
        skip(ct, comp_name, paste("model.matrix failed:", conditionMessage(design)),
             n_higher, n_lower, failed = TRUE)
        next
      }
      if (nrow(design) < nrow(sm)) {
        skip(ct, comp_name, "samples with NA in model variables were dropped by model.matrix",
             n_higher, n_lower); next
      }

      lg(sprintf("Formula used for %s: %s", tag, paste(deparse(form), collapse = "")), "INFO", console = print_design)
      lg_block(design, "Design matrix (numeric covariates centered/scaled):")
      lg(sprintf("Samples = %d, coefficients = %d, rank = %d, residual df = %d",
                 nrow(design), ncol(design), qr(design)$rank, nrow(design) - ncol(design)),
         "INFO", console = print_design)

      ne <- limma::nonEstimable(design)
      if (!is.null(ne)) {
        skip(ct, comp_name, paste0("design not full rank (confounded: ", paste(ne, collapse = ", "), ")"),
             n_higher, n_lower); next
      }
      if (nrow(design) - ncol(design) < 1) {
        skip(ct, comp_name, "no residual degrees of freedom", n_higher, n_lower); next
      }

      # ------------------------------ testing -----------------------------------
      pb_sub <- pb[, rownames(sm), drop = FALSE]

      res <- tryCatch({

        y <- edgeR::DGEList(counts = pb_sub)
        keep <- edgeR::filterByExpr(y, design = design)
        if (sum(keep) == 0) stop("no genes pass the expression filter")

        if (method == "edgeR") {
          y <- y[keep, , keep.lib.sizes = FALSE]
          y <- edgeR::calcNormFactors(y)
          y <- edgeR::estimateDisp(y, design, robust = TRUE)
          fit <- edgeR::glmQLFit(y, design, robust = TRUE)
          # `group` is the last term in the formula -> last column of the design
          tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = ncol(design)),
                               n = Inf, sort.by = "none")$table
          out <- data.frame(g = rownames(tt), stringsAsFactors = FALSE)
          out$lfc <- tt$logFC; out$p <- tt$PValue; out$padj <- tt$FDR
          out$AveExpr <- tt$logCPM; out$stat <- tt$F
        } else {
          dds <- DESeq2::DESeqDataSetFromMatrix(
            countData = round(pb_sub[keep, , drop = FALSE]),
            colData = sm[, c(cov_use, "group"), drop = FALSE], design = form)
          dds <- DESeq2::DESeq(dds, quiet = TRUE)
          r <- as.data.frame(DESeq2::results(dds, contrast = c("group", higher_lv, lower_lv),
                                             independentFiltering = FALSE))
          r <- r[!is.na(r$pvalue), , drop = FALSE]   # Cook's-outlier genes; keeps fgsea ranks finite
          out <- data.frame(g = rownames(r), stringsAsFactors = FALSE)
          out$lfc <- r$log2FoldChange; out$p <- r$pvalue; out$padj <- r$padj
          out$AveExpr <- log2(r$baseMean + 1); out$stat <- r$stat
        }
        out

      }, error = function(e) {
        lg(sprintf("Test failed for %s: %s", tag, conditionMessage(e)), "ERROR")
        NULL
      })

      if (is.null(res)) {
        add_summary(ct, comp_name, "failed", "test error (see log)", n_higher, n_lower)
        n_failed <- n_failed + 1; next
      }
      if (nrow(res) == 0) {
        skip(ct, comp_name, "no results returned", n_higher, n_lower); next
      }

      # ---- assemble in the same format as RunPairwiseDE ---------------------------
      de_res <- data.frame(res$g, stringsAsFactors = FALSE)
      colnames(de_res) <- label_col
      de_res$cell_type  <- ct
      de_res$comparison <- comp_name
      de_res$group1     <- higher_lv      # positive log2FC
      de_res$group2     <- lower_lv       # reference
      de_res[[pval_col]]   <- res$p
      de_res[[log2fc_col]] <- res$lfc
      de_res[[padj_col]]   <- res$padj
      de_res$AveExpr <- res$AveExpr
      de_res$stat    <- res$stat
      de_res$n_samples_group1 <- n_higher
      de_res$n_samples_group2 <- n_lower
      de_res <- de_res[order(de_res[[pval_col]]), , drop = FALSE]
      rownames(de_res) <- NULL

      results_list[[paste(ct, comp_name, sep = "__")]] <- de_res
      pb_store[[paste(ct, comp_name, sep = "__")]] <- list(counts = pb_sub, meta = sm, design = design)
      n_run <- n_run + 1
      lg(sprintf("%s: %d genes tested.", tag, nrow(de_res)), "DONE")

      # ---- write everything for this test --------------------------------------
      out_dir <- gsub(" ", "_", file.path(output_prefix, comp_name, gsub(" |/", "_", ct)))
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
      file_prefix <- gsub(" ", "_", paste(comp_name, gsub(" |/", "_", ct), sep = "__"))

      if (write_tsv || write_xlsx) {
        write_table(de_res, filename = file.path(out_dir, paste0(file_prefix, "__results_raw")),
                    tsv = write_tsv, xlsx = write_xlsx, log = verbose)
      }

      filtered_res <- de_res[
        !is.na(de_res[[log2fc_col]]) & !is.na(de_res[[padj_col]]) &
          abs(de_res[[log2fc_col]]) > filter_log2fc & de_res[[padj_col]] < filter_padj,
        , drop = FALSE]

      if (write_tsv || write_xlsx) {
        write_table(filtered_res, filename = file.path(out_dir, paste0(file_prefix, "__results_filtered")),
                    tsv = write_tsv, xlsx = write_xlsx, log = verbose)
      }

      lg(sprintf("%s: %d genes pass filter (|log2FC| > %.2f, padj < %.3g).",
                 tag, nrow(filtered_res), filter_log2fc, filter_padj), "INFO")
      add_summary(ct, comp_name, "tested", "", n_higher, n_lower, nrow(de_res), nrow(filtered_res))

      if (write_pseudobulk) {
        write_table(data.frame(gene = rownames(pb_sub), pb_sub, check.names = FALSE),
                    file.path(out_dir, paste0(file_prefix, "__pseudobulk_counts")),
                    tsv = TRUE, xlsx = FALSE, log = FALSE)
        write_table(sm, file.path(out_dir, paste0(file_prefix, "__sample_metadata")),
                    tsv = TRUE, xlsx = FALSE, log = FALSE)
        write_table(data.frame(sample = rownames(design), design, check.names = FALSE),
                    file.path(out_dir, paste0(file_prefix, "__design_matrix")),
                    tsv = TRUE, xlsx = FALSE, log = FALSE)
      }

      # ---- volcano --------------------------------------------------------------
      if (make_volcano) {
        lg(sprintf("Building volcano plot: %s", tag), "PLOT")

        volcano_plot <- tryCatch({
          .make_pairwise_volcano(
            de_res = de_res[!is.na(de_res[[padj_col]]), , drop = FALSE],
            group1 = higher_lv, group2 = lower_lv,
            comp_name = comp_name, ct = ct,
            log2fc_col = log2fc_col, padj_col = padj_col, label_col = label_col,
            fc_thresh = filter_log2fc, label_thresh = volcano_label_thresh,
            xlims = volcano_xlims, ylims = volcano_ylims,
            top_n_labels = volcano_top_n_labels)
        }, error = function(e) {
          lg(sprintf("Volcano plot failed for %s: %s", tag, conditionMessage(e)), "ERROR")
          NULL
        })

        if (!is.null(volcano_plot)) {
          plot_pdf_and_png(plot = volcano_plot,
                           filename = file.path(out_dir, paste0(file_prefix, "__volcano")),
                           h = volcano_height, w = volcano_width, res = volcano_res, log = verbose)
        }
      }
    }
  }

  # ---- summary + combined outputs ----------------------------------------------
  summary_df <- if (length(summ) > 0) do.call(rbind, summ) else data.frame()
  rownames(summary_df) <- NULL
  if (nrow(summary_df) > 0)
    write_table(summary_df, file.path(output_prefix, "pseudobulk_summary"),
                tsv = TRUE, xlsx = write_xlsx, log = verbose)

  combined_results <- if (length(results_list) > 0) do.call(rbind, results_list) else data.frame()
  rownames(combined_results) <- NULL
  if (nrow(combined_results) > 0)
    write_table(combined_results, file.path(output_prefix, "pseudobulk_results_combined"),
                tsv = TRUE, xlsx = FALSE, log = verbose)

  elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)
  lg(sprintf("Finished pseudobulk DE: %d comparisons completed, %d skipped, %d failed, in %s seconds.",
             n_run, n_skipped, n_failed, elapsed), "DONE")
  lg("See pseudobulk_summary.tsv for the reason behind every skipped/failed test.", "INFO")

  obj <- list(combined = combined_results, by_comparison = results_list,
              summary = summary_df, pseudobulk = pb_store, output_prefix = output_prefix)
  saveRDS(obj, file.path(output_prefix, "pseudobulk_de_object.rds"))

  invisible(obj)
}


#' Run the pseudobulk DE pipeline using CFG
#'
#' Same idea as RunDE(). Needs these CFG fields in addition to the ones RunDE()
#' already uses (seurat_obj, celltype_col, condition_col, condition_levels,
#' assay, filter_log2fc, filter_padj, log2fc_col, padj_col, label_col,
#' volcano_*, verbose):
#'   CFG$sample_col        sample/donor column
#'   CFG$covariates        e.g. c("age", "sex", "medication")
#' Optional (defaults in brackets):
#'   CFG$pb_output_prefix  [paste0(CFG$de_output_prefix, "_pseudobulk")]
#'   CFG$pb_method         ["edgeR"]   or "DESeq2"
#'   CFG$pb_min_cells      [10]        min cells per sample x cell type
#'   CFG$pb_min_samples    [3]         min samples per condition
#'   CFG$pb_print_design   [TRUE]
#' @export
RunPseudobulkDE <- function(cfg = CFG) {

  if (is.null(cfg$seurat_obj)) stop("CFG$seurat_obj is NULL -- set it before calling RunPseudobulkDE().")
  if (is.null(cfg$sample_col)) stop("CFG$sample_col is NULL -- set it to your sample/donor column.")

  RunPairwisePseudobulkDE(
    seurat_obj       = cfg$seurat_obj,
    sample_col       = cfg$sample_col,
    celltype_col     = cfg$celltype_col,
    condition_col    = cfg$condition_col,
    condition_levels = cfg$condition_levels,
    covariates       = cfg$covariates,
    output_prefix    = .pb_null(cfg$pb_output_prefix, paste0(cfg$de_output_prefix, "_pseudobulk")),
    assay            = cfg$assay,
    method           = .pb_null(cfg$pb_method, "edgeR"),
    min_cells        = .pb_null(cfg$pb_min_cells, 10),
    min_samples      = .pb_null(cfg$pb_min_samples, 3),
    filter_log2fc    = cfg$filter_log2fc,
    filter_padj      = cfg$filter_padj,
    log2fc_col       = cfg$log2fc_col,
    padj_col         = cfg$padj_col,
    label_col        = cfg$label_col,
    volcano_top_n_labels = cfg$volcano_top_n_labels,
    volcano_height   = cfg$volcano_height,
    volcano_width    = cfg$volcano_width,
    volcano_res      = cfg$volcano_res,
    print_design     = .pb_null(cfg$pb_print_design, TRUE),
    verbose          = cfg$verbose
  )
}


# -----------------------------------------------------------------------------
# Example
# -----------------------------------------------------------------------------
# CFG$sample_col        <- "donor_id"
# CFG$covariates        <- c("age", "sex", "medication")
# CFG$pb_output_prefix  <- "results/DE_pseudobulk"
#
# pb_res <- RunPseudobulkDE()
#
# # volcano re-plots / listing work on the pseudobulk folder:
# list_de_results(output_prefix = CFG$pb_output_prefix)
# LoadAndPlotVolcano("disease_vs_control", "Microglia", output_prefix = CFG$pb_output_prefix)
#
# # fgsea on the pseudobulk results (use a separate fgsea folder so you don't
# # overwrite the single-cell fgsea results):
# cfg_pb <- CFG
# cfg_pb$fgsea_output_prefix <- "results/fgsea_pseudobulk"
# pb_fgsea <- RunFgsea(pb_res, cfg = cfg_pb)