# =============================================================================
# Pseudobulk DE between TCR clone-size groups, within each condition and cell type
#
# Companion to pseudobulk_de_functions.R. Requires your utilities file
# (log_message, write_table, plot_pdf_and_png, .make_pairwise_volcano) and
# Matrix, edgeR, limma (DESeq2 optional).
#
# Output layout/columns match RunPairwiseDE() so list_de_results(),
# LoadAndPlotVolcano(), RunFgseaDE(), RunFgsea() etc. work unchanged.
# The condition is embedded in the comparison name:
#   <condition>_<higher clone group>_vs_<lower clone group>
#   e.g.  Disease_Large_vs_Small
# and `group1` / `group2` hold the original (unsanitized) clone-group labels.
# =============================================================================

.cs_null <- function(x, y) if (is.null(x)) y else x


#' Pseudobulk DE between clone-size groups within each condition, per cell type
#'
#' Within one condition and one cell type, counts are summed per
#' donor x clone-size group. Because each donor contributes a pseudobulk to
#' every clone-size group, the groups are PAIRED within donors, so the model is
#'   ~ donor + group
#' (donor as a fixed blocking factor). Only donors that have both groups of a
#' given comparison contribute to it. Donor-level covariates (age, sex,
#' medication) are constant within a donor and are therefore absorbed by the
#' donor term -- they are adjusted for automatically and are NOT added to the
#' formula.
#'
#' Convention (same as RunPairwiseDE): positive log2FC = higher clone-size level;
#' the first level of `clone_levels` is the reference. group1 = higher level.
#'
#' @param condition      condition value(s) used to SUBSET the cells, e.g. "Disease A"
#'   or c("Control", "Disease A"). Each condition is analysed separately.
#'   NULL = every condition present. Looked up in `condition_col`.
#' @param clone_col      metadata column holding the clone-size group of each cell
#'   (e.g. scRepertoire's cloneSize). Cells with NA (no TCR) are excluded.
#' @param clone_levels   the specific clone-size groups to compare, reference first,
#'   e.g. c("Single", "Hyperexpanded"). Two levels = one comparison; more than two
#'   = every pairwise comparison. Cells in other groups are excluded.
#' @param sample_col,celltype_col,condition_col metadata columns; default to CFG.
#' @param min_cells      min cells for a donor x clone group x cell type pseudobulk.
#' @param min_donors     min donors having BOTH groups for a comparison to be tested.
#' @export
RunPairwiseCloneSizePseudobulkDE <- function(
    seurat_obj, condition = NULL, clone_col, clone_levels,
    output_prefix = paste0(CFG$de_output_prefix, "_clonesize"),
    sample_col = CFG$sample_col, celltype_col = CFG$celltype_col,
    condition_col = CFG$condition_col,
    assay = "RNA", method = c("edgeR", "DESeq2"),
    min_cells = 10, min_donors = 3,
    filter_log2fc = 0.25, filter_padj = 0.05,
    log2fc_col = "avg_log2FC", padj_col = "p_val_adj",
    pval_col = "p_val", label_col = "gene",
    write_tsv = TRUE, write_xlsx = TRUE, write_pseudobulk = TRUE,
    make_volcano = TRUE,
    volcano_label_thresh = NULL, volcano_top_n_labels = 10,
    volcano_xlims = NULL, volcano_ylims = NULL,
    volcano_height = 5, volcano_width = 6, volcano_res = 600,
    show_plots = FALSE, print_design = TRUE, verbose = TRUE
) {

  method <- match.arg(method)
  for (pkg in c("Matrix", "edgeR", "limma", if (method == "DESeq2") "DESeq2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop(sprintf("The '%s' package is required.", pkg))
  }
  if (missing(output_prefix) || is.null(output_prefix) || !nzchar(output_prefix))
    stop("'output_prefix' must be supplied.")
  dir.create(output_prefix, recursive = TRUE, showWarnings = FALSE)

  # ---- logging -------------------------------------------------------------------
  log_file <- file.path(output_prefix, "clonesize_run_log.txt")
  cat("", file = log_file)
  lg <- function(msg, level = "INFO", console = TRUE) {
    if (console) log_message(msg, level = level)
    cat(sprintf("[%s] [%5s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), toupper(level), msg),
        file = log_file, append = TRUE)
  }
  lg_block <- function(x, title, console = print_design) {
    lg(title, "INFO", console = console)
    out <- paste0("    ", capture.output(print(x)))
    cat(paste0(out, "\n"), file = log_file, append = TRUE, sep = "")
    if (console) cat(paste0(out, "\n"), sep = "")
  }
  safe <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

  # ---- validation ------------------------------------------------------------------
  md <- seurat_obj@meta.data
  for (arg in c("sample_col", "celltype_col", "condition_col", "clone_col")) {
    if (is.null(get(arg)) || !nzchar(get(arg)))
      stop(sprintf("'%s' is not set (pass it, or set the matching CFG field).", arg))
  }
  need <- c(sample_col, celltype_col, condition_col, clone_col)
  if (any(!need %in% colnames(md)))
    stop("Missing metadata columns: ", paste(setdiff(need, colnames(md)), collapse = ", "))
  if (!assay %in% names(seurat_obj@assays)) stop(sprintf("Assay '%s' was not found.", assay))
  if (is.null(volcano_label_thresh)) volcano_label_thresh <- filter_log2fc

  # clone-size groups to compare (must exist in the data)
  clone_vals <- md[[clone_col]]
  observed_clone <- unique(as.character(clone_vals[!is.na(clone_vals)]))
  clone_levels <- as.character(clone_levels)
  if (length(clone_levels) < 2 || anyDuplicated(clone_levels))
    stop("'clone_levels' needs at least two unique values (reference first).")
  if (!all(clone_levels %in% observed_clone))
    stop(sprintf("clone_levels not found in '%s': %s. Values present: %s", clone_col,
                 paste(setdiff(clone_levels, observed_clone), collapse = ", "),
                 paste(sort(observed_clone), collapse = ", ")))
  unk <- setdiff(observed_clone, clone_levels)
  if (length(unk) > 0)
    lg(sprintf("Cells in clone groups not being compared are excluded: %s",
               paste(unk, collapse = ", ")), "INFO")

  # condition(s) used to subset the cells (must exist in the data)
  cond_vals <- md[[condition_col]]
  observed_cond <- unique(as.character(cond_vals[!is.na(cond_vals)]))
  condition_levels <- if (is.null(condition)) sort(observed_cond) else as.character(condition)
  if (!all(condition_levels %in% observed_cond))
    stop(sprintf("condition not found in '%s': %s. Values present: %s", condition_col,
                 paste(setdiff(condition_levels, observed_cond), collapse = ", "),
                 paste(sort(observed_cond), collapse = ", ")))
  lg(sprintf("Subsetting to condition(s): %s", paste(condition_levels, collapse = ", ")), "INFO")

  lg(sprintf("Output directory: %s", normalizePath(output_prefix, mustWork = FALSE)), "START")
  lg(sprintf("Volcano plots: %s", if (make_volcano) "ON" else "OFF (make_volcano = FALSE)"),
     if (make_volcano) "INFO" else "WARN")
  if (make_volcano) {
    miss <- c(".make_pairwise_volcano", "gg_volcano", "plot_pdf_and_png", "write_table", "log_message")
    miss <- miss[!vapply(miss, exists, logical(1), mode = "function")]
    if (length(miss) > 0) stop("Functions from your utilities file are not loaded: ", paste(miss, collapse = ", "))
  }

  writeLines(c(
    "RunPairwiseCloneSizePseudobulkDE parameters", paste("date:", Sys.time()),
    paste("sample_col:", sample_col), paste("celltype_col:", celltype_col),
    paste("condition_col:", condition_col), paste("clone_col:", clone_col),
    paste("condition_levels:", paste(condition_levels, collapse = ", ")),
    paste("clone_levels (reference first):", paste(clone_levels, collapse = ", ")),
    "model per test: ~ donor + group   (donor = fixed blocking factor; paired design)",
    paste("assay:", assay), paste("method:", method),
    paste("min_cells (per donor x clone group x cell type):", min_cells),
    paste("min_donors (with both groups):", min_donors),
    paste("filter_log2fc:", filter_log2fc), paste("filter_padj:", filter_padj),
    "", capture.output(sessionInfo())
  ), file.path(output_prefix, "clonesize_run_parameters.txt"))

  # ---- counts + metadata -----------------------------------------------------------
  counts <- tryCatch(Seurat::GetAssayData(seurat_obj, assay = assay, layer = "counts"),
                     error = function(e) Seurat::GetAssayData(seurat_obj, assay = assay, slot = "counts"))
  if (ncol(counts) != nrow(md))
    stop("Counts and metadata cell numbers differ. For Seurat v5 with split layers run JoinLayers() first.")

  n_all <- nrow(md)
  keep_cells <- !is.na(md[[sample_col]]) & !is.na(md[[condition_col]]) & !is.na(md[[celltype_col]]) &
    !is.na(md[[clone_col]]) & as.character(md[[clone_col]]) %in% clone_levels &
    as.character(md[[condition_col]]) %in% condition_levels
  md <- md[keep_cells, , drop = FALSE]
  counts <- counts[, keep_cells, drop = FALSE]
  lg(sprintf("Using %d of %d cells (excluded: no TCR / clone size, or outside the listed levels).",
             ncol(counts), n_all), "INFO")

  samp_all <- as.character(md[[sample_col]])
  cond_all <- as.character(md[[condition_col]])
  ct_all   <- as.character(md[[celltype_col]])
  clone_all <- as.character(md[[clone_col]])

  # each donor must belong to exactly one condition
  nc <- tapply(cond_all, samp_all, function(x) length(unique(x)))
  if (any(nc > 1))
    stop("These samples span >1 condition: ", paste(names(nc)[nc > 1], collapse = ", "))

  # overall design overview: cells per donor x clone group, per condition
  for (cd in condition_levels) {
    idx <- cond_all == cd
    if (!any(idx)) next
    lg_block(table(donor = samp_all[idx], clone_group = factor(clone_all[idx], levels = clone_levels)),
             sprintf("Cells per donor x clone group in condition '%s' (all cell types):", cd))
  }

  comparison_pairs <- combn(clone_levels, 2, simplify = FALSE)
  celltypes <- sort(unique(ct_all))
  lg(sprintf("%d conditions x %d cell types x %d clone-size comparisons.",
             length(condition_levels), length(celltypes), length(comparison_pairs)), "START")
  lg("Model (per test): ~ donor + group", "INFO")

  # ---- bookkeeping -------------------------------------------------------------------
  results_list <- list(); pb_store <- list(); summ <- list()
  n_run <- 0; n_skipped <- 0; n_failed <- 0; n_plots <- 0; plot_failures <- character(0)

  add_summary <- function(cd, ct, comp, status, reason = "", n_donors = NA, ngenes = NA, nsig = NA) {
    summ[[length(summ) + 1]] <<- data.frame(
      condition = cd, cell_type = ct, comparison = comp, status = status, reason = reason,
      n_donors_paired = n_donors, n_genes_tested = ngenes, n_significant = nsig,
      stringsAsFactors = FALSE)
  }
  skip <- function(cd, ct, comp, reason, n_donors = NA, failed = FALSE) {
    lg(sprintf("SKIPPED %s / %s / %s: %s", cd, ct, comp, reason), if (failed) "ERROR" else "WARN")
    add_summary(cd, ct, comp, if (failed) "failed" else "skipped", reason, n_donors)
    if (failed) n_failed <<- n_failed + 1 else n_skipped <<- n_skipped + 1
  }

  t0 <- Sys.time()

  # ============================== condition x cell type ================================
  for (cd in condition_levels) {
    for (ct in celltypes) {

      lg("============================================================", "INFO")
      lg(sprintf("Condition: %s | Cell type: %s", cd, ct), "INFO")

      cells <- which(cond_all == cd & ct_all == ct)
      comp_of <- function(pair) sprintf("%s_%s_vs_%s", safe(cd), safe(pair[2]), safe(pair[1]))
      skip_all <- function(reason) for (p in comparison_pairs) skip(cd, ct, comp_of(p), reason)

      if (length(cells) == 0) { skip_all("no cells"); next }

      key <- paste(samp_all[cells], clone_all[cells], sep = "__")
      ncell <- table(key)
      ok_keys <- names(ncell)[ncell >= min_cells]
      if (length(ok_keys) < 2) { skip_all(sprintf("only %d donor x clone pseudobulk(s) with >= %d cells",
                                                  length(ok_keys), min_cells)); next }

      keep_c <- key %in% ok_keys
      cells <- cells[keep_c]
      key_f <- factor(key[keep_c], levels = ok_keys)
      ind <- Matrix::sparseMatrix(i = seq_along(key_f), j = as.integer(key_f), x = 1,
                                  dims = c(length(key_f), nlevels(key_f)),
                                  dimnames = list(NULL, levels(key_f)))
      pb <- as.matrix(counts[, cells, drop = FALSE] %*% ind)

      first <- match(ok_keys, key[keep_c])
      sm_ct <- data.frame(donor = samp_all[cells][first], clone = clone_all[cells][first],
                          n_cells = as.integer(ncell[ok_keys]), row.names = ok_keys,
                          stringsAsFactors = FALSE)

      # ============================ clone-size comparisons ==============================
      for (pair in comparison_pairs) {

        lower_lv  <- pair[1]
        higher_lv <- pair[2]
        comp_name <- comp_of(pair)
        tag <- sprintf("%s / %s / %s vs %s", cd, ct, higher_lv, lower_lv)

        sm <- sm_ct[sm_ct$clone %in% c(lower_lv, higher_lv), , drop = FALSE]
        sm$group <- factor(sm$clone, levels = c(lower_lv, higher_lv))

        lg(sprintf("Running %s", tag), "INFO")
        lg_block(xtabs(n_cells ~ donor + group, data = sm),
                 "Cells per donor x group for this test (0 = missing or below min_cells):")

        has_both <- table(sm$donor, sm$group)
        paired <- rownames(has_both)[has_both[, 1] > 0 & has_both[, 2] > 0]
        n_donors <- length(paired)
        lg(sprintf("Donors with BOTH groups: %d (%s)", n_donors,
                   if (n_donors > 0) paste(paired, collapse = ", ") else "none"),
           "INFO", console = print_design)

        if (n_donors < min_donors) {
          skip(cd, ct, comp_name, sprintf("only %d paired donor(s); minimum %d", n_donors, min_donors), n_donors)
          next
        }

        sm <- sm[sm$donor %in% paired, , drop = FALSE]
        sm$donor <- factor(sm$donor)
        sm$group <- droplevels(sm$group)

        form <- ~ donor + group
        design <- tryCatch(model.matrix(form, data = sm), error = function(e) e)
        if (inherits(design, "error")) {
          skip(cd, ct, comp_name, paste("model.matrix failed:", conditionMessage(design)), n_donors, failed = TRUE)
          next
        }
        lg_block(design, "Design matrix (donor = blocking factor; last column = clone-size effect):")
        lg(sprintf("Observations = %d, coefficients = %d, rank = %d, residual df = %d",
                   nrow(design), ncol(design), qr(design)$rank, nrow(design) - ncol(design)),
           "INFO", console = print_design)

        ne <- limma::nonEstimable(design)
        if (!is.null(ne)) { skip(cd, ct, comp_name, paste0("design not full rank (", paste(ne, collapse = ", "), ")"), n_donors); next }
        if (nrow(design) - ncol(design) < 1) { skip(cd, ct, comp_name, "no residual degrees of freedom", n_donors); next }

        # ------------------------------ testing -----------------------------------------
        pb_sub <- pb[, rownames(sm), drop = FALSE]

        res <- tryCatch({
          y <- edgeR::DGEList(counts = pb_sub)
          keep <- edgeR::filterByExpr(y, group = sm$group)   # filter on group sizes, not donor columns
          if (sum(keep) == 0) stop("no genes pass the expression filter")

          if (method == "edgeR") {
            y <- y[keep, , keep.lib.sizes = FALSE]
            y <- edgeR::calcNormFactors(y)
            y <- edgeR::estimateDisp(y, design, robust = TRUE)
            fit <- edgeR::glmQLFit(y, design, robust = TRUE)
            tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = ncol(design)), n = Inf, sort.by = "none")$table
            out <- data.frame(g = rownames(tt), stringsAsFactors = FALSE)
            out$lfc <- tt$logFC; out$p <- tt$PValue; out$padj <- tt$FDR
            out$AveExpr <- tt$logCPM; out$stat <- tt$F
          } else {
            dds <- DESeq2::DESeqDataSetFromMatrix(round(pb_sub[keep, , drop = FALSE]),
                                                  colData = sm[, c("donor", "group")], design = form)
            dds <- DESeq2::DESeq(dds, quiet = TRUE)
            r <- as.data.frame(DESeq2::results(dds, contrast = c("group", higher_lv, lower_lv),
                                               independentFiltering = FALSE))
            r <- r[!is.na(r$pvalue), , drop = FALSE]
            out <- data.frame(g = rownames(r), stringsAsFactors = FALSE)
            out$lfc <- r$log2FoldChange; out$p <- r$pvalue; out$padj <- r$padj
            out$AveExpr <- log2(r$baseMean + 1); out$stat <- r$stat
          }
          out
        }, error = function(e) {
          lg(sprintf("Test failed for %s: %s", tag, conditionMessage(e)), "ERROR"); NULL
        })

        if (is.null(res)) { add_summary(cd, ct, comp_name, "failed", "test error (see log)", n_donors); n_failed <- n_failed + 1; next }
        if (nrow(res) == 0) { skip(cd, ct, comp_name, "no results returned", n_donors); next }

        # ---- assemble in the RunPairwiseDE format -------------------------------------
        de_res <- data.frame(res$g, stringsAsFactors = FALSE)
        colnames(de_res) <- label_col
        de_res$cell_type  <- ct
        de_res$comparison <- comp_name
        de_res$group1     <- higher_lv
        de_res$group2     <- lower_lv
        de_res[[pval_col]]   <- res$p
        de_res[[log2fc_col]] <- res$lfc
        de_res[[padj_col]]   <- res$padj
        de_res$AveExpr <- res$AveExpr
        de_res$stat    <- res$stat
        de_res$condition <- cd
        de_res$n_donors_paired <- n_donors
        de_res <- de_res[order(de_res[[pval_col]]), , drop = FALSE]
        rownames(de_res) <- NULL

        results_list[[paste(ct, comp_name, sep = "__")]] <- de_res
        pb_store[[paste(ct, comp_name, sep = "__")]] <- list(counts = pb_sub, meta = sm, design = design)
        n_run <- n_run + 1
        lg(sprintf("%s: %d genes tested.", tag, nrow(de_res)), "DONE")

        out_dir <- file.path(output_prefix, comp_name, ct)
        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
        file_prefix <- paste(comp_name, ct, sep = "__")

        if (write_tsv || write_xlsx)
          write_table(de_res, file.path(out_dir, paste0(file_prefix, "__results_raw")),
                      tsv = write_tsv, xlsx = write_xlsx, log = verbose)

        filtered_res <- de_res[
          !is.na(de_res[[log2fc_col]]) & !is.na(de_res[[padj_col]]) &
            abs(de_res[[log2fc_col]]) > filter_log2fc & de_res[[padj_col]] < filter_padj, , drop = FALSE]

        if (write_tsv || write_xlsx)
          write_table(filtered_res, file.path(out_dir, paste0(file_prefix, "__results_filtered")),
                      tsv = write_tsv, xlsx = write_xlsx, log = verbose)

        lg(sprintf("%s: %d genes pass filter (|log2FC| > %.2f, padj < %.3g).",
                   tag, nrow(filtered_res), filter_log2fc, filter_padj), "INFO")
        add_summary(cd, ct, comp_name, "tested", "", n_donors, nrow(de_res), nrow(filtered_res))

        if (write_pseudobulk) {
          write_table(data.frame(gene = rownames(pb_sub), pb_sub, check.names = FALSE),
                      file.path(out_dir, paste0(file_prefix, "__pseudobulk_counts")), tsv = TRUE, xlsx = FALSE, log = FALSE)
          write_table(data.frame(pseudobulk = rownames(sm), sm),
                      file.path(out_dir, paste0(file_prefix, "__sample_metadata")), tsv = TRUE, xlsx = FALSE, log = FALSE)
          write_table(data.frame(pseudobulk = rownames(design), design, check.names = FALSE),
                      file.path(out_dir, paste0(file_prefix, "__design_matrix")), tsv = TRUE, xlsx = FALSE, log = FALSE)
        }

        # ---- volcano --------------------------------------------------------------------
        if (make_volcano) {
          lg(sprintf("Building volcano plot: %s", tag), "PLOT")
          volcano_plot <- tryCatch({
            .make_pairwise_volcano(
              de_res = de_res[!is.na(de_res[[padj_col]]), , drop = FALSE],
              group1 = higher_lv, group2 = lower_lv,
              comp_name = comp_name, ct = ct,
              log2fc_col = log2fc_col, padj_col = padj_col, label_col = label_col,
              fc_thresh = filter_log2fc, label_thresh = volcano_label_thresh,
              xlims = volcano_xlims, ylims = volcano_ylims, top_n_labels = volcano_top_n_labels)
          }, error = function(e) {
            m <- sprintf("Volcano plot failed for %s: %s [in: %s]", tag, conditionMessage(e),
                         paste(deparse(conditionCall(e)), collapse = " ")[1])
            lg(m, "ERROR"); plot_failures <<- c(plot_failures, m); NULL
          })

          if (!is.null(volcano_plot)) {
            vol_file <- file.path(out_dir, paste0(file_prefix, "__volcano"))
            ok <- tryCatch({
              plot_pdf_and_png(plot = volcano_plot, filename = vol_file,
                               h = volcano_height, w = volcano_width, res = volcano_res, log = verbose)
              TRUE
            }, error = function(e) {
              m <- sprintf("Saving volcano failed for %s: %s", tag, conditionMessage(e))
              lg(m, "ERROR"); plot_failures <<- c(plot_failures, m); FALSE
            })
            if (ok && file.exists(paste0(vol_file, ".png"))) n_plots <- n_plots + 1
            if (show_plots) print(volcano_plot)
          }
        }
      }
    }
  }

  # ---- summary + combined outputs -------------------------------------------------------
  summary_df <- if (length(summ) > 0) do.call(rbind, summ) else data.frame()
  rownames(summary_df) <- NULL
  if (nrow(summary_df) > 0)
    write_table(summary_df, file.path(output_prefix, "clonesize_summary"),
                tsv = TRUE, xlsx = write_xlsx, log = verbose)

  combined_results <- if (length(results_list) > 0) do.call(rbind, results_list) else data.frame()
  rownames(combined_results) <- NULL
  if (nrow(combined_results) > 0)
    write_table(combined_results, file.path(output_prefix, "clonesize_results_combined"),
                tsv = TRUE, xlsx = FALSE, log = verbose)

  elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)
  lg(sprintf("Finished clone-size pseudobulk DE: %d tests completed, %d skipped, %d failed, in %s seconds.",
             n_run, n_skipped, n_failed, elapsed), "DONE")
  if (make_volcano) {
    lg(sprintf("Volcano plots saved: %d of %d completed tests.", n_plots, n_run),
       if (n_plots == n_run && n_run > 0) "DONE" else "WARN")
    if (n_run == 0) lg("No tests completed -- see clonesize_summary.tsv for the reasons.", "WARN")
    for (m in unique(plot_failures)) lg(paste0("  ", m), "ERROR")
  }
  lg("See clonesize_summary.tsv for the reason behind every skipped/failed test.", "INFO")

  obj <- list(combined = combined_results, by_comparison = results_list,
              summary = summary_df, pseudobulk = pb_store, output_prefix = output_prefix)
  saveRDS(obj, file.path(output_prefix, "clonesize_de_object.rds"))
  invisible(obj)
}


#' Run clone-size pseudobulk DE with a minimal call
#'
#' The three things you normally change are direct arguments; everything else
#' (sample_col, celltype_col, condition_col, assay, thresholds, volcano
#' settings, ...) comes from `CFG`. Extra named arguments are passed on to
#' `RunPairwiseCloneSizePseudobulkDE()` and override CFG.
#'
#' @param condition Condition value(s) used to subset the object, e.g.
#'   `"Disease A"`. NULL = every condition, each analysed separately.
#' @param clone_col Metadata column holding the clone-size group of each cell.
#' @param clone_levels The clone-size groups to compare, reference first.
#'   Two levels = one comparison; more = all pairwise comparisons.
#'
#' Optional CFG fields (defaults in brackets):
#'   CFG$sample_col, CFG$celltype_col, CFG$condition_col   (required)
#'   CFG$cs_output_prefix [paste0(CFG$de_output_prefix, "_clonesize")]
#'   CFG$pb_method ["edgeR"], CFG$cs_min_cells [10], CFG$cs_min_donors [3],
#'   CFG$pb_show_plots [FALSE], CFG$pb_print_design [TRUE]
#' @export
RunCloneSizePseudobulkDE <- function(
    condition = NULL,
    clone_col = CFG$clone_col,
    clone_levels = CFG$clone_levels,
    cfg = CFG,
    ...
) {

  if (is.null(cfg$seurat_obj)) stop("CFG$seurat_obj is NULL -- set it to your Seurat object.")
  if (is.null(clone_col)) stop("Supply 'clone_col' (or set CFG$clone_col).")
  if (is.null(clone_levels)) stop("Supply 'clone_levels' (or set CFG$clone_levels).")

  args <- list(
    seurat_obj    = cfg$seurat_obj,
    condition     = condition,
    clone_col     = clone_col,
    clone_levels  = clone_levels,
    output_prefix = .cs_null(cfg$cs_output_prefix, paste0(cfg$de_output_prefix, "_clonesize")),
    sample_col    = cfg$sample_col,
    celltype_col  = cfg$celltype_col,
    condition_col = cfg$condition_col,
    assay         = cfg$assay,
    method        = .cs_null(cfg$pb_method, "edgeR"),
    min_cells     = .cs_null(cfg$cs_min_cells, 10),
    min_donors    = .cs_null(cfg$cs_min_donors, 3),
    filter_log2fc = cfg$filter_log2fc,
    filter_padj   = cfg$filter_padj,
    log2fc_col    = cfg$log2fc_col,
    padj_col      = cfg$padj_col,
    label_col     = cfg$label_col,
    volcano_top_n_labels = cfg$volcano_top_n_labels,
    volcano_height = cfg$volcano_height,
    volcano_width  = cfg$volcano_width,
    volcano_res    = cfg$volcano_res,
    show_plots     = .cs_null(cfg$pb_show_plots, FALSE),
    print_design   = .cs_null(cfg$pb_print_design, TRUE),
    verbose        = cfg$verbose
  )

  extra <- list(...)
  args[names(extra)] <- extra
  args <- args[!vapply(args, is.null, logical(1))]   # unset CFG fields fall back to function defaults

  do.call(RunPairwiseCloneSizePseudobulkDE, args)
}


# -----------------------------------------------------------------------------
# Example
# -----------------------------------------------------------------------------
# (one-time CFG setup: sample_col, celltype_col, condition_col already set)
# CFG$sample_col <- "donor_id"
#
# # Hyperexpanded vs Single, in Disease A only:
# res <- RunCloneSizePseudobulkDE(
#   condition    = "Disease A",
#   clone_col    = "cloneSize",
#   clone_levels = c("Single", "Hyperexpanded")     # reference first
# )
#
# # Three levels (all pairwise), two conditions:
# res <- RunCloneSizePseudobulkDE(
#   condition    = c("Control", "Disease A"),
#   clone_col    = "cloneSize",
#   clone_levels = c("Single", "Medium", "Large")
# )
#
# # Then the chord diagram across conditions (see de_chord_functions.R):
# CFG$chord_input_prefix <- CFG$cs_output_prefix
# CFG$chord_comparisons  <- c(
#   Control     = "Control_Hyperexpanded_vs_Single",
#   `Disease A` = "Disease_A_Hyperexpanded_vs_Single"
# )