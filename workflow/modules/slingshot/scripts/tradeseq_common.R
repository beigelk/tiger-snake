###############################################################################
# File:     tradeseq_common.R
# Purpose:  The cells, genes, pseudotime and weights tradeSeq is fitted on,
#           shared by tradeseq_evaluatek and tradeseq_fit
#
# Description:
#   From the "tradeseq-fit" chunk of trajectory_analysis.Rmd: above
#   tradeseq_max_cells, cells are subsampled to the same number per
#   condition; cells with zero weight on every lineage are dropped; genes
#   are the group's variable genes detected in at least tradeseq_min_frac of
#   the cells (was 1%), at most tradeseq_n_genes.
###############################################################################

#' Inputs of fitGAM / evaluateK
#'
#' @param sce SingleCellExperiment from slingshot_fit.
#' @param s Settings of the unit.
#' @param lv Condition levels (control, disease).
#' @return List: counts, pseudotime, weights, conditions, genes, subsampled.
tradeseq_inputs <- function(sce, s, lv) {
  sds <- slingshot::SlingshotDataSet(sce)
  ts_cells <- colnames(sce)
  if (length(ts_cells) > s$tradeseq_max_cells) {
    per_cond <- floor(s$tradeseq_max_cells / 2)
    ts_cells <- unlist(lapply(split(ts_cells, sce$condition), function(cc) if (length(cc) > per_cond) sample(cc, per_cond) else cc))
  }
  idx <- match(ts_cells, colnames(sce))
  pt <- slingshot::slingPseudotime(sds, na = FALSE)[idx, , drop = FALSE]
  w <- slingshot::slingCurveWeights(sds)[idx, , drop = FALSE]
  ok <- rowSums(w) > 0
  idx <- idx[ok]
  pt <- pt[ok, , drop = FALSE]
  w <- w[ok, , drop = FALSE]
  cond <- factor(as.character(sce$condition[idx]), levels = lv)
  counts <- SingleCellExperiment::counts(sce)[, idx]
  hvg <- S4Vectors::metadata(sce)$hvg
  detected <- rownames(counts)[Matrix::rowMeans(counts > 0) >= s$tradeseq_min_frac]
  genes <- utils::head(intersect(hvg, detected), s$tradeseq_n_genes)
  if (length(genes) < 2) stop("Fewer than two variable genes pass tradeseq_min_frac")
  log_message(sprintf("tradeSeq: %d genes, %d cells (%s)", length(genes), ncol(counts),
                      paste(names(table(cond)), table(cond), sep = " = ", collapse = ", ")), "INFO")
  list(counts = counts, pseudotime = pt, weights = w, conditions = cond, genes = genes,
       subsampled = ncol(counts) < ncol(sce))
}
