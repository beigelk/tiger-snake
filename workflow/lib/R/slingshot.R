###############################################################################
# File:     slingshot.R
# Purpose:  Helpers shared by the slingshot module's scripts
#
# Description:
#   From the helper chunk of slingshot-pipeline's trajectory_analysis.Rmd
#   (save_plot, write_tab, get_layer, match_genes, theme_umap, cond_colors,
#   curves_df), adapted to the suite: figures go through plot_pdf_and_png()
#   and tables through write_table() so both get legends in the rule
#   reports, and settings come from the unit (slingshot block + lineage
#   group + slingshot_info entry) instead of config.R.
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))
#   ss <- slingshot_unit(smk)
###############################################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})


#' NULL, an R list or a vector from Snakemake params, as a plain vector
#'
#' @param x Value from smk@params (Python lists arrive as R lists).
#' @return Vector, or NULL when empty.
as_vec <- function(x) {
  if (is.null(x) || length(x) == 0) return(NULL)
  v <- unlist(x, use.names = FALSE)
  if (length(v) == 0) NULL else v
}


#' The unit of a slingshot job: its settings and helpers to write outputs
#'
#' @param smk The snakemake object (from snake_init()).
#' @param out_dir Folder for figures (default: smk@output$figures when the
#'   rule has one).
#' @return List: unit, s (settings), group, control, disease, label (for
#'   titles), colors (named by condition), fig(), tab().
slingshot_unit <- function(smk, out_dir = smk@output$figures) {
  u <- smk@params$unit
  s <- u$settings
  for (k in c("celltypes", "naive_markers", "end_clusters", "marker_panel", "condition_colors", "tradeseq_k_range")) {
    s[[k]] <- as_vec(s[[k]])
  }
  control <- as.character(u$control_level)
  disease <- as.character(u$disease_level)
  cols <- s$condition_colors %||% c("#3B6FB6", "#D1495B")
  if (length(cols) < 2) stop("slingshot condition_colors needs two colours (control, disease)")
  label <- sprintf("%s (%s vs %s)", u$group, disease, control)
  prefix <- paste0(smk@params$figure_prefix %||% "slingshot", "__", u$id, "__")

  fig <- function(p, name, width, height, caption) {
    if (is.null(out_dir)) stop("This rule has no figures output")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    plot_pdf_and_png(p, file.path(out_dir, paste0(prefix, name)), w = width, h = height, res = 200,
                     caption = caption)
  }
  tab <- function(df, path, caption) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    write_table(as.data.frame(df), sub("\\.tsv$", "", path), xlsx = FALSE, caption = caption)
  }
  list(unit = u, s = s, group = u$group, condition_col = u$condition_col, control = control,
       disease = disease, label = label,
       colors = setNames(cols[1:2], c(control, disease)), fig = fig, tab = tab)
}


#' Clean theme for UMAP panels
theme_umap <- function() {
  theme_classic(base_size = 11) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          strip.background = element_blank(), strip.text = element_text(face = "bold"))
}


#' Point size for a scatter of n cells
pt_size_for <- function(n) if (n > 20000) 0.1 else if (n > 5000) 0.3 else 0.6


#' A layer of an assay, Seurat v4 or v5 (joins split v5 layers)
#'
#' @param seu Seurat object.
#' @param assay Assay name.
#' @param layer "counts" or "data".
get_layer <- function(seu, assay, layer) {
  a <- seu[[assay]]
  if (inherits(a, "Assay5")) {
    if (length(SeuratObject::Layers(a, search = layer)) > 1) a <- SeuratObject::JoinLayers(a)
    SeuratObject::LayerData(a, layer = layer)
  } else {
    SeuratObject::GetAssayData(a, slot = layer)
  }
}


#' Genes found in a list of names, case-insensitive (CCR7 vs Ccr7)
match_genes <- function(genes, available) {
  if (is.null(genes)) return(character(0))
  idx <- match(toupper(genes), toupper(available))
  available[idx[!is.na(idx)]]
}


#' Slingshot curves in UMAP coordinates (projected if fitted on PCA)
#'
#' @param sds SlingshotDataSet (or PseudotimeOrdering).
#' @param umap UMAP matrix (cells x 2).
#' @param reduction The reduction Slingshot was fitted on.
curves_df <- function(sds, umap, reduction) {
  if (reduction != "UMAP") sds <- slingshot::embedCurves(sds, umap)
  crvs <- slingshot::slingCurves(sds)
  nms <- names(crvs)
  if (is.null(nms)) nms <- paste0("Lineage", seq_along(crvs))
  do.call(rbind, lapply(seq_along(crvs), function(i) {
    xy <- crvs[[i]]$s[crvs[[i]]$ord, 1:2, drop = FALSE]
    data.frame(UMAP_1 = xy[, 1], UMAP_2 = xy[, 2], Lineage = nms[i])
  }))
}


#' Per-cell UMAP coordinates, cluster, condition and sample of an SCE
cells_df <- function(sce) {
  umap <- SingleCellExperiment::reducedDim(sce, "UMAP")
  data.frame(cell = colnames(sce), UMAP_1 = umap[, 1], UMAP_2 = umap[, 2], cluster = sce$traj_cluster,
             condition = sce$condition, sample = sce$sample)
}


#' Median UMAP position of each cluster (for labels)
cluster_centres <- function(df) {
  aggregate(df[, c("UMAP_1", "UMAP_2")], list(cluster = df$cluster), median)
}


#' A BiocParallel backend for n cores
bp_param <- function(n) {
  if (n <= 1) BiocParallel::SerialParam() else BiocParallel::MulticoreParam(n)
}
