###############################################################################
# File:     plots.R
# Purpose:  Figures drawn from an analysis object: split UMAPs, gene-list dot
#           plots and top-DE-gene heatmaps
#
# Description:
#   umap_split()        from make_umaps.R (plot_umaps(): one panel per group,
#                       side by side); Seurat DimPlot instead of scplotter,
#                       which conda does not have.
#   genelist_dotplot()  from make_cytokine_heatmaps.R (exp_dotplot()): genes
#                       by condition x cell type, clustered dot plot
#                       (scCustomize when installed, else Seurat DotPlot) and
#                       a stacked violin plot. Any number of cell-type groups
#                       and conditions (was fixed at 2 x 3).
#   de_top_heatmap()    from de_gene_heatmap.R (the part that ran): top-n
#                       up genes per cell type of one comparison, average
#                       expression by cell type and group, row-scaled.
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "plots.R"))
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(patchwork)
})


#' Order of a metadata column: its factor levels, else sorted values
#'
#' @param v Vector.
#' @return Character vector.
levels_or_sorted <- function(v) {
  if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v[!is.na(v)])))
}


#' UMAP coloured by one column, one panel per value of another
#'
#' @param seu Seurat object.
#' @param group_by Column for the colours (e.g. a cell-type label).
#' @param split_by Column for the panels (NULL = one panel).
#' @param split_levels Panels to draw, in order (default: every value).
#' @param colors Optional colours for the group_by values.
#' @param reduction Reduction name. Default "umap".
#' @return A ggplot / patchwork.
umap_split <- function(seu, group_by, split_by = NULL, split_levels = NULL, colors = NULL, reduction = "umap") {
  lv <- levels_or_sorted(seu@meta.data[[group_by]])
  seu@meta.data[[group_by]] <- factor(as.character(seu@meta.data[[group_by]]), levels = lv)
  pal <- if (!is.null(colors)) setNames(rep_len(unlist(colors), length(lv)), lv) else NULL
  one <- function(obj, title, legend) {
    g <- DimPlot(obj, reduction = reduction, group.by = group_by, shuffle = TRUE, raster = FALSE) +
      ggtitle(title) + labs(color = group_by) +
      guides(color = guide_legend(ncol = 1, override.aes = list(size = 3))) +
      theme(plot.title = element_text(size = 14, face = "bold"))
    if (!is.null(pal)) g <- g + scale_color_manual(values = pal, drop = FALSE)
    if (!legend) g <- g + NoLegend()
    g
  }
  if (is.null(split_by)) return(one(seu, group_by, TRUE))
  panels <- if (!is.null(split_levels)) unlist(split_levels) else levels_or_sorted(seu@meta.data[[split_by]])
  plots <- lapply(seq_along(panels), function(i) {
    cells <- colnames(seu)[as.character(seu@meta.data[[split_by]]) %in% panels[i]]
    one(subset(seu, cells = cells), panels[i], i == length(panels))
  })
  wrap_plots(plots, nrow = 1)
}


#' Dot plot and stacked violin plot of a gene list by condition x cell type
#'
#' @param seu Seurat object.
#' @param genes Character vector (genes missing from the object are dropped).
#' @param condition_col Condition column.
#' @param celltype_col Cell-type column.
#' @param celltypes Optional cell types to keep, in order (a list of groups is
#'   flattened, as before).
#' @param filename Output path without extension; "__dotplot" and "__vlnplot"
#'   are added.
#' @param height,width Inches.
#' @return Invisibly, the genes plotted.
genelist_dotplot <- function(seu, genes, condition_col, celltype_col, celltypes = NULL, filename,
                             height = 5, width = 12) {
  genes <- unique(genes[genes %in% rownames(seu)])
  if (length(genes) == 0) stop("None of the genes are in the object")
  if (!is.null(celltypes)) {
    celltypes <- unlist(celltypes)
    seu <- subset(seu, cells = colnames(seu)[as.character(seu@meta.data[[celltype_col]]) %in% celltypes])
  } else {
    celltypes <- levels_or_sorted(seu@meta.data[[celltype_col]])
  }
  conds <- levels_or_sorted(seu@meta.data[[condition_col]])
  combo <- paste0(as.character(seu@meta.data[[condition_col]]), "_", as.character(seu@meta.data[[celltype_col]]))
  combo_lv <- as.vector(t(outer(celltypes, conds, function(ct, cd) paste0(cd, "_", ct))))
  seu$condition_celltype <- factor(combo, levels = combo_lv[combo_lv %in% combo])
  Idents(seu) <- "condition_celltype"

  dot <- if (requireNamespace("scCustomize", quietly = TRUE) && requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    p <- scCustomize::Clustered_DotPlot(seu, features = genes, group.by = "condition_celltype",
                                        cluster_feature = FALSE, cluster_ident = FALSE, plot_padding = TRUE)
    if (inherits(p, "list")) p[[length(p)]] else p
  } else {
    DotPlot(seu, features = genes, group.by = "condition_celltype") + RotatedAxis() + coord_flip()
  }
  if (inherits(dot, "HeatmapList") || inherits(dot, "Heatmap")) {
    # ComplexHeatmap object: draw it through a grob so plot_pdf_and_png can print it
    dot <- grid::grid.grabExpr(ComplexHeatmap::draw(dot))
    dot <- patchwork::wrap_elements(full = dot)
  }
  plot_pdf_and_png(dot, paste0(filename, "__dotplot"), h = height, w = width,
                   caption = "Dot plot of the selected genes by condition and cell type: dot size is the percent of expressing cells, colour is scaled average expression.")
  vln <- VlnPlot(seu, features = genes, group.by = "condition_celltype", stack = TRUE, flip = TRUE) + NoLegend()
  plot_pdf_and_png(vln, paste0(filename, "__vlnplot"), h = height + 0.25 * length(genes), w = width,
                   caption = "Stacked violin plots of normalized expression of the selected genes by condition and cell type.")
  invisible(genes)
}


#' Heatmap of the top up genes per cell type of one comparison
#'
#' @param seu Seurat object.
#' @param de Combined DE table (gene, cell_type, comparison, group1, group2, avg_log2FC, p_val_adj).
#' @param comparison Comparison name.
#' @param celltype_col Cell-type column of the object (values = de$cell_type).
#' @param condition_col Condition column (columns are cell type x condition), or NULL.
#' @param top_n Genes per cell type. Default 10.
#' @param padj Only genes below this padj. Default 0.05.
#' @param filename Output path without extension.
#' @return Invisibly, the matrix drawn (NULL when no gene passes).
de_top_heatmap <- function(seu, de, comparison, celltype_col, condition_col = NULL, top_n = 10, padj = 0.05,
                           filename) {
  d <- de[de$comparison == comparison & de$avg_log2FC > 0 & !is.na(de$p_val_adj) & de$p_val_adj < padj, ]
  top <- d %>% group_by(cell_type) %>% arrange(desc(avg_log2FC), .by_group = TRUE) %>% slice_head(n = top_n) %>% ungroup()
  genes <- unique(top$gene)
  if (length(genes) < 2) {
    log_message(sprintf("%s: fewer than 2 genes pass; no heatmap", comparison), "WARN")
    return(invisible(NULL))
  }
  groups <- unique(c(d$group1, d$group2))
  if (!is.null(condition_col) && all(groups %in% seu@meta.data[[condition_col]])) {
    seu <- subset(seu, cells = colnames(seu)[as.character(seu@meta.data[[condition_col]]) %in% groups])
    by <- c(celltype_col, condition_col)
  } else {
    by <- celltype_col
  }
  avg <- AverageExpression(seu, assays = "RNA", features = genes, group.by = by, layer = "data")$RNA
  m <- t(scale(t(as.matrix(avg))))
  m[is.na(m)] <- 0
  pdf(paste0(filename, ".pdf"), height = 2 + nrow(m) * 0.18, width = 3 + ncol(m) * 0.35)
  pheatmap::pheatmap(m, cluster_rows = TRUE, cluster_cols = FALSE, fontsize = 8, main = comparison)
  dev.off()
  png(paste0(filename, ".png"), height = 2 + nrow(m) * 0.18, width = 3 + ncol(m) * 0.35, units = "in", res = 300)
  pheatmap::pheatmap(m, cluster_rows = TRUE, cluster_cols = FALSE, fontsize = 8, main = comparison)
  dev.off()
  log_message(sprintf("Heatmap of %d genes: %s", length(genes), filename), "PLOT")
  invisible(m)
}
