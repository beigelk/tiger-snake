###############################################################################
# File:     seurat_helpers.R
# Purpose:  Seurat steps used by more than one tiger-snake script
#
# Description:
#   get_pcs(), process_seurat() and make_qc_plots() from the old
#   scripts/utils/utils_seurat.R, with the mitochondrial pattern and the
#   cluster resolution as arguments (they were hard-coded) and get_pcs()
#   no longer returning NA when one of its two rules finds nothing.
#
# Usage (in a rule's script, after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "seurat_helpers.R"))
###############################################################################

#' Number of principal components to keep
#'
#' The smaller of: the first PC where cumulative variance passes 90% and the
#' PC's own share is under 5%; and the last PC after which the drop between
#' consecutive PCs is over 0.1 percentage points. Uses every PC when neither
#' rule finds one (the original returned NA there and the next step failed).
#'
#' @param seurat.obj Seurat object with a `pca` reduction.
#'
#' @return Integer number of PCs.
get_pcs <- function(seurat.obj) {
  pct  <- seurat.obj[["pca"]]@stdev / sum(seurat.obj[["pca"]]@stdev) * 100
  cumu <- cumsum(pct)
  co1  <- which(cumu > 90 & pct < 5)[1]
  co2  <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
  pcs  <- suppressWarnings(min(c(co1, co2), na.rm = TRUE))
  if (!is.finite(pcs)) {
    pcs <- length(pct)
    log_message(sprintf("No PC cut-off found; using all %d PCs", pcs), "WARN")
  }
  log_message(sprintf("Selected PCs: %d", pcs), "INFO")
  as.integer(pcs)
}


#' Add percent.mt, optionally filter, then normalise, cluster and run UMAP
#'
#' @param seurat.obj Seurat object.
#' @param filters List with `nCount_RNA_min`, `nFeature_RNA_min`,
#'   `nFeature_RNA_max` and `percent_mt_max`, or NULL for no filtering.
#' @param mt.pattern Character. Regex for mitochondrial genes.
#' @param resolution Numeric. FindClusters resolution.
#'
#' @return The processed (and filtered) Seurat object.
process_seurat <- function(seurat.obj, filters = NULL, mt.pattern = "^MT-", resolution = 0.8) {
  seurat.obj$percent.mt <- PercentageFeatureSet(seurat.obj, pattern = mt.pattern)

  if (is.null(filters)) {
    log_message("Processing object without filtering", "INFO")
  } else {
    log_message(sprintf(
      "Filtering nCount_RNA > %s & nFeature_RNA > %s & nFeature_RNA < %s & percent.mt < %s",
      filters$nCount_RNA_min, filters$nFeature_RNA_min, filters$nFeature_RNA_max, filters$percent_mt_max
    ), "INFO")
    keep <- seurat.obj$nCount_RNA > filters$nCount_RNA_min &
      seurat.obj$nFeature_RNA > filters$nFeature_RNA_min &
      seurat.obj$nFeature_RNA < filters$nFeature_RNA_max &
      seurat.obj$percent.mt < filters$percent_mt_max
    seurat.obj <- subset(seurat.obj, cells = colnames(seurat.obj)[keep])
  }

  npcs <- min(50, ncol(seurat.obj) - 1)
  seurat.obj <- seurat.obj %>%
    NormalizeData(verbose = FALSE) %>%
    FindVariableFeatures(verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = npcs, verbose = FALSE)

  pcs <- get_pcs(seurat.obj)

  seurat.obj %>%
    FindNeighbors(dims = 1:pcs, verbose = FALSE) %>%
    FindClusters(resolution = resolution, verbose = FALSE) %>%
    RunUMAP(dims = 1:pcs, reduction = "pca", verbose = FALSE)
}


#' Write a sample's QC plots (cluster UMAP and violins of the QC metrics) to one PDF
#'
#' @param seurat.obj Seurat object processed by `process_seurat()`.
#' @param filename Character. Output PDF.
#' @param plot.label Character. Subtitle, e.g. the thresholds used.
#'
#' @return NULL, invisibly.
make_qc_plots <- function(seurat.obj, filename, plot.label = "No filtering") {
  sample <- seurat.obj@project.name
  DefaultAssay(seurat.obj) <- "RNA"

  umap.clust <- DimPlot(seurat.obj, group.by = "seurat_clusters") +
    labs(title = sample, subtitle = plot.label)

  vln.rna <- cowplot::plot_grid(
    ggplot() +
      labs(title = sample, subtitle = plot.label) +
      theme(plot.title = element_text(size = 15, vjust = -0.5, face = "bold")),
    VlnPlot(seurat.obj, features = c("nCount_RNA", "nFeature_RNA", "percent.mt")),
    ncol = 1,
    rel_heights = c(0.05, 1)
  )

  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(file = filename, width = 10, height = 8)
  print(umap.clust)
  print(vln.rna)
  grDevices::dev.off()
  log_message(sprintf("Saved QC plots to %s", filename), "PLOT")
  invisible(NULL)
}
