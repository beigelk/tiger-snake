###############################################################################
# Rule:     harmonize_seurat
# Purpose:  Normalise the merged object, integrate with Harmony and plot UMAPs
#
# Description:
#   From scripts/integration/harmonize_seurat.R; same steps. Join layers,
#   normalise, variable features, scale, PCA; clusters and UMAP before
#   integration (on get_pcs() PCs); Harmony by integrate.batch_column (was
#   hard-coded Full_ID); UMAP, neighbours and clusters on integrate.dims
#   Harmony dimensions (was hard-coded 20). One UMAP per column in
#   integrate.umap_groups (was orig.ident and Group).
#
# Methods:
#   The merged object was log-normalised, variable features were found, the
#   data were scaled and PCA was run (Seurat). Samples were integrated with
#   Harmony (RunHarmony) on the batch variable in the settings. A shared
#   nearest-neighbour graph, Louvain clusters and a UMAP were computed on the
#   Harmony embedding.
#
# Inputs:   snakemake@input$seurat_obj  merged qs2
# Params:   batch_column, dims, resolution, umap_groups, figure_base
# Outputs:  seurat_obj (qs2), umaps (one PDF + PNG per group column)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(harmony)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "seurat_helpers.R"))


#' UMAP coloured by one metadata column
#'
#' @param seu Seurat object with a `umap` reduction.
#' @param col Character. Metadata column.
#'
#' @return A ggplot.
umap_by <- function(seu, col) {
  DimPlot(seu, reduction = "umap", group.by = col, shuffle = TRUE, label = col != "orig.ident") +
    guides(color = guide_legend(override.aes = list(size = 4), ncol = 1))
}


p <- smk@params
seu <- qs2::qs_read(smk@input$seurat_obj)
log_message(sprintf("Loaded %d cells, %d features", ncol(seu), nrow(seu)), "INFO")

seu <- JoinLayers(seu)
npcs <- min(50, ncol(seu) - 1)
seu <- seu %>%
  NormalizeData(verbose = FALSE) %>%
  FindVariableFeatures(verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = npcs, verbose = FALSE)
pcs <- get_pcs(seu)

log_message("Clusters and UMAP before integration", "INFO")
seu <- seu %>%
  FindNeighbors(dims = 1:pcs, verbose = FALSE) %>%
  FindClusters(resolution = p$resolution, verbose = FALSE) %>%
  RunUMAP(dims = 1:pcs, reduction = "pca", reduction.name = "umap_unintegrated", verbose = FALSE)

if (!p$batch_column %in% colnames(seu@meta.data)) {
  stop(sprintf("integrate.batch_column '%s' is not a metadata column", p$batch_column))
}
log_message(sprintf("Harmony by %s", p$batch_column), "INFO")
seu <- RunHarmony(seu, group.by.vars = p$batch_column, verbose = FALSE)

dims <- 1:min(p$dims, ncol(Embeddings(seu, "harmony")))
seu <- seu %>%
  RunUMAP(reduction = "harmony", dims = dims, verbose = FALSE) %>%
  FindNeighbors(reduction = "harmony", dims = dims, verbose = FALSE) %>%
  FindClusters(resolution = p$resolution, verbose = FALSE)

for (col in p$umap_groups) {
  if (!col %in% colnames(seu@meta.data)) stop(sprintf("integrate.umap_groups column '%s' is not in the metadata", col))
  plot_pdf_and_png(umap_by(seu, col), paste0(p$figure_base, "_", col), h = 15, w = 15,
                   caption = sprintf("UMAP after Harmony integration, cells coloured by %s.", col))
}

qs2::qs_save(object = seu, file = smk@output$seurat_obj)
log_message(sprintf("Saved %s", smk@output$seurat_obj), "DONE")
