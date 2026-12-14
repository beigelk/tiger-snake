###############################################################################
# Rule:     trajectory
# Purpose:  Monocle3 trajectory and pseudotime on the analysis UMAP (optional)
#
# Description:
#   From dev/trajectory.R, with its bugs fixed: learn_graph() never ran
#   (partition_trajectory was TRUE but tested against 'y'/'n'), the PCA was
#   looked up as '<normalization>.pca', and figures went to a hard-coded
#   folder. The cell_data_set is built directly (no SeuratWrappers) from the
#   RNA counts and the object's UMAP. Partitions come from a tab-separated
#   file with columns <celltype_col> and partition (each cell type in one
#   partition), or are all one partition. Cells of root_celltypes (if given)
#   are the pseudotime root.
#
# Methods:
#   A trajectory was learned with Monocle3 (cluster_cells, learn_graph) on the
#   analysis UMAP, and pseudotime was computed from the root cells in the
#   settings (order_cells).
#
# Inputs:   snakemake@input$seurat_obj
# Params:   unit (celltype_col, partition_file, root_celltypes, reduction,
#           use_partition), figure_prefix
# Outputs:  cds (qs2), pseudotime (TSV), figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(qs2)
  library(ggplot2)
})

u <- smk@params$unit
ct_col <- u$celltype_col
reduction <- u$reduction %||% "umap"
seu <- qs2::qs_read(smk@input$seurat_obj)
if (!ct_col %in% colnames(seu@meta.data)) stop(sprintf("Column '%s' is not in the analysis object", ct_col))
if (!reduction %in% Reductions(seu)) stop(sprintf("Reduction '%s' is not in the analysis object", reduction))

# Partitions: from the file, or one partition
meta <- seu@meta.data
if (!is.null(u$partition_file)) {
  parts <- unique(read.delim(u$partition_file)[, c(ct_col, "partition")])
  if (anyDuplicated(parts[[ct_col]])) stop("Each cell type must belong to one partition in ", u$partition_file)
  meta$partition <- as.character(parts$partition[match(as.character(meta[[ct_col]]), parts[[ct_col]])])
  if (anyNA(meta$partition)) stop("Cell types missing from the partition file: ",
                                  paste(unique(meta[[ct_col]][is.na(meta$partition)]), collapse = ", "))
} else {
  meta$partition <- "1"
}

counts <- LayerData(JoinLayers(seu[["RNA"]]), layer = "counts")
cds <- new_cell_data_set(counts, cell_metadata = meta,
                         gene_metadata = data.frame(gene_short_name = rownames(counts), row.names = rownames(counts)))
reducedDims(cds)[["UMAP"]] <- Embeddings(seu, reduction)[colnames(cds), 1:2]
cds <- cluster_cells(cds, reduction_method = "UMAP")
cds@clusters[["UMAP"]]$partitions <- factor(setNames(meta$partition, colnames(cds)))
cds <- learn_graph(cds, use_partition = isTRUE(u$use_partition %||% TRUE))

root <- if (!is.null(u$root_celltypes)) colnames(cds)[meta[[ct_col]] %in% unlist(u$root_celltypes)] else NULL
if (!is.null(root) && length(root) == 0) stop("No cells of root_celltypes in ", ct_col)
if (is.null(root)) {
  log_message("No root_celltypes: pseudotime is not computed", "WARN")
} else {
  cds <- order_cells(cds, root_cells = root)
}

dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
fig <- function(g, name, caption) plot_pdf_and_png(g, file.path(smk@output$figures, paste0(smk@params$figure_prefix, "__", u$id, "__", name)),
                                             h = 7, w = 9, caption = caption)
fig(plot_cells(cds, color_cells_by = ct_col, label_groups_by_cluster = FALSE, label_branch_points = TRUE,
               label_roots = TRUE, label_leaves = TRUE, group_label_size = 4), "monocle3_celltypes",
    sprintf("Monocle3 trajectory (learn_graph) on the UMAP, cells coloured by %s; branch points, roots and leaves labelled.", ct_col))
fig(plot_cells(cds, color_cells_by = "partition", label_groups_by_cluster = FALSE), "monocle3_partitions",
    "Monocle3 partitions used for the trajectory.")
pt <- data.frame(cell = colnames(cds), celltype = meta[[ct_col]], partition = meta$partition)
if (!is.null(root)) {
  fig(plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE), "monocle3_pseudotime",
      "Monocle3 pseudotime from the root cell types.")
  pt$pseudotime <- pseudotime(cds)[pt$cell]
}
write.table(pt, smk@output$pseudotime, sep = "\t", quote = FALSE, row.names = FALSE)
qs2::qs_save(cds, smk@output$cds)
log_message("Done", "DONE")
