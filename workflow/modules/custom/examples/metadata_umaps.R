# Example custom script: UMAPs coloured by sample-level metadata and cell
# types split by them (the start of visualization/more_figures.R).
#
# custom:
#   scripts:
#     - name: metadata_umaps
#       script: workflow/modules/custom/examples/metadata_umaps.R
#       params: {columns: [Sex, Race, Ethnicity], celltype_col: Monaco_labels_grouped}
#
# Available here: seu, out_dir, params, lib_dir, log_message(), plot_pdf_and_png().

celltype_col <- params$celltype_col %||% "Monaco_labels"
for (col in unlist(params$columns)) {
  if (!col %in% colnames(seu@meta.data)) {
    log_message(sprintf("No column %s; skipped", col), "WARN")
    next
  }
  plot_pdf_and_png(DimPlot(seu, group.by = col), file.path(out_dir, paste0("UMAP__group_by_", col)), h = 8, w = 8)
  n <- length(unique(seu@meta.data[[col]]))
  p <- DimPlot(seu, group.by = celltype_col, split.by = col) +
    guides(color = guide_legend(ncol = 1, override.aes = list(size = 4)))
  plot_pdf_and_png(p, file.path(out_dir, paste0("UMAP__", celltype_col, "__split_by_", col)), h = 8, w = 5 * n)
}
