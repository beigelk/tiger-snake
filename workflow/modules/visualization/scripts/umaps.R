###############################################################################
# Rule:     umaps
# Purpose:  UMAPs of an analysis object, coloured by a label and split into
#           one panel per group
#
# Description:
#   From make_umaps.R (plot_umaps()). One figure per entry of
#   visualization.umaps: {group_by, split_by, split_levels, colors}. A column
#   missing from this analysis object is skipped with a warning (the list is
#   shared by every analysis).
#
# Methods:
#   UMAPs of the analysis object were drawn, coloured by the label in the
#   settings and split into one panel per group.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   umaps, figure_prefix
# Outputs:  figures (folder), done (TSV of figures written)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages(library(qs2))
source(file.path(lib, "plots.R"))

seu <- qs2::qs_read(smk@input$seurat_obj)
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
done <- character()
for (u in smk@params$umaps) {
  cols <- c(u$group_by, u$split_by)
  miss <- setdiff(cols, colnames(seu@meta.data))
  if (length(miss)) {
    log_message(sprintf("UMAP of %s skipped: %s not in this object", u$group_by, paste(miss, collapse = ", ")), "WARN")
    next
  }
  n <- if (is.null(u$split_by)) 1 else length(u$split_levels %||% unique(seu@meta.data[[u$split_by]]))
  name <- paste0(smk@params$figure_prefix, "__UMAP_", u$group_by, if (!is.null(u$split_by)) paste0("_by_", u$split_by) else "")
  g <- umap_split(seu, u$group_by, u$split_by, u$split_levels, u$colors)
  plot_pdf_and_png(g, file.path(smk@output$figures, name), h = 5.5, w = 5 * n + 2.5,
                   caption = sprintf("UMAP of the %s object, cells coloured by %s%s.", smk@wildcards$analysis, u$group_by,
                                     if (!is.null(u$split_by)) paste0(", one panel per ", u$split_by) else ""))
  done <- c(done, name)
}
write.table(data.frame(figure = done), smk@output$done, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("%d UMAP figures", length(done)), "DONE")
