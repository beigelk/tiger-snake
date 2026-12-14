###############################################################################
# Rule:     de_heatmap
# Purpose:  Heatmap of the top up genes per cell type, one per comparison of a
#           DE result
#
# Description:
#   From de_gene_heatmap.R (the part the old diff_exp_heatmap rule ran; the
#   commented-out experiments below it were dropped). Average expression by
#   cell type and group, row-scaled.
#
# Methods:
#   For each comparison of the DE result, the top up-regulated genes per cell
#   type were shown in a heatmap of scaled average expression.
#
# Inputs:   snakemake@input$seurat_obj, de (combined DE table)
# Params:   kind, unit, heatmap (visualization.heatmap), figure_prefix
# Outputs:  figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages(library(qs2))
source(file.path(lib, "plots.R"))

u <- smk@params$unit
h <- smk@params$heatmap
seu <- qs2::qs_read(smk@input$seurat_obj)
de <- readr::read_tsv(smk@input$de, show_col_types = FALSE)
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
cond <- if (smk@params$kind == "clone_size") u$clone_col else u$condition_col
for (cmp in unique(de$comparison)) {
  d <- de[de$comparison == cmp, ]
  obj <- seu
  if (smk@params$kind == "clone_size" || (!is.null(u$group_by))) {
    # within-condition comparisons: only that condition's cells
    by <- if (smk@params$kind == "clone_size") u$condition_col else u$group_by
    pref <- sub(paste0("_", d$group1[1], "_vs_.*"), "", cmp)
    keep <- gsub("[^A-Za-z0-9.+-]+", "_", as.character(seu@meta.data[[by]])) == pref
    if (any(keep)) obj <- subset(seu, cells = colnames(seu)[keep])
  }
  de_top_heatmap(obj, d, cmp, u$celltype_col, cond, h$top_n, h$padj,
                 file.path(smk@output$figures, paste(smk@params$figure_prefix, cmp, "top_DE_heatmap", sep = "__")))
}
log_message("Done", "DONE")
