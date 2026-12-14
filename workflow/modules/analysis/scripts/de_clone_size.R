###############################################################################
# Rule:     de_clone_size
# Purpose:  Paired pseudobulk DE between TCR clone-size groups within each
#           condition and cell type
#
# Description:
#   From pseudobulk_clone.R (RunCloneSizePseudobulkDE()) and the clone-size
#   part of dev/tcell_pseudobulk.R; the work is
#   RunPairwiseCloneSizePseudobulkDE() in workflow/lib/R/pseudobulk_clone.R.
#   Comparison names are <condition>_<higher group>_vs_<lower group>.
#
# Methods:
#   Counts of cells with a TCR clonotype were summed per sample, clone-size
#   group and cell type. Within each condition and cell type, clone-size
#   groups were compared with a paired pseudobulk design (sample as a blocking
#   factor), with the method and thresholds in the settings.
#
# Inputs:   snakemake@input$seurat_obj (cells without a clonotype are dropped)
# Params:   unit (clone_col, clone_levels, condition_col, conditions, ...), de
# Outputs:  results (folder), combined (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
})
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
source(file.path(lib, "de.R"))
source(file.path(lib, "pseudobulk_clone.R"))

u <- smk@params$unit
s <- smk@params$de
seu <- qs2::qs_read(smk@input$seurat_obj)
for (c in c(u$clone_col, u$condition_col, u$celltype_col, u$sample_col)) {
  if (!c %in% colnames(seu@meta.data)) stop(sprintf("Column '%s' is not in the analysis object", c))
}

res <- RunPairwiseCloneSizePseudobulkDE(
  seurat_obj = seu, condition = unlist(u$conditions), clone_col = u$clone_col,
  clone_levels = unlist(u$clone_levels), output_prefix = smk@output$results,
  sample_col = u$sample_col, celltype_col = u$celltype_col, condition_col = u$condition_col,
  assay = s$assay, method = u$method, min_cells = u$min_cells, min_donors = u$min_donors,
  filter_log2fc = s$filter_log2fc, filter_padj = s$filter_padj,
  write_xlsx = isTRUE(s$write_xlsx), make_volcano = isTRUE(s$volcano), volcano_top_n_labels = s$volcano_top_n_labels,
  print_design = FALSE
)
combined <- if (is.null(res$combined)) data.frame() else res$combined
write.table(combined, smk@output$combined, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("%d result rows", nrow(combined)), "DONE")
