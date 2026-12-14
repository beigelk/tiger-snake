###############################################################################
# Rule:     de_pseudobulk
# Purpose:  Pseudobulk DE (edgeR QL or DESeq2) between every pair of levels of
#           one column, per cell type, with sample-level covariates
#
# Description:
#   From diff_exp_pseudobulk.smk and RunPseudobulkDE() (pseudobulk.R,
#   dev/tcell_pseudobulk.R); the work is RunPairwisePseudobulkDE() in
#   workflow/lib/R/pseudobulk.R. One unit = one group_by x celltype_col of an
#   analysis' pseudobulk_info; its meta_col list are the covariates and
#   sample_col the replicate.
#
# Methods:
#   Counts were summed per sample and cell type (pseudobulk). Differential
#   expression between each pair of levels of the comparison column was tested
#   per cell type with the method in the settings (edgeR quasi-likelihood or
#   DESeq2), with the sample-level covariates in the settings. P-values were
#   adjusted with the Benjamini-Hochberg method, and genes were called
#   significant at the thresholds in the settings.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   unit, de (analysis.de settings)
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
source(file.path(lib, "pseudobulk.R"))

u <- smk@params$unit
s <- smk@params$de
seu <- qs2::qs_read(smk@input$seurat_obj)
for (c in c(u$condition_col, u$celltype_col, u$sample_col, unlist(u$covariates))) {
  if (!c %in% colnames(seu@meta.data)) stop(sprintf("Column '%s' is not in the analysis object", c))
}
v <- seu@meta.data[[u$condition_col]]
lv <- if (!is.null(u$condition_levels)) unlist(u$condition_levels) else if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v[!is.na(v)])))

res <- RunPairwisePseudobulkDE(
  seurat_obj = seu, sample_col = u$sample_col, celltype_col = u$celltype_col,
  condition_col = u$condition_col, condition_levels = lv, covariates = unlist(u$covariates),
  output_prefix = smk@output$results, assay = s$assay, method = u$method,
  min_cells = u$min_cells, min_samples = u$min_samples,
  filter_log2fc = s$filter_log2fc, filter_padj = s$filter_padj,
  write_xlsx = isTRUE(s$write_xlsx), make_volcano = isTRUE(s$volcano), volcano_top_n_labels = s$volcano_top_n_labels,
  print_design = FALSE
)
combined <- if (is.null(res$combined)) data.frame() else res$combined
write.table(combined, smk@output$combined, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("%d result rows", nrow(combined)), "DONE")
