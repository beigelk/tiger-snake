###############################################################################
# Rule:     de_sc
# Purpose:  Single-cell DE (Seurat FindMarkers) between every pair of levels
#           of one column, per cell type
#
# Description:
#   From diff_exp.R (dev-kb) and RunDE() (de_and_fgsea.R); the work is
#   RunPairwiseDE() in workflow/lib/R/de.R. One unit = one meta_col x
#   celltype_col (x group_by column) of an analysis' diff_exp_info:
#     meta_comparison  only these two levels (reference first)
#     group_by         run separately within each value of this column; the
#                      value prefixes the comparison name (CH22_Large_vs_Single)
#   Levels come from the column's factor order (first = reference); a
#   character column is sorted.
#
# Methods:
#   Differential expression between each pair of levels of the comparison
#   column was tested per cell type with Seurat FindMarkers, using the test,
#   minimum cell numbers and latent variables in the settings. P-values were
#   adjusted with the Bonferroni method (FindMarkers default). Genes were
#   called significant at the adjusted p-value and log2 fold-change thresholds
#   in the settings.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   unit, de (analysis.de settings)
# Outputs:  results (folder: <comparison>/<cell_type>/... tables and volcanos),
#           combined (TSV, every comparison and cell type)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
})
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
source(file.path(lib, "de.R"))

u <- smk@params$unit
s <- smk@params$de
seu <- qs2::qs_read(smk@input$seurat_obj)
for (c in c(u$condition_col, u$celltype_col, u$group_by)) {
  if (!c %in% colnames(seu@meta.data)) stop(sprintf("Column '%s' is not in the analysis object", c))
}

levels_of <- function(v) if (is.factor(v)) levels(droplevels(v)) else sort(unique(as.character(v[!is.na(v)])))

run_one <- function(obj, prefix) {
  lv <- if (!is.null(u$condition_levels)) unlist(u$condition_levels) else levels_of(obj@meta.data[[u$condition_col]])
  obj <- subset(obj, cells = colnames(obj)[as.character(obj@meta.data[[u$condition_col]]) %in% lv])
  if (length(unique(obj@meta.data[[u$condition_col]])) < 2) {
    log_message(sprintf("%sfewer than two levels of %s; skipped", prefix, u$condition_col), "WARN")
    return(data.frame())
  }
  res <- RunPairwiseDE(
    seurat_obj = obj, celltype_col = u$celltype_col, condition_col = u$condition_col,
    condition_levels = lv, output_prefix = smk@output$results, comparison_prefix = prefix,
    assay = s$assay, test.use = u$test_use, min_cells = u$min_cells, latent.vars = u$latent_vars,
    filter_log2fc = s$filter_log2fc, filter_padj = s$filter_padj,
    write_xlsx = isTRUE(s$write_xlsx), make_volcano = isTRUE(s$volcano), volcano_top_n_labels = s$volcano_top_n_labels
  )
  res$combined
}

dir.create(smk@output$results, recursive = TRUE, showWarnings = FALSE)
if (is.null(u$group_by)) {
  combined <- run_one(seu, "")
} else {
  combined <- do.call(rbind, lapply(levels_of(seu@meta.data[[u$group_by]]), function(g) {
    log_message(sprintf("%s = %s", u$group_by, g), "START")
    obj <- subset(seu, cells = colnames(seu)[as.character(seu@meta.data[[u$group_by]]) %in% g])
    r <- run_one(obj, paste0(gsub("[^A-Za-z0-9.+-]+", "_", g), "_"))
    if (nrow(r)) r$group_by_value <- g
    r
  }))
}
if (is.null(combined) || nrow(combined) == 0) log_message("No comparison could be tested", "WARN")
write.table(if (is.null(combined)) data.frame() else combined, smk@output$combined, sep = "\t", quote = FALSE, row.names = FALSE)
log_message("Done", "DONE")
