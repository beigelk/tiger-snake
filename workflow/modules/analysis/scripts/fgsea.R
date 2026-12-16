###############################################################################
# Rule:     fgsea
# Purpose:  fgsea of every comparison and cell type of one DE unit against one
#           gene-set collection
#
# Description:
#   From RunFgsea() (de_and_fgsea.R) and dev/bcells_pathways.R; the work is
#   RunFgseaDE() in workflow/lib/R/fgsea.R. Genes are ranked by avg_log2FC.
#   The collection is analysis.fgsea.collections.<name>: an msigdbr
#   category/subcategory, or a GMT file (no download at run time).
#
# Methods:
#   Genes of each comparison and cell type were ranked by the statistic in the
#   settings, and enrichment of the gene sets of the collection was tested
#   with fgsea. P-values were adjusted with the Benjamini-Hochberg method.
#
# Inputs:   snakemake@input$de (combined DE table of the unit)
# Params:   unit, collection (name + spec), fgsea (analysis.fgsea settings), msigdbr_cache
# Outputs:  results (folder: <comparison>/<cell_type>/ tables and lollipops),
#           combined (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
  library(fgsea)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "fgsea.R"))

p <- smk@params
de <- read_tsv(smk@input$de, show_col_types = FALSE)
dir.create(smk@output$results, recursive = TRUE, showWarnings = FALSE)

combined <- data.frame()
if (nrow(de) == 0) {
  log_message("The DE table is empty; nothing to test", "WARN")
} else {
  spec <- p$collection$spec
  pathways <- get_msigdb_pathways(
    species = p$fgsea$species, category = spec$category, subcategory = spec$subcategory, gmt = spec$gmt,
    cache_dir = smk@params$msigdbr_cache
  )
  res <- RunFgseaDE(
    de_results = de, pathways = pathways, pathway_name = p$collection$name,
    output_prefix = smk@output$results, min_size = p$fgsea$min_size, max_size = p$fgsea$max_size,
    padj_thresh = p$fgsea$padj_thresh, top_n = p$fgsea$top_n, write_xlsx = isTRUE(p$fgsea$write_xlsx),
    make_plots = isTRUE(p$fgsea$plots)
  )
  if (!is.null(res$combined) && nrow(res$combined) > 0) {
    combined <- res$combined
    combined$leadingEdge <- vapply(combined$leadingEdge, paste, character(1), collapse = ";")
  }
}
write.table(combined, smk@output$combined, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("%d pathway rows", nrow(combined)), "DONE")
