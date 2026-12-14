###############################################################################
# Rule:     enrichment_ora, enrichment_gsea
# Purpose:  clusterProfiler GO over-representation (up and down genes) or GO
#           GSEA for every comparison and cell type of one DE unit
#
# Description:
#   From dev/bcells_clusters_profiler.R; the work is RunClusterProfilerORA()
#   and RunClusterProfilerGSEA() in workflow/lib/R/clusterprofiler.R. The
#   rule passes method = "ora" or "gsea". The OrgDb package (org.Hs.eg.db by
#   default) and GO.db must be in the env.
#
# Methods:
#   For each comparison and cell type, Gene Ontology enrichment was tested
#   with clusterProfiler: over-representation (enrichGO) of the significant up
#   and down genes against the tested genes, or gene set enrichment (gseGO) of
#   the ranked genes, as set in the settings. P-values were adjusted with the
#   Benjamini-Hochberg method.
#
# Inputs:   snakemake@input$de (combined DE table of the unit)
# Params:   method, unit (ont), enrichment (analysis.enrichment settings), de
# Outputs:  results (folder), done (TSV listing the tables written)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "clusterprofiler.R"))

p <- smk@params
e <- p$enrichment
de <- read_tsv(smk@input$de, show_col_types = FALSE)
dir.create(smk@output$results, recursive = TRUE, showWarnings = FALSE)

if (nrow(de) == 0) {
  log_message("The DE table is empty; nothing to test", "WARN")
} else if (p$method == "ora") {
  RunClusterProfilerORA(
    de, orgdb = e$orgdb, keytype = e$keytype, ont = p$unit$ont, output_prefix = smk@output$results,
    filter_log2fc = p$de$filter_log2fc, padj_thresh = e$padj_thresh, pvalue_cutoff = e$pvalue_cutoff,
    simplify = isTRUE(e$simplify), simplify_cutoff = e$simplify_cutoff, show_n = e$show_n,
    write_xlsx = isTRUE(p$de$write_xlsx)
  )
} else {
  RunClusterProfilerGSEA(
    de, orgdb = e$orgdb, keytype = e$keytype, ont = p$unit$ont, output_prefix = smk@output$results,
    pvalue_cutoff = e$pvalue_cutoff, seed = smk@config$seed, show_n = e$show_n,
    write_xlsx = isTRUE(p$de$write_xlsx)
  )
}
files <- list.files(smk@output$results, pattern = "__results\\.tsv$", recursive = TRUE)
write.table(data.frame(file = files), smk@output$done, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("%d result tables", length(files)), "DONE")
