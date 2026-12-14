###############################################################################
# Rule:     celltype_coupling
# Purpose:  Is a lower fraction of one population (e.g. Tfh of CD4 T) matched
#           by a lower fraction of another (e.g. switched memory B of B) in one
#           group of samples compared with another?
#
# Description:
#   From dev/celltype_correlation.R (tfh_bcell_coupling, now
#   celltype_coupling() in workflow/lib/R/coupling.R). One unit = one entry
#   of the analysis' coupling_info; every argument of celltype_coupling()
#   can be given there (predictor_labels, predictor_denominator, ...).
#
# Methods:
#   For each sample, the fraction of the predictor population within its
#   parent population and the fraction of the response population within its
#   parent were computed. A linear model of the response fraction on the
#   predictor fraction, its interaction with the group of samples, and group,
#   was compared with the model without the interaction; the interaction was
#   also tested with a Freedman-Lane permutation test, and Spearman
#   correlations were computed within each group.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   unit, coupling (analysis.coupling defaults), seed
# Outputs:  results (folder: tables, plot, results paragraph), slopes (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(qs2)
  library(SeuratObject)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "coupling.R"))

u <- smk@params$unit
args <- modifyList(smk@params$coupling, u[setdiff(names(u), c("id", "name"))])
args <- lapply(args, function(x) if (is.list(x)) unlist(x) else x)
seu <- qs2::qs_read(smk@input$seurat_obj)

res <- do.call(celltype_coupling, c(list(data = seu@meta.data, test_name = u$id, out_dir = smk@output$results,
                                         seed = smk@config$seed, save = TRUE), args))
write.table(res$tables$slopes, smk@output$slopes, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(paste(strwrap(res$paragraph, 100), collapse = "\n"), "INFO")
log_message("Done", "DONE")
