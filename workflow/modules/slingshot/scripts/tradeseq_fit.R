###############################################################################
# Rule:     tradeseq_fit
# Purpose:  tradeSeq GAMs of gene expression along the lineages, by condition
#
# Description:
#   The fitGAM part of the "tradeseq-fit" chunk of trajectory_analysis.Rmd.
#   reuse_saved_fit is gone: Snakemake only re-runs this job when its input
#   or settings change, and the tests and plots are separate rules. Runs on
#   `threads` cores (BiocParallel MulticoreParam).
#
# Methods:
#   Expression along the lineages was modelled with tradeSeq fitGAM (negative
#   binomial generalized additive models with the number of knots in the
#   settings and a separate smoother per lineage and condition) on the
#   group's variable genes detected in enough cells, using the Slingshot
#   pseudotimes and curve weights. Above the cell limit, cells were
#   subsampled to equal numbers per condition.
#
# Inputs:   sce (from slingshot_fit)
# Params:   unit (settings)
# Outputs:  gam (SingleCellExperiment from fitGAM, qs2), summary (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(slingshot)
  library(tradeSeq)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))
source(file.path(smk@scriptdir, "tradeseq_common.R"))

ss <- slingshot_unit(smk, out_dir = NULL)
s <- ss$s
if (is.null(s$tradeseq_nknots)) stop("tradeseq_nknots is not set; run tradeseq_evaluatek and set it")
sce <- qs2::qs_read(smk@input$sce)
ti <- tradeseq_inputs(sce, s, c(ss$control, ss$disease))
n_cores <- max(1L, as.integer(smk@threads))

gam <- fitGAM(counts = ti$counts, pseudotime = ti$pseudotime, cellWeights = ti$weights, conditions = ti$conditions,
              genes = ti$genes, nknots = s$tradeseq_nknots, parallel = n_cores > 1, BPPARAM = bp_param(n_cores),
              verbose = FALSE)
converged <- mean(rowData(gam)$tradeSeq$converged, na.rm = TRUE)
log_message(sprintf("%.1f%% of gene models converged", 100 * converged), "INFO")
qs2::qs_save(gam, smk@output$gam)

summary_tab <- data.frame(
  setting = c("genes", "cells", "subsampled", "knots", "lineages", "converged_fraction",
              paste0("cells_", levels(ti$conditions))),
  value = c(length(ti$genes), ncol(ti$counts), ti$subsampled, s$tradeseq_nknots, ncol(ti$pseudotime),
            round(converged, 4), as.integer(table(ti$conditions))))
ss$tab(summary_tab, smk@output$summary, "tradeSeq fit: genes and cells fitted, whether cells were subsampled, knots, lineages and the share of gene models that converged.")
log_message("Done", "DONE")
