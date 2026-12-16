###############################################################################
# Rule:     tradeseq_evaluatek
# Purpose:  Choose the number of knots for tradeSeq (runs only when
#           tradeseq_nknots is null)
#
# Description:
#   The evaluateK branch of trajectory_analysis.Rmd. The run used to stop
#   here with a message; now this rule is the job's last step: the
#   tradeSeq rules of the unit are not scheduled until tradeseq_nknots is
#   set (the pipeline warns at start-up). The AIC table is written as well
#   as the evaluateK figure.
#
# Methods:
#   The number of knots of the tradeSeq generalized additive models was
#   chosen with evaluateK, which fits a random subset of genes with each
#   number of knots in the settings and compares their AIC.
#
# Inputs:   sce (from slingshot_fit)
# Params:   unit (settings), figure_prefix
# Outputs:  aic (TSV), figures (folder)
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

ss <- slingshot_unit(smk)
s <- ss$s
sce <- qs2::qs_read(smk@input$sce)
ti <- tradeseq_inputs(sce, s, c(ss$control, ss$disease))
ks <- as.integer(s$tradeseq_k_range)

dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
png_file <- file.path(smk@output$figures, paste0(smk@params$figure_prefix, "__", ss$unit$id, "__tradeseq_evaluateK.png"))
grDevices::png(png_file, width = 12, height = 4, units = "in", res = 150)
aic <- evaluateK(counts = ti$counts[ti$genes, , drop = FALSE], pseudotime = ti$pseudotime, cellWeights = ti$weights, conditions = ti$conditions,
                 k = ks, nGenes = min(s$tradeseq_k_genes, length(ti$genes)), plot = TRUE, verbose = FALSE)
grDevices::dev.off()
record_figure(png_file, "evaluateK: AIC of the tradeSeq models of a random set of genes for each number of knots. Pick the number of knots where the mean AIC (and its drop) levels off and set it as tradeseq_nknots.")

aic_tab <- data.frame(knots = ks, mean_aic = colMeans(aic, na.rm = TRUE),
                      mean_aic_change = colMeans(aic - aic[, 1], na.rm = TRUE))
ss$tab(aic_tab, smk@output$aic, "Mean AIC over the genes evaluateK fitted, per number of knots, and its mean change from the fewest knots.")
log_message("Set slingshot.tradeseq_nknots (where the AIC levels off) and re-run for the tradeSeq fit", "WARN")
log_message("Done", "DONE")
