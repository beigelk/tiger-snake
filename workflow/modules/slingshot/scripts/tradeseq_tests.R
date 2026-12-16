###############################################################################
# Rule:     tradeseq_tests
# Purpose:  Genes whose expression along the lineages differs between the
#           conditions, and genes that change along pseudotime
#
# Description:
#   The "tradeseq-tests" chunk of trajectory_analysis.Rmd: conditionTest
#   (global and per lineage) and associationTest, each p-value column with
#   a BH FDR column (pvalue* -> fdr*), sorted by Wald statistic.
#
# Methods:
#   For each gene, tradeSeq conditionTest tested whether the smoothers of the
#   two conditions differ (globally and per lineage), and associationTest
#   whether expression changes along pseudotime. P-values were adjusted with
#   the Benjamini-Hochberg method.
#
# Inputs:   gam (from tradeseq_fit)
# Params:   unit (settings)
# Outputs:  condition, association (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(tradeSeq)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))

ss <- slingshot_unit(smk, out_dir = NULL)
s <- ss$s
gam <- qs2::qs_read(smk@input$gam)

add_fdr <- function(d) {
  for (pc in grep("^pvalue", colnames(d), value = TRUE)) d[[sub("^pvalue", "fdr", pc)]] <- p.adjust(d[[pc]], "BH")
  d
}
cond_res <- conditionTest(gam, global = TRUE, pairwise = FALSE, lineages = TRUE) |>
  add_fdr() |> tibble::rownames_to_column("gene") |> arrange(desc(waldStat))
assoc_res <- associationTest(gam, global = TRUE, lineages = TRUE) |>
  add_fdr() |> tibble::rownames_to_column("gene") |> arrange(desc(waldStat))
n_sig <- sum(cond_res$fdr < s$fdr_cutoff, na.rm = TRUE)
log_message(sprintf("%d genes differ between conditions (FDR < %s)", n_sig, s$fdr_cutoff), "INFO")
record_note(sprintf("%d of %d genes differ between %s and %s along the trajectory (conditionTest, global FDR < %s).",
                    n_sig, nrow(cond_res), ss$disease, ss$control, s$fdr_cutoff))

ss$tab(cond_res, smk@output$condition,
       sprintf("tradeSeq conditionTest, %s: does a gene's expression along the lineages differ between %s and %s? Global and per-lineage Wald statistics, p-values and BH FDR, largest Wald statistic first.",
               ss$label, ss$disease, ss$control))
ss$tab(assoc_res, smk@output$association,
       "tradeSeq associationTest: does a gene's expression change along pseudotime (in any lineage and condition)? Global and per-lineage results with BH FDR.")
log_message("Done", "DONE")
