###############################################################################
# Rule:     fgsea_plots
# Purpose:  Lollipop plots of the fgsea results of every comparison and cell
#           type (all significant pathways and the top n)
#
# Description:
#   LoadAndPlotFgsea() (workflow/lib/R/fgsea.R) on every table the fgsea rule
#   wrote.
#
# Methods:
#   Lollipop plots of the normalised enrichment score were drawn for every
#   comparison and cell type of the fgsea result: all significant gene sets,
#   and the top n per direction.
#
# Inputs:   snakemake@input$results (fgsea results folder)
# Params:   collection, fgsea (visualization.fgsea)
# Outputs:  figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
source(file.path(lib, "fgsea.R"))

f <- smk@params$fgsea
coll <- smk@params$collection
combos <- list_fgsea_results(smk@input$results, coll)
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(combos))) {
  cmp <- combos$comparison[i]; ct <- combos$cell_type[i]
  base <- file.path(smk@output$figures, cmp, paste(cmp, ct, coll, sep = "__"))
  dir.create(dirname(base), recursive = TRUE, showWarnings = FALSE)
  LoadAndPlotFgsea(cmp, ct, output_prefix = smk@input$results, pathway_name = coll,
                   save = TRUE, filename = paste0(base, "__lollipop_all"), height = f$height, width = f$width)
  LoadAndPlotFgsea(cmp, ct, output_prefix = smk@input$results, pathway_name = coll, top_n = f$top_n,
                   save = TRUE, filename = paste0(base, "__lollipop_top", f$top_n), height = f$height, width = f$width)
}
log_message(sprintf("%d lollipop pairs", nrow(combos)), "DONE")
