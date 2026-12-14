###############################################################################
# Rule:     volcano_plots
# Purpose:  Volcano plot of every comparison and cell type of a DE result
#
# Description:
#   LoadAndPlotVolcano() (workflow/lib/R/de.R) on every table the DE rule
#   wrote, with the visualization.volcano settings (labels, axis limits).
#
# Methods:
#   A volcano plot (log2 fold change against -log10 adjusted p-value) was
#   drawn for every comparison and cell type of the DE result, labelling the
#   top genes.
#
# Inputs:   snakemake@input$results (DE results folder)
# Params:   volcano, de (analysis.de thresholds)
# Outputs:  figures (folder: <comparison>/<cell_type>__volcano.{pdf,png})
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
source(file.path(lib, "de.R"))

v <- smk@params$volcano
combos <- list_de_results(smk@input$results)
log_message(sprintf("%d comparison x cell type tables", nrow(combos)), "INFO")
for (i in seq_len(nrow(combos))) {
  cmp <- combos$comparison[i]; ct <- combos$cell_type[i]
  out <- file.path(smk@output$figures, cmp, paste(cmp, ct, "volcano", sep = "__"))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  LoadAndPlotVolcano(cmp, ct, output_prefix = smk@input$results, fc_thresh = smk@params$de$filter_log2fc,
                     top_n_labels = v$top_n_labels, xlims = unlist(v$xlims), ylims = unlist(v$ylims),
                     save = TRUE, filename = out, height = v$height, width = v$width)
}
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
log_message("Done", "DONE")
