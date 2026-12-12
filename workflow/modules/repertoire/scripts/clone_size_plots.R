###############################################################################
# Rule:     clone_size_plots
# Purpose:  Clone-size bins per condition and per sample, and clonal
#           homeostasis per sample
#
# Description:
#   From tcr_plots.R: stacked bars of cloneSize counts and proportions per
#   condition and per sample, and scRepertoire clonalHomeostasis (bins by
#   clonal proportion) per sample.
#
# Inputs:   snakemake@input$seurat_obj (annotated object)
# Params:   cfg (repertoire config), figure_prefix
# Outputs:  figures (folder), table (counts and proportions, long)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages({
  library(qs2)
  library(scRepertoire)
})
source(file.path(lib, "subset.R"))
source(file.path(lib, "repertoire.R"))

cfg <- smk@params$cfg
pc <- cfg$clone_size_plots
seu <- tcr_cells(qs2::qs_read(smk@input$seurat_obj), filters = cfg$cell_filter)
seu <- set_levels(seu, cfg$condition_col, cfg$condition_levels)
seu <- set_levels(seu, cfg$sample_col)

dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
base <- file.path(smk@output$figures, smk@params$figure_prefix)
tbls <- list()
for (by in c("condition", "sample")) {
  col <- if (by == "condition") cfg$condition_col else cfg$sample_col
  tbl <- clone_size_counts(seu@meta.data, col, cfg$clone_size_col)
  tbls[[by]] <- tbl %>% mutate(by = by, .before = 1)
  for (value in c("count", "proportion")) {
    p <- clone_size_barplot(tbl, value, xlab = if (by == "condition") "Condition" else "Sample",
                            title = sprintf("Clone size per %s (%s)", by, value))
    plot_pdf_and_png(p, sprintf("%s__clone_size__%s__%s", base, by, value), h = pc$height, w = pc$width)
  }
}
write.table(bind_rows(tbls), smk@output$table, sep = "\t", quote = FALSE, row.names = FALSE)

p <- clonalHomeostasis(seu, cloneCall = pc$homeostasis_clone_call, chain = cfg$chain, group.by = cfg$sample_col) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  labs(title = sprintf("Clonal homeostasis (proportional bins) per sample (%s)", cfg$chain))
plot_pdf_and_png(p, sprintf("%s__clonalHomeostasis__sample__%s", base, cfg$chain), h = pc$height, w = pc$width)
log_message("Done", "DONE")
