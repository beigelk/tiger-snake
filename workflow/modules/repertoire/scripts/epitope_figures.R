###############################################################################
# Rule:     epitope_figures
# Purpose:  Epitope species fractions per condition and clone size, and a PCA
#           of those fractions
#
# Description:
#   From the epitope part of more_figures.R: fractions of the annotated cells
#   per species in each condition and in each condition x clone-size group,
#   as stacked bars, and the PCA of the condition x clone-size fractions
#   (species in epitope.species_of_interest; all when empty). The rest of
#   more_figures.R (metadata UMAPs, CellStatPlot) is covered by
#   visualization.umaps and proportion_plots.
#
# Methods:
#   The fraction of epitope-matched cells assigned to each epitope species was
#   plotted per condition and clone-size group, and a PCA of the per-sample
#   epitope species fractions was drawn.
#
# Inputs:   snakemake@input$seurat_obj (epitope_annotate object)
# Params:   cfg (repertoire config), figure_prefix
# Outputs:  figures (folder), table (fractions, long)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages(library(qs2))
source(file.path(lib, "repertoire.R"))

cfg <- smk@params$cfg
ec <- cfg$epitope
chain <- if (cfg$chain == "both") "TRB" else cfg$chain
sp_col <- paste0(chain, "_Epitope.species")
meta <- qs2::qs_read(smk@input$seurat_obj)@meta.data
species <- unlist(ec$species_of_interest)

dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
base <- file.path(smk@output$figures, smk@params$figure_prefix)
fr_c <- epitope_fractions(meta, cfg$condition_col, sp_col, species)
fr_cs <- epitope_fractions(meta, c(cfg$condition_col, cfg$clone_size_col), sp_col, species)
write.table(bind_rows(fr_c %>% mutate(by = "condition", .before = 1),
                      fr_cs %>% mutate(by = "condition__clone_size", .before = 1)),
            smk@output$table, sep = "\t", quote = FALSE, row.names = FALSE)

if (nrow(fr_c) == 0) {
  log_message("No epitope calls for these species: no figures", "WARN")
} else {
  lv <- unlist(cfg$condition_levels)
  if (length(lv)) {
    fr_c$group <- factor(fr_c$group, levels = intersect(safe_name(lv), unique(fr_c$group)))
    ord <- unlist(lapply(safe_name(lv), function(l) sort(unique(fr_cs$group[startsWith(fr_cs$group, paste0(l, "__"))]))))
    fr_cs$group <- factor(fr_cs$group, levels = unique(c(ord, sort(unique(fr_cs$group)))))
  }
  plot_pdf_and_png(epitope_fraction_barplot(fr_c, "Epitope species per condition"),
                   paste0(base, "__epitope_species__condition"), h = ec$height, w = ec$width / 2,
                   caption = "Fraction of the epitope-annotated TCR cells of each condition that match each epitope species.")
  plot_pdf_and_png(epitope_fraction_barplot(fr_cs, "Epitope species per condition and clone size"),
                   paste0(base, "__epitope_species__condition__clone_size"), h = ec$height, w = ec$width,
                   caption = "Fraction of the epitope-annotated TCR cells of each condition and clone-size bin that match each epitope species.")
  pca <- epitope_pca(fr_cs %>% mutate(group = as.character(group)))
  if (!is.null(pca)) {
    plot_pdf_and_png(pca$plot, paste0(base, "__epitope_species_PCA"), h = ec$height, w = ec$height * 1.3,
                     caption = "PCA of the epitope species fractions (scaled) of each condition x clone-size group; colour is the clone size, shape the condition.")
  }
}
log_message("Done", "DONE")
