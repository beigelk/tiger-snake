###############################################################################
# Rule:     epitope_annotate
# Purpose:  Epitope calls for the TCR cells from the Trex database at one edit
#           distance
#
# Description:
#   From annotate_epitopes.R (dev-kb). Trex annotateDB() matches the chain's
#   CDR3 to Trex.database (McPAS, VDJdb, ...) and, with edit distance > 0,
#   copies a call to CDR3s within that Levenshtein distance. With
#   epitope.single_species_only the database loses entries that list several
#   species first. Adds <chain>_Epitope.* columns. The UMAPs show the
#   annotated cells by clone size and by sample, split by condition.
#
# Methods:
#   TCR CDR3 sequences were matched to known epitopes with Trex (annotateDB),
#   allowing the edit distance in the settings, and the epitope species of
#   each matched cell was added to the object.
#
# Inputs:   snakemake@input$seurat_obj (annotated object)
# Params:   cfg (repertoire config), figure_prefix; wildcards$edit_dist
# Outputs:  seurat_obj (TCR cells with epitope columns), table (cells per
#           species x condition), figures
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages({
  library(qs2)
  library(Trex)
})
source(file.path(lib, "subset.R"))
source(file.path(lib, "repertoire.R"))

cfg <- smk@params$cfg
ec <- cfg$epitope
chain <- if (cfg$chain == "both") "TRB" else cfg$chain
ed <- as.integer(smk@wildcards$edit_dist)

seu <- tcr_cells(qs2::qs_read(smk@input$seurat_obj), filters = cfg$cell_filter)
seu <- set_levels(seu, cfg$condition_col, cfg$condition_levels)
use_trex_database(chain, ec$single_species_only)
log_message(sprintf("annotateDB on %s, edit distance %d", chain, ed), "INFO")
seu <- annotateDB(seu, chains = chain, edit.distance = ed)
sp_col <- paste0(chain, "_Epitope.species")
if (!sp_col %in% colnames(seu@meta.data)) seu@meta.data[[sp_col]] <- NA_character_
n_anno <- sum(!is.na(seu@meta.data[[sp_col]]))
log_message(sprintf("%d of %d TCR cells have an epitope call", n_anno, ncol(seu)), "INFO")
qs2::qs_save(seu, smk@output$seurat_obj)

tbl <- count_table(seu@meta.data, sp_col, cfg$condition_col, "Epitope.species")
write.table(tbl, smk@output$table, sep = "\t", quote = FALSE, row.names = FALSE)

dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
base <- file.path(smk@output$figures, smk@params$figure_prefix)
if (n_anno > 0 && "umap" %in% names(seu@reductions)) {
  anno <- subset(seu, cells = colnames(seu)[!is.na(seu@meta.data[[sp_col]])])
  nc <- length(unique(anno@meta.data[[cfg$condition_col]]))
  for (g in c(cfg$clone_size_col, cfg$sample_col, sp_col)) {
    p <- DimPlot(anno, reduction = "umap", group.by = g, split.by = cfg$condition_col) +
      guides(color = guide_legend(ncol = 1, override.aes = list(size = 3)))
    plot_pdf_and_png(p, sprintf("%s__UMAP__%s__by_%s", base, safe_name(g), safe_name(cfg$condition_col)),
                     h = ec$height * 5 / 6, w = 2 + 4 * nc,
                     caption = sprintf("UMAP of the TCR cells with an epitope call (Trex annotateDB, %s, edit distance %d), coloured by %s and split by %s.",
                                       chain, ed, g, cfg$condition_col))
  }
} else {
  log_message("No annotated cells (or no umap reduction): no UMAPs", "WARN")
}
log_message("Done", "DONE")
