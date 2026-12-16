###############################################################################
# Rule:     pathway_volcano_combo
# Purpose:  Lollipop of the top pathways beside a volcano of their
#           leading-edge genes, for every comparison and cell type
#
# Description:
#   PlotPathwayVolcanoCombo() (workflow/lib/R/pathway_volcano_combo.R) with
#   the gene sets of the fgsea run (msigdbr or GMT, as in analysis.fgsea).
#
# Methods:
#   For every comparison and cell type, a lollipop of the top fgsea gene sets
#   was drawn beside a volcano plot highlighting their leading-edge genes.
#
# Inputs:   snakemake@input$de_results, fgsea_results (folders)
# Params:   collection (name + spec), species, msigdbr_cache, combo (visualization.combo)
# Outputs:  figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
source(file.path(lib, "fgsea.R"))
source(file.path(lib, "pathway_volcano_combo.R"))

c <- smk@params$collection
k <- smk@params$combo
pathways <- get_msigdb_pathways(smk@params$species, c$spec$category, c$spec$subcategory, c$spec$gmt,
                                 cache_dir = smk@params$msigdbr_cache)
combos <- list_fgsea_results(smk@input$fgsea_results, c$name)
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(combos))) {
  cmp <- combos$comparison[i]; ct <- combos$cell_type[i]
  out <- file.path(smk@output$figures, cmp, paste(cmp, ct, c$name, "lollipop_volcano_combo", sep = "__"))
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tryCatch(
    PlotPathwayVolcanoCombo(cmp, ct, de_output_prefix = smk@input$de_results,
                            fgsea_output_prefix = smk@input$fgsea_results, pathway_name = c$name,
                            pathways = pathways, top_n_pathways = k$top_n_pathways,
                            top_n_gene_labels = k$top_n_gene_labels, save = TRUE, filename = out),
    error = function(e) log_message(sprintf("%s / %s: %s", cmp, ct, conditionMessage(e)), "WARN")
  )
}
log_message("Done", "DONE")
