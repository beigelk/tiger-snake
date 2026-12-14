###############################################################################
# Rule:     genelist_dotplot
# Purpose:  Dot plot and stacked violin plot of each examine_genes list, by
#           condition x cell type
#
# Description:
#   From make_cytokine_heatmaps.R (exp_dotplot()). One single-cell DE unit of
#   diff_exp_info: its meta_col is the condition and celltype_col the cell
#   type; every examine_genes entry {name, gene_list (one gene per line),
#   celltypes (optional)} is one figure pair.
#
# Methods:
#   For each gene list in the settings, a dot plot (percent of expressing
#   cells and scaled average expression) and stacked violin plots of
#   normalised expression were drawn by condition and cell type.
#
# Inputs:   snakemake@input$seurat_obj, gene_lists
# Params:   unit, size (visualization.genelist), figure_prefix
# Outputs:  figures (folder), done (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages(library(qs2))
source(file.path(lib, "plots.R"))

u <- smk@params$unit
s <- smk@params$size
seu <- qs2::qs_read(smk@input$seurat_obj)
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
done <- list()
for (g in u$examine_genes) {
  genes <- trimws(readLines(g$gene_list))
  genes <- genes[nzchar(genes)]
  name <- file.path(smk@output$figures, paste(smk@params$figure_prefix, g$name, u$condition_col, u$celltype_col, sep = "__"))
  used <- genelist_dotplot(seu, genes, u$condition_col, u$celltype_col, g$celltypes, name, s$height, s$width)
  log_message(sprintf("%s: %d of %d genes in the object", g$name, length(used), length(genes)), "INFO")
  done[[g$name]] <- data.frame(list = g$name, gene = used)
}
write.table(do.call(rbind, done), smk@output$done, sep = "\t", quote = FALSE, row.names = FALSE)
log_message("Done", "DONE")
