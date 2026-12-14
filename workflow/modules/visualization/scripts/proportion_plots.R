###############################################################################
# Rule:     proportion_plots
# Purpose:  Number and percentage of cells per cell type and sample, boxplots
#           by group, labelled with the propeller FDR
#
# Description:
#   From make_proportion_plots.R (AllCellTypeNumberPlots(),
#   AllCellTypePropPlots()); one composition_info unit. The propeller table
#   comes from composition_propeller when that method is listed.
#
# Methods:
#   The number and percentage of cells per cell type and sample were plotted,
#   with boxplots by group labelled with the propeller FDR.
#
# Inputs:   snakemake@input$seurat_obj, propeller (optional)
# Params:   unit, size (visualization.proportion), figure_prefix
# Outputs:  figures (folder), table (cells per sample and cell type)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages(library(qs2))
source(file.path(lib, "proportions.R"))

u <- smk@params$unit
seu <- qs2::qs_read(smk@input$seurat_obj)
group <- u$group_col
tbl <- cell_counts_by_sample(seu@meta.data, u$celltype_col, u$sample_col, group)
lv <- if (!is.null(u$group_levels)) unlist(u$group_levels) else if (is.factor(seu@meta.data[[group]])) levels(droplevels(seu@meta.data[[group]])) else sort(unique(tbl$group))
tbl$group <- factor(tbl$group, levels = lv)
ct <- seu@meta.data[[u$celltype_col]]
tbl$cell_type <- factor(tbl$cell_type, levels = if (is.factor(ct)) levels(droplevels(ct)) else sort(unique(tbl$cell_type)))
write.table(tbl, smk@output$table, sep = "\t", quote = FALSE, row.names = FALSE)

fdr <- if (length(smk@input$propeller)) readr::read_tsv(smk@input$propeller, show_col_types = FALSE) else NULL
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
s <- smk@params$size
base <- file.path(smk@output$figures, paste0(smk@params$figure_prefix, "__", u$id))
plot_pdf_and_png(proportion_boxplot(tbl, "n", unlist(u$colors), fdr, u$id), paste0(base, "__BoxPlot_CellTypeNumber"), h = s$height, w = s$width,
                 caption = sprintf("Number of cells of each cell type (%s) per sample, by %s; one point per sample.%s", u$celltype_col, group,
                                   if (!is.null(fdr)) " Brackets: propeller FDR < 0.05." else ""))
plot_pdf_and_png(proportion_boxplot(tbl, "pct", unlist(u$colors), fdr, u$id), paste0(base, "__BoxPlot_CellTypeProportion"), h = s$height, w = s$width,
                 caption = sprintf("Percentage of each sample's cells in each cell type (%s), by %s.%s", u$celltype_col, group,
                                   if (!is.null(fdr)) " Brackets: propeller FDR < 0.05." else ""))
log_message("Done", "DONE")
