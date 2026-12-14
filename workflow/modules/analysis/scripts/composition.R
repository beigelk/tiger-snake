###############################################################################
# Rule:     composition_sccomp, composition_propeller
# Purpose:  Test cell-type (or clone-size) composition between groups of samples
#
# Description:
#   composition_sccomp: composition_test() from cell_type_compositon.R
#   (Bray-Curtis and Aitchison PERMANOVA, dispersion, sccomp contrasts of
#   every level against the first and every pair, boxplot of the contrasts).
#   composition_propeller: run_propeller() from make_proportion_plots.R
#   (speckle propeller, logit transform). Both live in
#   workflow/lib/R/composition.R. The rule passes method.
#   group_col_orig + group_relevel recode the group column first (as the
#   Full_Condition -> Condition recode in the old script).
#
# Methods:
#   Cell-type (or clone-size) proportions per sample were compared between
#   groups of samples. propeller (speckle) tests proportions after a logit
#   transform. sccomp models counts with a Bayesian beta-binomial model and
#   tests every level against the first and every pair of levels; Bray-Curtis
#   and Aitchison PERMANOVA and dispersion tests are run alongside.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   method, unit, composition (analysis.composition settings)
# Outputs:  results (folder of tables and figures), table (main TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "composition.R"))

p <- smk@params
u <- p$unit
seu <- qs2::qs_read(smk@input$seurat_obj)
dir.create(smk@output$results, recursive = TRUE, showWarnings = FALSE)
cols <- c(u$group_col_orig %||% u$group_col, u$celltype_col, u$sample_col)
for (c in cols) if (!c %in% colnames(seu@meta.data)) stop(sprintf("Column '%s' is not in the analysis object", c))
seu <- subset(seu, cells = colnames(seu)[!is.na(seu@meta.data[[u$celltype_col]])])

if (p$method == "propeller") {
  suppressPackageStartupMessages(library(speckle))
  run_propeller(seu, u$celltype_col, u$sample_col, u$group_col, smk@output$table, transform = p$composition$propeller_transform)
} else {
  suppressPackageStartupMessages({
    library(sccomp); library(vegan); library(ggpubr); library(rstatix); library(rcartocolor)
  })
  prefix <- file.path(smk@output$results, u$id)
  composition_test(
    seurat_obj = seu, meta_col = u$group_col, meta_col_orig = u$group_col_orig,
    meta_relevel = u$group_relevel, sample_col = u$sample_col, cell_group_col = u$celltype_col,
    remove_outliers = isTRUE(u$remove_outliers), pal = unlist(u$colors), test_name = prefix, cores = smk@threads,
    lab_x = u$celltype_col
  )
  file.copy(paste0(prefix, "__sccomp_results.tsv"), smk@output$table, overwrite = TRUE)
}
log_message("Done", "DONE")
