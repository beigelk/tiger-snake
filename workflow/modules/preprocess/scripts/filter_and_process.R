###############################################################################
# Rule:     filter_and_process
# Purpose:  QC plots, cell filtering and per-sample clustering of one sample
#
# Description:
#   From scripts/preprocessing/filter_and_process.R; same steps. The sample
#   is processed once without filtering for the "before" QC plots, then
#   filtered (nCount_RNA > min, min < nFeature_RNA < max, percent.mt < max)
#   and processed again (normalise, variable features, scale, PCA,
#   clusters, UMAP). Thresholds come from preprocess.filter, the
#   mitochondrial pattern from preprocess.mt_pattern. The cell count table
#   now has a header and one row (sample, before, after) so qc_summary can
#   join the samples.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   filters, mt_pattern, resolution
# Outputs:  seurat_obj (qs2), qc_prefilt_pdf, qc_postfilt_pdf, cell_counts (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "seurat_helpers.R"))

p <- smk@params
seu <- qs2::qs_read(smk@input$seurat_obj)
log_message(sprintf("Loaded %d cells, %d features", ncol(seu), nrow(seu)), "INFO")

seu <- process_seurat(seu, filters = NULL, mt.pattern = p$mt_pattern, resolution = p$resolution)
n_before <- ncol(seu)
make_qc_plots(seu, smk@output$qc_prefilt_pdf)

f <- p$filters
plot_label <- sprintf(
  "QC thresholds: nCount_RNA > %s, nFeature_RNA > %s, nFeature_RNA < %s, percent.mt < %s",
  f$nCount_RNA_min, f$nFeature_RNA_min, f$nFeature_RNA_max, f$percent_mt_max
)
log_message(plot_label, "INFO")
seu <- process_seurat(seu, filters = f, mt.pattern = p$mt_pattern, resolution = p$resolution)
n_after <- ncol(seu)
make_qc_plots(seu, smk@output$qc_postfilt_pdf, plot.label = plot_label)

write_tsv(
  tibble(sample = seu@project.name, Before_filtering = n_before, After_filtering = n_after),
  smk@output$cell_counts
)
qs2::qs_save(object = seu, file = smk@output$seurat_obj)
log_message(sprintf("Kept %d of %d cells", n_after, n_before), "DONE")
