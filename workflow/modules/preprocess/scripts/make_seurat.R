###############################################################################
# Rule:     make_seurat
# Purpose:  Build one sample's Seurat object from its Cell Ranger h5 file
#
# Description:
#   From scripts/preprocessing/make_seurat.R. Reads the 10x h5 counts and
#   adds the sample's row of the sample table (results/setup/samplesheet/
#   sample_metadata.tsv) to every cell. The project name and Full_ID are the
#   Sample_ID. Fixed: the metadata data frame had no cell names, so Seurat
#   could not match it to the cells; and an h5 with more than one feature
#   type (e.g. 5' GEX + antibody capture) is now read as its Gene Expression
#   matrix instead of failing.
#
# Methods:
#   The filtered feature-barcode matrix from Cell Ranger (HDF5) was read with
#   Seurat::Read10X_h5 and a Seurat object was created for the sample, keeping
#   the gene expression assay and adding the sample's metadata from the sample
#   table.
#
# Inputs:   snakemake@input$h5, $sample_table
# Params:   snakemake@params$sample_id
# Outputs:  snakemake@output$seurat_obj (qs2)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(qs2)
})


#' Read a 10x h5 file and return its gene expression counts
#'
#' @param h5.file Character. Path to filtered_feature_bc_matrix.h5.
#'
#' @return A sparse counts matrix (genes x barcodes).
read_gex_counts <- function(h5.file) {
  cts <- Read10X_h5(filename = h5.file)
  if (is.list(cts)) {
    log_message(sprintf("h5 holds %s; using Gene Expression", paste(names(cts), collapse = ", ")), "INFO")
    cts <- cts[["Gene Expression"]]
  }
  cts
}


#' Build a Seurat object with the sample's metadata on every cell
#'
#' @param cts Counts matrix.
#' @param sample.meta One-row data frame from the sample table.
#' @param sample.id Character. The Sample_ID (project name of the object).
#'
#' @return A Seurat object.
make_sample_seurat <- function(cts, sample.meta, sample.id) {
  cell.meta <- sample.meta[rep(1, ncol(cts)), , drop = FALSE] %>%
    mutate(barcode = colnames(cts), Full_ID = sample.id, .before = 1) %>%
    as.data.frame()
  rownames(cell.meta) <- colnames(cts)
  CreateSeuratObject(counts = cts, project = sample.id, meta.data = cell.meta)
}


sample_id <- smk@params$sample_id
metadata <- read_tsv(smk@input$sample_table, show_col_types = FALSE, col_types = cols(.default = col_character()))
sample_meta <- metadata %>% filter(Sample_ID == sample_id) %>% select(-any_of(c("Full_ID", "h5_path", "tcr_path")))
if (nrow(sample_meta) != 1) {
  stop(sprintf("Sample_ID '%s' has %d rows in %s (need 1)", sample_id, nrow(sample_meta), smk@input$sample_table))
}
log_message(sprintf("Metadata for %s: %s", sample_id, paste(names(sample_meta), collapse = ", ")), "INFO")

so <- make_sample_seurat(read_gex_counts(smk@input$h5), sample_meta, sample_id)
log_message(sprintf("Seurat object: %d cells, %d features", ncol(so), nrow(so)), "INFO")
qs2::qs_save(object = so, file = smk@output$seurat_obj)
log_message(sprintf("Saved %s", smk@output$seurat_obj), "DONE")
