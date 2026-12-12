#!/usr/bin/env Rscript

###############################################################################
# File:        process_seurat.R
# Purpose:     Perform QC, filtering, and preprocessing on a Seurat object
#
# Description:
#   Loads a Seurat object, generates QC plots before and after filtering,
#   applies standard preprocessing (normalization, scaling, PCA, clustering),
#   and saves the processed object to disk.
#
# Usage:
#   Rscript process_seurat.R \
#     --seurat_infile    <PATH> \
#     --seurat_outfile   <PATH> \
#     --qc_prefilt_pdf   <PATH> \
#     --qc_postfilt_pdf  <PATH>
#
# Inputs:
#   --seurat_infile     Input Seurat object (.qs2)
#
# Outputs:
#   --seurat_outfile    Processed Seurat object (.qs2)
#   --qc_prefilt_pdf    QC plots before filtering
#   --qc_postfilt_pdf   QC plots after filtering
#
# Dependencies:
#   tidyverse, qs2, Seurat, cowplot
#   utils.R, utils_seurat.R
#
# Notes:
#   - Intended for pipeline execution (e.g., Snakemake).
#   - All logging routed through run_with_logging() and log_message().
###############################################################################


# Set seet
# ------------------------------------------------------------------------------
set.seed(844377253)
# ------------------------------------------------------------------------------


# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------


# Arg parsing
# ------------------------------------------------------------------------------
library(optparse)

option_list <- list(
  make_option("--seurat_infile",   type = "character", help = "Input Seurat file [required]",     metavar = "PATH"),
  make_option("--seurat_outfile",  type = "character", help = "Output Seurat file [required]",    metavar = "PATH"),
  make_option("--qc_prefilt_pdf",  type = "character", help = "Pre-filter QC PDF [required]",     metavar = "PATH"),
  make_option("--qc_postfilt_pdf", type = "character", help = "Post-filter QC PDF [required]",    metavar = "PATH"),
  make_option("--cell_count_tbl",  type = "character", help = "Cell counts in a TSV [required]",  metavar = "PATH"),

  # QC thresholds
  make_option("--nCount_RNA_min",   type = "numeric", default = 800,  help = "Minimum nCount_RNA [default %default]"),
  make_option("--nFeature_RNA_min", type = "numeric", default = 500,  help = "Minimum nFeature_RNA [default %default]"),
  make_option("--nFeature_RNA_max", type = "numeric", default = 4000, help = "Maximum nFeature_RNA [default %default]"),
  make_option("--percent_mt_max",   type = "numeric", default = 10,   help = "Maximum percent.mt [default %default]")
)

args <- parse_args(OptionParser(option_list = option_list))

required <- c("seurat_infile", "seurat_outfile", "qc_prefilt_pdf", "qc_postfilt_pdf")
missing  <- required[sapply(required, function(a) is.null(args[[a]]))]
if (length(missing) > 0) {
  stop(paste("Missing required arguments:", paste0("--", missing, collapse = ", ")))
}

for (f in c(args$seurat_infile)) {
  if (!file.exists(f)) stop(paste("File not found:", f))
}
# ------------------------------------------------------------------------------


# Load packages
# ------------------------------------------------------------------------------
packages <- c("tidyverse", "qs2", "Seurat", "cowplot")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    log_message(sprintf("Package not installed, skipping: %s", pkg), level = "WARN")
  } else {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    log_message(sprintf("Loaded: %s", pkg))
  }
}
# ------------------------------------------------------------------------------


# Options
# ------------------------------------------------------------------------------
options(future.globals.maxSize = 30000 * 1024^2)
# ------------------------------------------------------------------------------


# MAIN
################################################################################
run_with_logging({

  log_message("Pipeline start", level = "START")

  num_cells = list()

  # Load Seurat object
  # ----------------------------------------------------------------------------
  log_message(sprintf("Loading Seurat object: %s", args$seurat_infile))
  seu <- qs2::qs_read(args$seurat_infile)
  log_message(sprintf("Loaded Seurat object: %d cells, %d features", ncol(seu), nrow(seu)))
  # ----------------------------------------------------------------------------


  # Pre-filter QC plots
  # ----------------------------------------------------------------------------
  log_message("Generating pre-filter QC plots")

  seu <- process_seurat(seu)
  
  num_cells['Before_filtering'] <- ncol(seu)
  make_qc_plots(
    seurat.obj = seu,
    filename   = args$qc_prefilt_pdf
  )
  # ----------------------------------------------------------------------------


  # ----------------------------------------------------------------------------
  # Process Seurat object (with filtering)
  # ----------------------------------------------------------------------------
  log_message("Processing Seurat object with filtering")

  plot_label = paste(
      "QC thresholds:",
      "nCount_RNA >", as.integer(args$nCount_RNA_min),
      ", nFeature_RNA >", as.integer(args$nFeature_RNA_min),
      ", nFeature_RNA <", as.integer(args$nFeature_RNA_max),
      ", percent.mt <", as.integer(args$percent_mt_max)
    )

  log_message(
    plot_label,
    level = "INFO"
  )

  seu <- process_seurat(
    seurat.obj        = seu,
    nCount.RNA.val    = as.integer(args$nCount_RNA_min),
    nFeature.RNA.min  = as.integer(args$nFeature_RNA_min),
    nFeature.RNA.max  = as.integer(args$nFeature_RNA_max),
    percent.mt.val    = as.integer(args$percent_mt_max)
  )

  log_message(sprintf("Post-processing: %d cells, %d features", ncol(seu), nrow(seu)))
  # ----------------------------------------------------------------------------


  # Post-filter QC plots
  # ----------------------------------------------------------------------------
  log_message("Generating post-filter QC plots")

  num_cells['After_filtering'] <- ncol(seu)
  make_qc_plots(
    seurat.obj = seu,
    filename   = args$qc_postfilt_pdf,
    plot.label = plot_label
  )
  # ----------------------------------------------------------------------------


  # Write out table of cell counts
  # ----------------------------------------------------------------------------
  write.table(
    num_cells,
    file      = args$cell_count_tbl,
    sep       = '\t',
    quote     = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  # ----------------------------------------------------------------------------


  # Save
  # ----------------------------------------------------------------------------
  qs2::qs_save(
    object    = seu,
    file      = args$seurat_outfile
  )

  log_message(sprintf("Saved Seurat object: %d cells, %d features", ncol(seu), nrow(seu)))
  # ----------------------------------------------------------------------------

})
################################################################################