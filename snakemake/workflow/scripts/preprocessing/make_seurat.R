#!/usr/bin/env Rscript

###############################################################################
# File:        make_seurat.R
# Purpose:     Create a Seurat object for a single sample from 10x h5 input
#
# Description:
#   Reads a 10x Genomics h5 counts file and a metadata table, filters the
#   metadata to the specified sample, and constructs a Seurat object with
#   per-cell metadata attached. The resulting object is saved to disk in
#   qs2 format.
#
# Usage:
#   Rscript make_seurat.R \
#     --sample_id      <ID>   \
#     --h5_file        <PATH> \
#     --metadata_file  <PATH> \
#     --seurat_outfile <PATH>
#
# Inputs:
#   --sample_id       Sample identifier; must match the updated.ID column
#                     in the metadata file
#   --h5_file         10x Genomics h5 counts file (from Cell Ranger)
#   --metadata_file   TSV file containing per-sample metadata; must include
#                     an updated.ID column
#
# Outputs:
#   --seurat_outfile  Seurat object saved in qs2 format (.qs)
#
# Dependencies:
#   tidyverse, qs2, Seurat
#   utils.R (log_message, run_with_logging)
#
# Notes:
#   - Called per-sample by Snakemake; not intended to be run interactively.
#   - All messages, warnings, and errors are routed through run_with_logging()
#     and formatted via log_message().
###############################################################################

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
# ------------------------------------------------------------------------------


# Arg parsing
# ------------------------------------------------------------------------------
library(optparse)

option_list <- list(
  make_option("--sample_id",      type = "character", help = "Sample ID [required]",               metavar = "ID"),
  make_option("--h5_file",        type = "character", help = "10x h5 counts file [required]",      metavar = "PATH"),
  make_option("--metadata_file",  type = "character", help = "Metadata file [required]",           metavar = "PATH"),
  make_option("--seurat_outfile", type = "character", help = "Output Seurat .rds file [required]", metavar = "PATH")
)

args <- parse_args(OptionParser(option_list = option_list))

required <- c("sample_id", "h5_file", "metadata_file", "seurat_outfile")
missing  <- required[sapply(required, function(a) is.null(args[[a]]))]
if (length(missing) > 0) {
  stop(paste("Missing required arguments:", paste0("--", missing, collapse = ", ")))
}

for (f in c(args$h5_file, args$metadata_file)) {
  if (!file.exists(f)) stop(paste("File not found:", f))
}
# ------------------------------------------------------------------------------


# Load packages
# ------------------------------------------------------------------------------
packages <- c("tidyverse", "qs2", "Seurat")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    log_message(sprintf("Package not installed, skipping: %s", pkg), level = "WARN")
  } else {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    log_message(sprintf("Loaded: %s", pkg))
  }
}
# ------------------------------------------------------------------------------


# MAIN
################################################################################
run_with_logging({

  log_message(sprintf("Pipeline start — sample: %s", args$sample_id), level = "START")

  # Read metadata
  # ----------------------------------------------------------------------------
  metadata        <- read_tsv(file = args$metadata_file, show_col_types = FALSE)
  sample_metadata <- metadata %>% filter(updated.ID == args$sample_id)
  sample_id       <- sample_metadata$updated.ID

  if (nrow(sample_metadata) == 0) {
    stop(sprintf("Sample ID '%s' not found in metadata file.", args$sample_id))
  }

  log_message(sprintf("Metadata for %s:", sample_id))
  dplyr::glimpse(sample_metadata)
  # ----------------------------------------------------------------------------


  # Build Seurat object
  # ----------------------------------------------------------------------------
  cts <- Read10X_h5(filename = args$h5_file)

  so <- CreateSeuratObject(
    counts    = cts,
    project   = sample_id,
    meta.data = data.frame(barcode = colnames(cts), Full_ID = sample_id) %>%
      left_join(sample_metadata, by = join_by(Full_ID == updated.ID))
  )
  log_message(sprintf("Seurat object: %d cells, %d features", ncol(so), nrow(so)))
  # ----------------------------------------------------------------------------


  # Save
  # ----------------------------------------------------------------------------
  qs2::qs_save(object = so, file = args$seurat_outfile)
  log_message(sprintf("Saved: %s", args$seurat_outfile), level = "DONE")
  # ----------------------------------------------------------------------------

})
################################################################################