#!/usr/bin/env Rscript

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
# ------------------------------------------------------------------------------

# Arg parsing
# ------------------------------------------------------------------------------
library(argparse)

parser = ArgumentParser()

parser$add_argument("--sample_id",  required=TRUE, help="Input Seurat file")
parser$add_argument("--h5_file", required=TRUE, help="h5 counts file")
parser$add_argument("--metadata_file", required=TRUE, help="Metadata file")
parser$add_argument("--seurat_outfile", required=TRUE, help="Output Seurat file")

args = parser$parse_args()

sample_id = args$sample_id
h5_file = args$h5_file
metadata_file = args$metadata_file
seurat_outfile = args$seurat_outfile
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  # Utility
  "tidyverse",
  "qs",

  # Analysis
  "Seurat"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(sprintf("Package %s is not installed.", pkg))
  } else {
    suppressPackageStartupMessages(
      library(pkg, character.only = TRUE)
    )
  }
}
# ------------------------------------------------------------------------------

# MAIN
################################################################################
# Read metadata file
# --------------------------------------------------------------------------
metadata = read_tsv(
    file = metadata_file
)
# --------------------------------------------------------------------------

# Set sample name and id
# --------------------------------------------------------------------------
sample_metadata = metadata %>%
    filter(updated.ID == sample_id)
sample_id = sample_metadata$updated.ID

log_msg(
  message = sprintf('Metadata for %s', sample_id),
  level = 'INFO'
)
dplyr::glimpse(sample_metadata)
# --------------------------------------------------------------------------

# Read in file (h5) and make Seurat object
# --------------------------------------------------------------------------
log_msg(
  message = sprintf('Reading 10x h5 file for sample %s', sample_id),
  level = 'INFO'
)
cts = Read10X_h5(filename = h5_file)

log_msg(
  message = sprintf('Creating Seurat object for sample %s', sample_id),
  level = 'INFO'
)
so = CreateSeuratObject(
  counts = cts,
  project = sample_id,
  meta.data = data.frame(
    barcode = colnames(cts),
    Full_ID = sample_id
  ) %>%
  left_join(
    sample_metadata, by = join_by(Full_ID == updated.ID)
  )
)

log_msg(
  message = sprintf('Seurat object created for sample %s', sample_id),
  level = 'INFO'
)
# --------------------------------------------------------------------------

# Save the object
# --------------------------------------------------------------------------
log_msg(
  message = sprintf('Saving Seurat object of sample %s', sample_id),
  level = 'INFO'
)
qs::qsave(
  x = so,
  file = seurat_outfile
)
log_msg(
  message = sprintf('Seurat object of sample %s saved successfully!', sample_id),
  level = 'INFO'
)
# --------------------------------------------------------------------------
################################################################################