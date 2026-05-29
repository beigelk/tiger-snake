#!/usr/bin/env Rscript

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------

# Arg parsing
# ------------------------------------------------------------------------------
library(argparse)

parser = ArgumentParser()

parser$add_argument("--seurat_infile",  required=TRUE, help="Input Seurat file")
parser$add_argument("--anno_outfile", required=TRUE, help="File of annotations (DFrame, saved as qs)")

args = parser$parse_args()

seurat_infile = args$seurat_infile
anno_outfile = args$anno_outfile
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  # Utility
  "tidyverse",
  "qs",

  # Analysis
  "Seurat",
  "SeuratWrappers",
  "SingleCellExperiment",
  "SingleR"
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

# Prepare query data
# ------------------------------------------------------------------------------
# Query data
log_msg(message = sprintf('Reading in query data: %s', seurat_infile), level = 'INFO')
query_data = qs::qread(
    file = seurat_infile
)
# ------------------------------------------------------------------------------

# Convert to SCE Object
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Converting query data to SingleCellExperiment'), level = 'INFO')
query_data = as.SingleCellExperiment(query_data)
# ------------------------------------------------------------------------------

# ANNOTATION USING SINGLER
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Loading MonacoImmuneData reference'), level = 'INFO')
monaco_ref = celldex::MonacoImmuneData(ensembl = FALSE)

log_msg(message = sprintf('Starting SingleR run.'), level = 'INFO')
prediction = SingleR(
    test = query_data,
    ref = monaco_ref,
    assay.type.test = 1,
    labels = colData(monaco_ref)[, 'label.fine']
    )
log_msg(message = sprintf('SingleR run completed successfully'), level = 'INFO')

log_msg(message = sprintf('SingleR results saving to %s', anno_outfile), level = 'INFO')
qs::qsave(
    prediction,
    file = anno_outfile
)
log_msg(message = sprintf('SingleR results saved successfully'), level = 'INFO')
# ------------------------------------------------------------------------------
