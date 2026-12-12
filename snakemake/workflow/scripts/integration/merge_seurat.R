#!/usr/bin/env Rscript

###############################################################################
# File:        merge_seurat.R
# Purpose:     Merge multiple Seurat objects into a single object
#
# Description:
#   Loads multiple Seurat objects from disk, logs summary statistics for each,
#   merges them into a single Seurat object, and saves the result to disk.
#
# Usage:
#   Rscript merge_seurat.R \
#     --seurat_infiles  <PATH1,PATH2,...> \
#     --seurat_outfile  <PATH>
#
# Inputs:
#   --seurat_infiles   Comma-separated list of Seurat object files (.qs2)
#   --seurat_outfile   Output merged Seurat object (.qs2)
#
# Outputs:
#   --seurat_outfile   Merged Seurat object saved in qs2 format
#
# Dependencies:
#   tidyverse, qs2, Seurat
#   utils.R (log_message, run_with_logging)
#
# Notes:
#   - Intended for pipeline execution (e.g., Snakemake).
#   - All logging routed through run_with_logging().
###############################################################################

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
# ------------------------------------------------------------------------------


# Arg parsing
# ------------------------------------------------------------------------------
library(optparse)

option_list <- list(
  make_option("--seurat_infile_dir",  type = "character", help = "Comma-separated Seurat files [required]", metavar = "PATHS"),
  make_option("--seurat_outfile",     type = "character", help = "Output Seurat file [required]",           metavar = "PATH")
)

args <- parse_args(OptionParser(option_list = option_list))

required <- c("seurat_infile_dir", "seurat_outfile")
missing  <- required[sapply(required, function(a) is.null(args[[a]]))]
if (length(missing) > 0) {
  stop(paste("Missing required arguments:", paste0("--", missing, collapse = ", ")))
}

# Parse infile list
seurat_infile_list <- paste0(args$seurat_infile_dir, '/', list.files(args$seurat_infile_dir))
log_message(sprintf("List of sample files:\n\t%s", paste0(seurat_infile_list, collapse = '\n\t')), level = "INFO")

# Validate files exist
for (f in seurat_infile_list) {
  if (!file.exists(f)) stop(paste("File not found:", f))
}

log_message(sprintf("Number of samples to be merged: %s", length(seurat_infile_list)), level = "INFO")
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


# Options
# ------------------------------------------------------------------------------
options(future.globals.maxSize = 200000 * 1024^2)
# ------------------------------------------------------------------------------


# MAIN
################################################################################
run_with_logging({

  log_message("Pipeline start", level = "START")

  log_message(sprintf("Output file: %s", args$seurat_outfile))
  log_message(sprintf("Number of input Seurat objects: %d", length(seurat_infile_list)))

  # Load Seurat objects
  # ----------------------------------------------------------------------------
  log_message("Loading Seurat objects")

  seurat_objs  <- vector("list", length(seurat_infile_list))
  seurat_names <- character(length(seurat_infile_list))

  for (i in seq_along(seurat_infile_list)) {
    f <- seurat_infile_list[[i]]

    seurat_objs[[i]]  <- qs2::qs_read(f)
    seurat_names[[i]] <- seurat_objs[[i]]@project.name

    log_message(sprintf(
      "[%d/%d] Loaded: %s (%d cells, %d features)",
      i,
      length(seurat_infile_list),
      f,
      ncol(seurat_objs[[i]]),
      nrow(seurat_objs[[i]])
    ))
  }

  names(seurat_objs) <- seurat_names
  # ----------------------------------------------------------------------------


  # Merge Seurat objects
  # ----------------------------------------------------------------------------
  if (length(seurat_objs) == 1) {
    log_message("Only one Seurat object provided; skipping merge", level = "WARN")
    merged_seurat <- seurat_objs[[1]]
  } else {
    log_message("Merging Seurat objects")

    merged_seurat <- merge(
      x = seurat_objs[[1]],
      y = seurat_objs[2:length(seurat_objs)],
      add.cell.ids = names(seurat_objs)
    )

    log_message(sprintf(
      "Merged Seurat object: %d cells, %d features",
      ncol(merged_seurat),
      nrow(merged_seurat)
    ))
  }
  # ----------------------------------------------------------------------------


  # Save
  # ----------------------------------------------------------------------------
  qs2::qs_save(
    object = merged_seurat,
    file   = args$seurat_outfile
  )

  log_message(sprintf("Saved: %s", args$seurat_outfile), level = "DONE")
  # ----------------------------------------------------------------------------

})
################################################################################