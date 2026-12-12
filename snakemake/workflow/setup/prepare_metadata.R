#!/usr/bin/env Rscript

###############################################################################
# File:        prepare_metadata.R
# Purpose:     Build unified project metadata table
#
# Description:
#   Harmonizes clinical metadata, supplementary metadata, and sequencing
#   file identifiers into a single project-level metadata table for
#   downstream analysis.
#
# Usage:
#   Rscript prepare_metadata.R \
#     --data_dir               <PATH> \
#     --metadata_main          <PATH> \
#     --metadata_supp          <PATH> \
#     --metadata_rename        <PATH> \
#     --project_metadata_file  <PATH>
#
# Inputs:
#   --data_dir               Directory containing 10x h5 files
#   --metadata_main          Clinical metadata (Excel)
#   --metadata_supp          Supplementary metadata (CSV-like)
#   --metadata_rename        ID mapping table (CSV)
#
# Outputs:
#   --project_metadata_file  Tab-delimited merged metadata file
#
# Dependencies:
#   tidyverse, mgsub, xlsx
#   utils.R (log_message, run_with_logging)
#
# Notes:
#   - Assumes consistent ID structure across datasets
#   - Designed for pipeline execution (Snakemake)
###############################################################################

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
# ------------------------------------------------------------------------------


# Arg parsing
# ------------------------------------------------------------------------------
library(optparse)

option_list <- list(
  make_option("--data_dir",              type = "character", help = "Data directory [required]",              metavar = "PATH"),
  make_option("--metadata_main",         type = "character", help = "Clinical metadata [required]",           metavar = "PATH"),
  make_option("--metadata_supp",         type = "character", help = "Supplementary metadata [required]",      metavar = "PATH"),
  make_option("--metadata_rename",       type = "character", help = "Rename table [required]",                metavar = "PATH"),
  make_option("--project_metadata_file", type = "character", help = "Output metadata file [required]",        metavar = "PATH")
)

args <- parse_args(OptionParser(option_list = option_list))

required <- c("data_dir", "metadata_main", "metadata_supp", "metadata_rename", "project_metadata_file")
missing  <- required[sapply(required, function(a) is.null(args[[a]]))]

if (length(missing) > 0) {
  stop(paste("Missing required arguments:", paste0("--", missing, collapse = ", ")))
}

for (f in c(args$metadata_main, args$metadata_supp, args$metadata_rename)) {
  if (!file.exists(f)) stop(paste("File not found:", f))
}

if (!dir.exists(args$data_dir)) {
  stop(paste("Directory not found:", args$data_dir))
}
# ------------------------------------------------------------------------------


# Load packages
# ------------------------------------------------------------------------------
packages <- c("tidyverse", "mgsub", "xlsx")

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

  log_message("Pipeline start — metadata preparation", level = "START")

  # Clinical metadata
  # ----------------------------------------------------------------------------
  log_message(sprintf("Reading clinical metadata: %s", args$metadata_main))

  clin_meta <- read.xlsx2(file = args$metadata_main, sheetIndex = 1)

  rename_tbl <- read.table(
    file   = args$metadata_rename,
    sep    = ",",
    header = TRUE
  )

  clin_meta_edit <- clin_meta %>%
    mutate(
      clin.ID = mgsub(
        pattern     = c("-", "_", " "),
        replacement = c("", "", ""),
        VCFS.ID
      )
    ) %>%
    mutate(
      previous.ID = case_when(
        grepl("^[[:digit:]]+", clin.ID) ~ paste0("C", clin.ID),
        .default = clin.ID
      )
    ) %>%
    left_join(rename_tbl, by = join_by(previous.ID == previous)) %>%
    mutate(updated.ID = ifelse(is.na(new), previous.ID, new)) %>%
    mutate(Problem.List = gsub("\\\n", "", Problem.List)) %>%
    mutate(Problem.List = gsub("\\\t", "", Problem.List)) %>%
    dplyr::select(-c("new"))

  log_message(sprintf("Clinical metadata: %d rows", nrow(clin_meta_edit)))
  # ----------------------------------------------------------------------------


  # Supplementary metadata
  # ----------------------------------------------------------------------------
  log_message(sprintf("Reading supplementary metadata: %s", args$metadata_supp))

  metadata <- read.table(args$metadata_supp, sep = ",") %>%
    t() %>%
    as.data.frame() %>%
    dplyr::rename(id = V1) %>%
    tidyr::separate(col = "id", into = c("ID", "Group"), sep = "_")

  metadata_filt <- metadata %>%
    dplyr::filter(ID %in% clin_meta_edit$updated.ID) %>%
    tibble::remove_rownames()

  log_message(sprintf("Supplementary metadata (filtered): %d rows", nrow(metadata_filt)))
  # ----------------------------------------------------------------------------


  # Sequencing files
  # ----------------------------------------------------------------------------
  log_message(sprintf("Scanning data directory: %s", args$data_dir))

  h5.files <- list.files(args$data_dir)

  h5.names <- unlist(lapply(
    h5.files,
    function(i) gsub("_filtered_feature_bc_matrix.h5", "", i, perl = TRUE)
  ))

  sample.names <- unlist(lapply(
    h5.names,
    function(i) gsub("_Ch22.*", "", i, perl = TRUE)
  ))

  sample.ids <- unlist(lapply(
    sample.names,
    function(i) gsub("_", "", i, perl = TRUE)
  ))

  all_ids <- data.frame(
    h5.file     = h5.files,
    h5.name     = h5.names,
    sample.name = sample.names,
    sample.id   = sample.ids
  )

  log_message(sprintf("Detected %d sequencing files", nrow(all_ids)))
  # ----------------------------------------------------------------------------


  # Final integration
  # ----------------------------------------------------------------------------
  log_message("Merging metadata sources")

  project_metadata <- clin_meta_edit %>%
    left_join(all_ids, by = join_by(updated.ID == sample.id)) %>%
    left_join(metadata_filt, by = join_by(updated.ID == ID)) %>%
    dplyr::filter(Include == "y") %>%
    tibble() %>%
    mutate_all(na_if, "") %>%
    mutate(Sample_ID = updated.ID)

  log_message(sprintf("Final metadata: %d rows, %d columns",
                      nrow(project_metadata), ncol(project_metadata)))
  # ----------------------------------------------------------------------------


  # Output
  # ----------------------------------------------------------------------------
  dir.create(dirname(args$project_metadata_file), showWarnings = FALSE, recursive = TRUE)
  write.table(
    project_metadata,
    file      = args$project_metadata_file,
    sep       = "\t",
    quote     = FALSE,
    row.names = FALSE
  )

  log_message(sprintf("Saved: %s", args$project_metadata_file), level = "DONE")
  # ----------------------------------------------------------------------------

})
################################################################################