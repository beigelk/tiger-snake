#!/usr/bin/env Rscript

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------

# Arg parsing
# ------------------------------------------------------------------------------
library(argparse)
library(jsonlite)

parser <- ArgumentParser()
parser$add_argument("--seurat_infile", required=TRUE)
parser$add_argument("--subsets", required=TRUE, help="JSON string with subset rules")
parser$add_argument("--seurat_outfile", required=TRUE)

args <- parser$parse_args()

print(args)

seurat_infile  <- args$seurat_infile
seurat_outfile <- args$seurat_outfile
# ------------------------------------------------------------------------------

# Parse JSON string and normalize values
# ------------------------------------------------------------------------------
subsets_list <- fromJSON(args$subsets, simplifyVector = FALSE)

# Normalize special strings early
normalize_value <- function(x) {
  if (identical(x, "NULL") || identical(x, "null")) return(NULL)
  if (identical(x, "FALSE") || identical(x, "false")) return(FALSE)
  if (identical(x, "NA") || identical(x, "na")) return(NA)
  return(x)
}

subsets_list <- lapply(subsets_list, function(subset_rule) {
  list(
    subset_col      = normalize_value(subset_rule$col),
    subset_criteria = normalize_value(subset_rule$criteria),
    leveling        = unlist(normalize_value(subset_rule$leveling)),
    subset_tbl_file = normalize_value(subset_rule$table),
    table_id        = normalize_value(subset_rule$table_id),
    seurat_id       = normalize_value(subset_rule$seurat_id),
    invert          = normalize_value(subset_rule$invert %||% FALSE)
  )
})

# Test print
subsets_list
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

# Set other vars
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------

# FUNCTIONS
################################################################################
# Main functions sourced from snakemake/workflow/scripts/utils/utils_seurat.R'
################################################################################

# MAIN
################################################################################
# LOAD IN MAIN OBJECT
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Loading Seurat file.'), level = 'INFO')
seu = qread(
    file = seurat_infile
)
# ------------------------------------------------------------------------------

# Subset if required vars are supplied (multiple rules)
# ------------------------------------------------------------------------------
# seu=seu_big
if (length(subsets_list) == 0) {

  log_msg(
    message = 'No subset rules provided. Returning unedited Seurat object.',
    level = 'INFO'
  )

} else {

  for (subset_rule in subsets_list) {
    subset_col      <- subset_rule$subset_col
    subset_criteria <- subset_rule$subset_criteria
    subset_tbl_file <- subset_rule$subset_tbl_file
    table_id        <- subset_rule$table_id
    seurat_id       <- subset_rule$seurat_id
    invert          <- subset_rule$invert
    leveling        <- subset_rule$leveling

    # Everything is now either NULL, FALSE, or a proper value
    cat("--------\n")
    cat(sprintf("Subset rule:\n  subset_col      : %s\n", ifelse(is.null(subset_col), "NULL", subset_col)))
    cat(sprintf("  subset_criteria : %s\n", ifelse(is.null(subset_criteria), "NULL", paste0(subset_criteria, collapse = ", "))))
    cat(sprintf("  leveling        : %s\n", ifelse(is.null(leveling), "NULL", paste0(leveling, collapse = ", "))))
    cat(sprintf("  subset_tbl_file : %s\n", ifelse(is.null(subset_tbl_file), "NULL", subset_tbl_file)))
    cat(sprintf("  table_id        : %s\n", ifelse(is.null(table_id), "NULL", table_id)))
    cat(sprintf("  seurat_id       : %s\n", ifelse(is.null(seurat_id), "NULL", seurat_id)))
    cat(sprintf("  invert          : %s\n", invert))


    # Skip rules with no col or criteria
    req_vars <- c(subset_col, subset_criteria)
    if (all(sapply(req_vars, is.null))) {
      log_msg(
        message = 'Subset rule has no col or criteria, skipping this rule.',
        level = 'INFO'
      )
      next
    } else if (any(sapply(req_vars, is.null)) && any(!sapply(req_vars, is.null))) {
      log_msg(
        message = sprintf('Subset rule is incomplete (col/criteria mismatch). Exiting.'),
        level = 'ERROR'
      )
      stop('See above.')
    }

    # Apply subsetting
    seu <- subset_seurat(
      seu.obj = seu,
      subset.col = subset_col,
      subset.criteria = subset_criteria,
      subset.tbl.file = subset_tbl_file,
      seurat.id = seurat_id,
      table.id = table_id,
      invert = invert,
      leveling = leveling
    )
  }
}
# ------------------------------------------------------------------------------

# SAVING SEURAT OBJECT
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Saving Seurat.'), level = 'INFO')
qsave(
  x = seu,
  file = seurat_outfile
)
log_msg(message = sprintf('Saved Seurat.'), level = 'INFO')
# ------------------------------------------------------------------------------