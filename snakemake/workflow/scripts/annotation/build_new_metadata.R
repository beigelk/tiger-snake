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

parser$add_argument("--metadata_infile",  required=TRUE, help="Input Seurat file")
parser$add_argument("--metadata_to_add",  required=TRUE, help="Input metadata file (JSON)")
parser$add_argument("--new_metadata_outfile",  required=TRUE, help="Output metadata file (tsv)")

args = parser$parse_args()

metadata_infile = args$metadata_infile
metadata_to_add = args$metadata_to_add
new_metadata_outfile = args$new_metadata_outfile
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  # Utility
  "tidyverse",
  "qs",
  "jsonlite",
  "stringr",
  "tools"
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

# FUNCTIONS
################################################################################
# Map data from JSON
# ------------------------------------------------------------------------------
apply_json_mappings = function(
    meta.df,
    json.spec,
    strict = TRUE
) {

  for (new.col in names(json.spec)) {
    
    spec = json.spec[[new.col]]
    
    # Determine source columns dynamically
    cols = spec$source_columns
    if (is.null(cols)) {
      cols = spec$source_column
    }
    
    if (is.null(cols)) {
      stop("No source_column(s) defined for: ", new.col)
    }
    
    rules         = spec$rules
    levels        = spec$levels
    source_levels = spec$source_levels
    
    # ---- Build lookup keys ----
    if (length(cols) == 1) {
      
      if (!cols %in% colnames(meta.df)) {
        stop("Column not found in metadata: ", cols)
      }
      
      keys = as.character(meta.df[[cols]])
      keys[is.na(keys)] = "NA"
      
    } else {
      
      missing_cols = setdiff(cols, colnames(meta.df))
      if (length(missing_cols) > 0) {
        stop("Missing columns in metadata: ",
             paste(missing_cols, collapse = ", "))
      }

      keys = apply(
        meta.df[, cols, drop = FALSE],
        1,
        function(x) {
          x = ifelse(is.na(x), "NA", as.character(x))
          paste(x, collapse = ",")
        }
      )
    }
    
    # ---- Apply mapping ----
    meta.df[[new.col]] = unname(rules[keys])
    
    # ---- Strict unmapped check ----
    if (strict && any(is.na(meta.df[[new.col]]))) {
      unmapped = unique(keys[is.na(meta.df[[new.col]])])
      stop(
        "Unmapped values in ", new.col, ": ",
        paste(unmapped, collapse = "; ")
      )
    }
    
    # ---- Apply factor levels (new column) ----
    if (!is.null(levels)) {
      meta.df[[new.col]] = factor(meta.df[[new.col]], levels = levels)
    }
    
    # ---- Relevel source column if defined (single-column only) ----
    if (!is.null(source_levels) && length(cols) == 1) {
      meta.df[[cols]] = factor(meta.df[[cols]], levels = source_levels)
    }
  }
  
  return(meta.df)
}
# ------------------------------------------------------------------------------
################################################################################

# MAIN
################################################################################
# LOAD IN METADATA
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Loading main metadata file'), level = 'INFO')
main_meta = read.table(
  file = metadata_infile,
  header = TRUE,
  sep = '\t'
)
# ------------------------------------------------------------------------------

# Read in metadata JSON
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Loading additional metadata file'), level = 'INFO')
json_meta = jsonlite::fromJSON(
    txt = metadata_to_add
)

source_cols = unique(
  unlist(lapply(json_meta, function(x) {
  if (!is.null(x$source_columns)) {
    x$source_columns
  } else {
    x$source_column
  }
})))
# ------------------------------------------------------------------------------

# Get Seurat metadata
# ------------------------------------------------------------------------------
main_meta = main_meta %>%
    dplyr::select(
        c(which(colnames(main_meta) %in% source_cols))
    ) %>%
    remove_rownames() %>%
    mutate(across(where(is.character), trimws)) %>%
    distinct()
# ------------------------------------------------------------------------------

# Get table of mappings from JSON
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Generating mappings'), level = 'INFO')
new_meta = apply_json_mappings(
    meta.df = main_meta,
    json.spec = json_meta
) %>% tibble()
# ------------------------------------------------------------------------------

# Write out table
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Writing mapping table to file'), level = 'INFO')
write.table(
  new_meta,
  file = paste0(tools::file_path_sans_ext(new_metadata_outfile), '.tsv'),
  sep = '\t', 
  quote = FALSE,
  row.names = FALSE
)
saveRDS(
  new_meta,
  file = new_metadata_outfile
)
log_msg(message = sprintf('Mapping table written to file'), level = 'INFO')
# ------------------------------------------------------------------------------
################################################################################



