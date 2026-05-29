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
parser$add_argument("--tcr_dir",  required=TRUE, help="Input Seurat file")
parser$add_argument("--sample_id",  required=TRUE, help="Input Seurat file")
parser$add_argument("--seurat_outfile",  required=TRUE, help="Input Seurat file")
parser$add_argument("--combined_tcr_outfile",  required=TRUE, help="Input Seurat file")

args = parser$parse_args()

seurat_infile = args$seurat_infile
tcr_dir = args$tcr_dir
sample_id = args$sample_id
seurat_outfile = args$seurat_outfile
combined_tcr_outfile = args$combined_tcr_outfile
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  # Utility
  "tidyverse",
  "qs",

  # Analysis
  "Seurat",
  "scRepertoire"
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
h5_file_colname = 'h5.name'
tcr_dir_suffix = '_TCR'
# ------------------------------------------------------------------------------

# FUNCTIONS
################################################################################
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

# GET LIST OF THE h5 FILES OF TCR DATA
# ------------------------------------------------------------------------------
tcr_dir_df = data.frame(tcr_dir_name = gsub(tcr_dir_suffix, '', list.files(tcr_dir)))
h5_file_df = seu@meta.data %>%
    dplyr::select(all_of(c(sample_id, h5_file_colname))) %>%
    unique() %>%
    remove_rownames() %>%
    full_join(tcr_dir_df, by = join_by(!!sym(sample_id) == tcr_dir_name),
    keep = TRUE
)

drop_from_seu = setdiff(h5_file_df[, sample_id], h5_file_df[, 'tcr_dir_name'])
log_msg(
    message = sprintf(
        'The following samples are present in the Seurat object but do not have TCR data:\n%s',
        paste0('\t', paste0(drop_from_seu, collapse = '\n\t'), '\n')
    ),
    level = 'INFO'
)

log_msg(
    message = sprintf(
        'The following samples have TCR data but are not present in the Seurat object:\n%s',
        paste0('\t', paste0(setdiff(h5_file_df[, 'tcr_dir_name'], h5_file_df[, sample_id]), collapse = '\n\t'), '\n')
    ),
    level = 'INFO'
)
# ------------------------------------------------------------------------------

# GATHER TCR DATA
# ------------------------------------------------------------------------------
# List for storing the TCR data
contig_anno = vector(mode = "list")

h5_files = h5_file_df %>%
  filter(if_all(everything(), ~ !is.na(.x))) %>%
  pull(tcr_dir_name)

for (sample in h5_files) {

    contig_filename = paste0(tcr_dir, sample, tcr_dir_suffix, '/filtered_contig_annotations.csv')

    log_msg(
        message = sprintf('Loading TCR data for %s from file in directory %s', sample, contig_filename),
        level = 'INFO'
    )

    sample_tcr = read.csv(contig_filename)

    log_msg(
        message = sprintf('Contig annotation file for `%s` contains %s cells.', basename(dirname(contig_filename)), length(readLines(contig_filename))),
        level = 'INFO'
    )

    contig_anno[[sample]] = sample_tcr
}

log_msg(
    message = sprintf('Contig annotation file for %s samples loaded.', length(contig_anno)),
    level = 'INFO'
)

# ------------------------------------------------------------------------------

# COMBINE TCR DATA
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Creating combined TCR object in scRepertoire.'), level = 'INFO')

combined_TCR = ''
combined_TCR = combineTCR(
  contig_anno,
  samples = names(contig_anno),
  removeNA = FALSE, 
  removeMulti = FALSE, 
  filterMulti = FALSE
)

log_msg(
    message = sprintf(
        'Created combined TCR object in scRepertoire, which has a total of %s cells.',
        lapply(combined_TCR, function(x) { nrow(x) }) %>% unlist() %>% unname() %>% sum()
    ),
    level = 'INFO'
)
# ------------------------------------------------------------------------------


# Add barcodes as a column in metadata
# ------------------------------------------------------------------------------
log_msg(
    message = sprintf(
        'Adding sample barcodes as a metadata column. Using the current barcodes (colnames) which have a prepended sample_id from column `%s`.',
        sample_id
    ),
    level = 'INFO'
)

seu@meta.data$sample_barcode <- paste0(colnames(seu))
# ------------------------------------------------------------------------------

# ADD TCR DATA TO SEURAT OBJECT
# ------------------------------------------------------------------------------
# Add into Seurat object (adds to Seurat metadata)
Idents(seu) = sample_id

log_msg(message = sprintf('Main Seurat has %s cells.', ncol(seu)), level = 'INFO')

# Combine the expression -- BARCODES MUST MATCH
seu = combineExpression(
    combined_TCR,
    seu,
    cloneCall = "gene",
    group.by = "sample",
    proportion = FALSE,
    cloneSize = c(
        Single = 1,
        Small = 5,
        Medium = 20,
        Large = 100,
        Hyperexpanded = 500
    )
)
# ------------------------------------------------------------------------------------

# SAVING COMBINED TCR OBJECT
# ------------------------------------------------------------------------------------
log_msg(message = sprintf('Saving combined TCR file.'), level = 'INFO')
qsave(
  x = combined_TCR,
  file = combined_tcr_outfile
)
log_msg(message = sprintf('Saved combined TCR file.'), level = 'INFO')
# ------------------------------------------------------------------------------------

# SAVING SEURAT OBJECT
# ------------------------------------------------------------------------------------
log_msg(message = sprintf('Saving Seurat with TCR data added.'), level = 'INFO')
qsave(
  x = seu,
  file = seurat_outfile
)
log_msg(message = sprintf('Saved Seurat with TCR data added.'), level = 'INFO')
# ------------------------------------------------------------------------------------
