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
library(tidyverse)

parser <- ArgumentParser()
parser$add_argument("--seurat_infile", required=TRUE)
parser$add_argument("--diffexp_info", required=TRUE, help="JSON string with diff exp rules")
parser$add_argument("--de_tbl_basename", required=TRUE)
parser$add_argument("--outfile", required=TRUE)

args <- parser$parse_args()

seurat_infile <- args$seurat_infile
diffexp_info_json <- args$diffexp_info
de_tbl_basename <- args$de_tbl_basename
outfile <- args$outfile

cat("Args:\n")
print(args)
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------

# Parse JSON string and normalize values
# ------------------------------------------------------------------------------

diff_entry <- fromJSON(diffexp_info_json, simplifyVector = FALSE)

normalize_value <- function(x) {
  if (identical(x, "NULL") || identical(x, "null")) return(NULL)
  if (identical(x, "FALSE") || identical(x, "false")) return(FALSE)
  if (identical(x, "NA") || identical(x, "na")) return(NA)
  return(x)
}

# Normalize required fields
meta_col <- normalize_value(diff_entry$meta_col) %>% unlist()
celltype_col <- normalize_value(diff_entry$celltype_col) %>% unlist()
meta_comparison <- normalize_value(diff_entry$meta_comparison %||% NULL) %>% unlist()
group_by <- normalize_value(diff_entry$group_by %||% NULL) %>% unlist()

# Test print
cat("--------\n")
cat("Diff entry:\n")
cat(sprintf("  meta_col        : %s\n", meta_col))
cat(sprintf("  celltype_col    : %s\n", paste(celltype_col, collapse=", ")))
cat(sprintf("  meta_comparison : %s\n", if(is.null(meta_comparison)) "None" else paste(meta_comparison, collapse=", ")))
cat(sprintf("  group_by        : %s\n", if(is.null(group_by)) "None" else paste(group_by, collapse=", ")))
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  "tidyverse",
  "Seurat",
  "qs"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package %s is not installed.", pkg))
  } else {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}
# ------------------------------------------------------------------------------

# Load Seurat object
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Loading Seurat file.'), level = 'INFO')
seu = qread(file = seurat_infile)
log_msg(message = sprintf('Loaded Seurat file.'), level = 'INFO')

log_msg(
  message = sprintf(
      'Seurat total number of cells: %s\n',
      ncol(seu)
  ),
  level = 'INFO'
)
# ------------------------------------------------------------------------------

# Run differential expression
# ------------------------------------------------------------------------------
log_msg(message = sprintf("Running differential expression for meta_col = `%s`", meta_col), level = "INFO")

# Loop over celltype_col (even if single item)
for (ct_col in celltype_col) {

  log_msg(message = sprintf("Processing celltype_col = `%s`", ct_col), level = "INFO")

  # Call FindMarkers, using:
  # - seu
  # - meta_col
  # - ct_col
  # - meta_comparison
  # - group_by

  # Example placeholder:
  # de_results <- run_diff_exp(seu, meta_col=meta_col, celltype_col=ct_col,
  #                            meta_comparison=meta_comparison, group_by=group_by)

  outfile_list = differential_expression(
    seu.obj = seu,
    meta.col = meta_col,
    celltype.col = celltype_col,
    meta_comparison = meta_comparison,
    group_by = group_by,
    outfile_base = de_tbl_basename
  )

  log_msg(message = sprintf("Saving list of results filenames to %s", outfile), level = "INFO")
  write.table(data.frame(outfile = outfile_list), file = outfile, sep = "\t", quote = FALSE, row.names = FALSE)
}

log_msg(message = "Finished all differential expression analyses.", level = "INFO")

# ------------------------------------------------------------------------------

# # Save results (as outfile list)
# # ------------------------------------------------------------------------------
# write.table(
#   data.frame(dummy = "replace_with_actual_results"),
#   file = outfile,
#   sep = "\t",
#   row.names = FALSE,
#   quote = FALSE
# )


# # FUNCTIONS
# # #####################################################################################
# # Differential Expression Analysis with Seurat's FindMarkers
# # ------------------------------------------------------------------------------
# differential_expression = function(
#   seu.obj,
#   celltype.col,
#   meta.col
# ) {

#   DefaultAssay(seu.obj) = 'RNA'

#   meta = seu.obj@meta.data

#   celltypes  = unique(meta[[celltype.col]])
#   conditions = unique(meta[[meta.col]])

#   log_msg(
#     message = sprintf(
#       'Identities present in the Seurat object: \n\tCelltypes from column `%s`: %s \n\tConditions from column `%s`: %s',
#       celltype.col,
#       paste0(celltypes, collapse = ', '),
#       meta.col,
#       paste0(conditions, collapse = ', ')
#     ),
#     level = 'INFO'
#   )

#   # make combined identity
#   combo_col = paste0(celltype.col, "__", meta.col)

#   seu.obj@meta.data[[combo_col]] = paste0(
#     meta[[celltype.col]], "__", meta[[meta.col]]
#   )

#   Idents(seu.obj) = seu.obj@meta.data[[combo_col]]

#   outfile_list = c()

#   for (celltype in celltypes) {

#     for (i in 1:(length(conditions)-1)) {

#       for (j in (i+1):length(conditions)) {

#         condition1 = conditions[i]
#         condition2 = conditions[j]

#         ident1 = paste0(celltype, "__", condition1)
#         ident2 = paste0(celltype, "__", condition2)

#         log_msg(
#           message = sprintf(
#             'FindMarkers will be run with: \n\tident.1: `%s`\n\tident.2: `%s`', condition1, condition2
#           ),
#           level = 'INFO'
#         )

#         if (!(ident1 %in% Idents(seu.obj))) next
#         if (!(ident2 %in% Idents(seu.obj))) next
        
#         log_msg(
#           message = sprintf(
#             'Running differential expression (FindMarkers) for `%s` vs. `%s` in celltype `%s`', condition1, condition2, celltype
#           ),
#           level = 'INFO'
#         )

#         de = withCallingHandlers(
#           FindMarkers(
#             object = seu.obj,
#             ident.1 = ident1,
#             ident.2 = ident2,
#             logfc.threshold = 0,
#             min.pct = 0
#           ),
#           message = function(m) {
#             log_msg(message = conditionMessage(m), level = "INFO")
#           }
#         ) %>%
#           rownames_to_column("gene")

#         outfile_raw = paste0(
#           de_tbl_basename, "__",
#           meta.col, "__", condition1, "_v_", condition2, "__",
#           celltype.col, "__", gsub(' ', '_', gsub("/", "-", celltype)),
#           ".csv"
#         )

#         write.csv(de, outfile_raw, row.names = FALSE)

#         outfile_list = c(outfile_list, outfile_raw)
#       }
#     }
#   }
#   return(outfile_list)
# }

# # -----------------------------
# # Differential Expression Function
# # -----------------------------
# differential_expression <- function(seu.obj, celltype.col, meta.col, group_by=NULL, comparisons=NULL) {
  
#   DefaultAssay(seu.obj) <- 'RNA'
  
#   meta <- seu.obj@meta.data
#   celltypes <- unique(meta[[celltype.col]])
  
#   # Construct combo identity column
#   combo_cols <- if (!is.null(group_by)) c(celltype.col, meta.col, group_by) else c(celltype.col, meta.col)
#   combo_col <- paste(combo_cols, collapse="__")
#   seu.obj@meta.data[[combo_col]] <- apply(seu.obj@meta.data[, combo_cols, drop=FALSE], 1, paste, collapse="__")
#   Idents(seu.obj) <- seu.obj@meta.data[[combo_col]]
  
#   # Determine comparisons
#   if (!is.null(comparisons)) {
#     comparison_pairs <- comparisons
#   } else {
#     conditions <- unique(meta[[meta.col]])
#     comparison_pairs <- combn(conditions, 2, simplify=FALSE)
#   }
  
#   outfile_list <- c()
  
#   for (celltype in celltypes) {
#     for (pair in comparison_pairs) {
#       condition1 <- pair[1]
#       condition2 <- pair[2]
      
#       ident1 <- paste0(celltype, "__", condition1)
#       ident2 <- paste0(celltype, "__", condition2)
      
#       if (!(ident1 %in% Idents(seu.obj))) next
#       if (!(ident2 %in% Idents(seu.obj))) next
      
#       log_msg(sprintf("Running FindMarkers for %s vs %s in celltype %s", condition1, condition2, celltype), level="INFO")
      
#       de <- withCallingHandlers(
#         FindMarkers(
#           object = seu.obj,
#           ident.1 = ident1,
#           ident.2 = ident2,
#           logfc.threshold = 0,
#           min.pct = 0
#         ),
#         message = function(m) log_msg(conditionMessage(m), level="INFO")
#       ) %>% rownames_to_column("gene")
      
#       outfile_raw <- paste0(
#         de_tbl_basename, "__", meta.col, "__", condition1, "_v_", condition2, "__",
#         celltype.col, "__", gsub(' ', '_', gsub("/", "-", celltype)), ".csv"
#       )
      
#       write.csv(de, outfile_raw, row.names = FALSE)
#       outfile_list <- c(outfile_list, outfile_raw)
#     }
#   }
  
#   return(outfile_list)
# }
# # # ------------------------------------------------------------------------------
# # # #####################################################################################

# # # MAIN
# # # #####################################################################################
# # # LOAD IN MAIN OBJECT
# # # ------------------------------------------------------------------------------
# # log_msg(message = sprintf('Loading annotated Seurat.'), level = 'INFO')
# # seu = qread(
# #   file = seurat_infile
# # )
# # # ------------------------------------------------------------------------------

# # # Run differential expression
# # # ------------------------------------------------------------------------------
# # log_msg("Starting differential expression analyses...", level="INFO")
# # res_outfile_list <- differential_expression(
# #   seu.obj = seu,
# #   meta.col = meta_col,
# #   celltype.col = celltype_col,
# #   group_by = group_by_cols,
# #   comparisons = comparisons_list
# # )
# # log_msg("Finished all differential expression analyses.", level="INFO")
# # # ------------------------------------------------------------------------------


# # # #####################################################################################
