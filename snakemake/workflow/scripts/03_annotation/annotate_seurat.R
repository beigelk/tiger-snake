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
parser$add_argument("--annotation_infile", required=TRUE, help="")
parser$add_argument("--annotation_label_prefix", required=TRUE, help="")
parser$add_argument("--new_metadata_infile", required=TRUE, help="")
parser$add_argument("--new_annotation_infile", required=TRUE, help="")
parser$add_argument("--figure_outfile_base", required=TRUE, help="")
parser$add_argument("--seurat_outfile", required=TRUE, help="Output Seurat file")
parser$add_argument("--new_project_metadata_outfile", required=TRUE, help="")

args = parser$parse_args()

seurat_infile = args$seurat_infile
annotation_infile = args$annotation_infile
annotation_label_prefix = args$annotation_label_prefix
new_metadata_infile = args$new_metadata_infile
new_annotation_infile = args$new_annotation_infile
figure_outfile_base = args$figure_outfile_base
seurat_outfile = args$seurat_outfile
new_project_metadata_outfile = args$new_project_metadata_outfile
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  # Utility
  "tidyverse",
  "qs",
  "jsonlite",
  "stringr",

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

# FUNCTIONS
################################################################################
# ADD SINGLER ANNOTATION TO MAIN SEURAT OBJECT
# ------------------------------------------------------------------------------
add_singler_anno = function(
  anno.filename,
  anno.name,
  seu.obj
) {

  anno.tbl = as.data.frame(qread(anno.filename))

  lab = paste0(anno.name, '_labels')
  pr.lab = paste0(anno.name, '_pruned_labels')

  # Add metadata to table of existing seurat data via left_join
  new.meta.data = seu.obj@meta.data %>%
    rownames_to_column('id_barcode') %>%
    left_join(
    anno.tbl %>%
      dplyr::select(labels, pruned.labels) %>%
      rownames_to_column('id_barcode')
    )

  seu.obj = AddMetaData(
    seu.obj,
    new.meta.data$labels,
    col.name = lab
  )

  seu.obj = AddMetaData(
    seu.obj,
    new.meta.data$pruned.labels,
    col.name = pr.lab
  )
  
  return(seu.obj)
}
# ------------------------------------------------------------------------------

# ADD METADATA FROM A TABLE
# ------------------------------------------------------------------------------
add_metadata = function(
  seu.obj,
  meta.file,
  join.cols = NULL,
  meta.prefix = NULL
) {

  meta = readRDS(
    file = meta.file
  )

  new.colnames = NULL

  # Get metadata prefix to add if it exists
  if (!is.null(meta.prefix)) {

    log_msg(message = sprintf('Adding `%s` as a prefix for the metadata columns to be added.', meta.prefix), level = 'INFO')

    new.colnames = setNames(
      object = paste0(meta.prefix, '_', colnames(meta)),
      nm = colnames(meta)
    )

    log_msg(
      message = sprintf(
        "Added `%s` as a prefix for metadata columns: %s",
        meta.prefix,
        paste(sprintf("%s -> %s", names(new.colnames), new.colnames), collapse = ", ")
      ),
      level = "INFO"
    )
  }
  
  if (!is.null(new.colnames) && (all(unlist(unname(new.colnames)) %in% colnames(seu.obj@meta.data)))) {
      
    log_msg(
      message = sprintf(
        'All metadata columns with prefixed names (prefix: `%s`) are already present in the Seurat object.',
        meta.prefix
      ),
      level = 'INFO'
    )

    log_msg(message = sprintf('Returning unedited Seurat object.'), level = 'INFO')
    return(seu)

  }

  # Main if block
  if (all(colnames(meta) %in% colnames(seu.obj@meta.data))) {
    
    log_msg(message = sprintf('All metadata columns are already present in the Seurat object.', meta.prefix), level = 'INFO')

  } else {
    
    if (is.null(join.cols)) {

      join.cols = intersect(colnames(meta), colnames(seu.obj@meta.data))

      if (length(join.cols) != 0) {

        new.seu.meta = seu.obj@meta.data %>%
          left_join(
            meta,
            by = join.cols
          ) %>%
          dplyr::select(colnames(meta))

        log_msg(
          message = paste0('Using intersecting colnames in Seurat and metadata for joining: "', paste0(join.cols, collapse = '", "'), '"'),
          level = 'INFO'
        )

      } else {

        log_msg(
          message = sprintf(
            'No matching colnames between Seurat and metadata.\nSeurat colnames: %s\nMetadata colnames: %s',
            paste0(colnames(seu.obj@meta.data), collapse = '", "'),
            paste0(colnames(meta), collapse = '", "')
          ),
          level = 'INFO'
        )
        stop('See error above.')
      
      }
 
    
    } else if (length(join.cols) == 1) {

      # If the length is 1, that means that one colname was supplied
      # If this is NOT in metadata, we need to make a join.cols of length 2
      # where first element is the seurat obj column and the second is the first colname of the metadata
      
      if (!join.cols %in% colnames(meta) && join.cols %in% colnames(seu.obj@meta.data)) {

        log_msg(
          message = sprintf(
            'Column for joining `%s` not present in Seurat metadata, using first colname of metadata (`%s`) for joining.',
            join.cols,
            colnames(meta)[1]
          ),
          level = 'INFO'
        )
        join.cols = c(join.cols, colnames(meta)[1])

      } else if (!join.cols %in% colnames(seu.obj@meta.data)) {

        log_msg(message = sprintf('Column for joining `%s` not present in Seurat metadata.', join.cols), level = 'ERROR')
        log_msg(message = paste0('Columns in Seurat metadata:\n"', paste0(colnames(seu.obj@meta.data), collapse = '", "'), '"'), level = 'INFO')
        stop('See error above.')

      } else {
        log_msg(
          message = sprintf('Column for joining `%s` present in Seurat metadata and metadata and will be used for joining.', join.cols),
          level = 'INFO'
        )
        join.cols = join.cols
    
      }
    
      log_msg(
        message = sprintf(
          'Columns to be used for joining:\nFor Seurat object: %s\nFor metadata table: %s',
          join.cols[1],
          join.cols[length(join.cols)]
        ),
        level = 'INFO'
      )
      
      new.seu.meta = seu.obj@meta.data %>%
        left_join(
          meta,
          by = join_by(!!rlang::sym(join.cols[1]) == !!rlang::sym(join.cols[2])),
          keep = TRUE
        ) %>%
        dplyr::select(colnames(meta))

    } else {

      log_msg(message = sprintf('Either one or two join.cols should be supplied, or join.cols should be left empty.'), level = 'ERROR')
      stop()
    
    }

    for (col in setdiff(colnames(meta), colnames(seu.obj@meta.data))) {

      if (!is.null(new.colnames)) {
        colname = new.colnames[[col]]
      } else {
        colname = col 
      }

      log_msg(
        message = sprintf(
          'Adding `%s` column from metadata named as `%s`, with the following levels:\n%s',
          col,
          colname,
          paste0('\n"', paste0(levels(new.seu.meta[, col]), collapse = '", "'), '"\n\n')
        ),
        level = 'INFO'
      )

      seu.obj = AddMetaData(
        object = seu.obj,
        metadata = new.seu.meta[, col],
        col.name = colname
      )
    }
    log_msg(message = sprintf('All metadata (with levels) added successfully.'), level = 'INFO')
  }

  return(seu.obj)
}
# ------------------------------------------------------------------------------

# Make table of metadata from a Seurat object
# ------------------------------------------------------------------------------
make_sample_metadata_tbl = function(
  seu.obj, 
  sample.id
) {
  meta = seu.obj@meta.data
  sample_level_cols = sapply(meta, function(col) {
    all(tapply(col, meta[, sample.id], function(x) length(unique(x)) == 1))
  })

  sample_level_meta = meta[, sample_level_cols] %>%
    remove_rownames() %>%
    distinct()

  return(sample_level_meta)
}
# ------------------------------------------------------------------------------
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

# ADD IN ANNOTATIONS TO SEURAT OBJECT
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Adding SingleR annotations.'), level = 'INFO')
seu = add_singler_anno(
    seu.obj = seu,
    anno.filename = annotation_infile,
    anno.name = annotation_label_prefix
)
# ------------------------------------------------------------------------------

# ADD LEVELING AND ADDITIONAL CELL TYPE LABELS
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Adding additional celltype annotations and levels.'), level = 'INFO')
# This will be added based the newly added metadata column in from add_singler_anno
seu = add_metadata(
  seu.obj = seu,
  meta.file = new_annotation_infile,
  meta.prefix = annotation_label_prefix,
  join.cols = paste0(annotation_label_prefix, '_labels')
)
# ------------------------------------------------------------------------------

# ADD NEW METADATA WITH LEVELING
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Adding additional metadata.'), level = 'INFO')
seu = add_metadata(
  seu.obj = seu,
  meta.file = new_metadata_infile
)
# ------------------------------------------------------------------------------

# SAVING SEURAT OBJECT
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Saving annotated Seurat.'), level = 'INFO')
qsave(
  x = seu,
  file = seurat_outfile
)
log_msg(message = sprintf('Saved annotated Seurat.'), level = 'INFO')
# ------------------------------------------------------------------------------

# SAVING TABLE OF NEW METADATA FOR THE SAMPLE LEVEL
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Saving new sample-level metadata file.'), level = 'INFO')
metadata = make_sample_metadata_tbl(
  seu.obj = seu,
  sample.id = 'orig.ident'
)

write.table(
  metadata,
  file = paste0(tools::file_path_sans_ext(new_project_metadata_outfile), '.tsv'),
  sep = '\t', 
  quote = FALSE,
  row.names = FALSE
)
saveRDS(
  metadata,
  file = new_project_metadata_outfile
)
# ------------------------------------------------------------------------------
################################################################################
