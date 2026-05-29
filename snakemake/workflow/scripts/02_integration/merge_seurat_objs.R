#!/usr/bin/env Rscript

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
# ------------------------------------------------------------------------------

# Arg parsing
# ------------------------------------------------------------------------------
args = commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript merge_seurat_objs.R <seurat_outfile> <sample1> [sample2] ...")
}

seurat_infile_list = args[1:(length(args) - 1)]
seurat_outfile = args[length(args)]

log_msg(sprintf("Seurat outfile: %s", seurat_outfile))
log_msg(sprintf("Received %d samples", length(seurat_infile_list)))
log_msg(sprintf(paste0(seurat_infile_list, collpase = '\n')))
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  # Utility
  "tidyverse",
  "qs",
  "future",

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

# Set future globals maxSize
# ------------------------------------------------------------------------------
options(future.globals.maxSize = 200000 * 1024^2)
# ------------------------------------------------------------------------------

# FUNCTIONS
################################################################################
get_seuobj_name = function(
  seurat.obj
) {
  sample = seurat.obj@project.name
  return(sample)
}
################################################################################

# MAIN
################################################################################
# Make a list of the objects
# ----------------------------------------------------------------------------
log_msg(
  message = paste0('Loading Seurat objects'),
  level = 'INFO'
)

seurat_objs = vector("list", length(seurat_infile_list))
seurat_objs_names = vector("list", length(seurat_infile_list))
for (i in seq_along(seurat_infile_list)) {
  seurat_objs[[i]] = qread(seurat_infile_list[[i]])
  seurat_objs_names[[i]] = seurat_objs[[i]]@project.name
  log_msg(sprintf("[%d/%d] Loadied %s", i, length(seurat_infile_list), seurat_infile_list[i]))
}
names(seurat_objs) = seurat_objs_names %>% unlist()

for (obj in seurat_objs) {
  log_msg(
    message = sprintf('Seurat object %s has %s cells and %s features', obj@project.name, dim(obj)[2], dim(obj)[1]),
    level = 'INFO'
  )
}

log_msg(
  message = sprintf('Number of individual Seurat objects: %s', length(seurat_objs)),
  level = 'INFO'
)
# ----------------------------------------------------------------------------

# Merge the list of Seurat objects into a merged Seurat object
# ----------------------------------------------------------------------------
log_msg(message = 'Merging Seurat objects.', level = 'INFO')
merged.seurat = merge(
  x = seurat_objs[[1]],
  y = seurat_objs[2:length(seurat_objs)],
  add.cell.ids = names(seurat_objs)
)
log_msg(message = 'Seurat objects merged successfully.', level = 'INFO')

log_msg(message = 'Saving merged Seurat object.', level = 'INFO')
qsave(
  merged.seurat,
  file = seurat_outfile
)
log_msg(message = 'Merged Seurat object saved successfully.', level = 'INFO')
# ----------------------------------------------------------------------------
################################################################################