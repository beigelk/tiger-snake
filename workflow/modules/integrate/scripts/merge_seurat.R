###############################################################################
# Rule:     merge_seurat
# Purpose:  Merge every sample's processed Seurat object into one
#
# Description:
#   From scripts/integration/merge_seurat.R. Objects are named by their
#   project name (the Sample_ID) and merged; cell names become
#   "{Sample_ID}_{barcode}", which is how scRepertoire names cells too.
#   Fixed: the script read every file in the results folder instead of the
#   rule's inputs, so stale objects from excluded samples were merged too.
#
# Methods:
#   The processed Seurat objects of all samples were merged into one object,
#   keeping each sample's cell barcodes distinct.
#
# Inputs:   snakemake@input$seurat_objs  one qs2 per sample
# Outputs:  snakemake@output$seurat_obj  qs2
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
})


#' Read Seurat objects into a list named by each object's project name
#'
#' @param files Character vector of qs2 files.
#'
#' @return Named list of Seurat objects.
read_seurat_list <- function(files) {
  objs <- list()
  for (i in seq_along(files)) {
    seu <- qs2::qs_read(files[[i]])
    log_message(sprintf("[%d/%d] %s: %d cells, %d features", i, length(files), seu@project.name, ncol(seu), nrow(seu)), "INFO")
    objs[[seu@project.name]] <- seu
  }
  objs
}


#' Merge a list of Seurat objects, prefixing cell names with the list names
#'
#' @param objs Named list of Seurat objects.
#'
#' @return The merged Seurat object (the only object, renamed, when there is one).
merge_seurat_list <- function(objs) {
  if (length(objs) == 1) {
    log_message("Only one Seurat object; nothing to merge", "WARN")
    return(RenameCells(objs[[1]], add.cell.id = names(objs)[1]))
  }
  merge(x = objs[[1]], y = objs[2:length(objs)], add.cell.ids = names(objs))
}


merged <- merge_seurat_list(read_seurat_list(unlist(smk@input$seurat_objs)))
log_message(sprintf("Merged object: %d cells, %d features", ncol(merged), nrow(merged)), "INFO")
qs2::qs_save(object = merged, file = smk@output$seurat_obj)
log_message(sprintf("Saved %s", smk@output$seurat_obj), "DONE")
