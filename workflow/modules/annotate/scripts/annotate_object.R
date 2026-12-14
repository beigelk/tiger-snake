###############################################################################
# Rule:     annotate_object
# Purpose:  Add SingleR labels, cell-type levels, derived metadata and TCR
#           clonotypes to the integrated object
#
# Description:
#   From annotate_seurat.R and the second half of add_tcr.R (dev-kb).
#   1. SingleR labels as <prefix>_labels and <prefix>_pruned_labels.
#   2. The relevel_celltypes table joined on <prefix>_labels, its columns
#      prefixed (<prefix>_celltype, <prefix>_celltype_level_1, ...), with
#      their level order.
#   3. The derive_metadata table joined on its source columns.
#   4. When there is TCR data: scRepertoire combineExpression (cloneCall,
#      proportion and cloneSize bins from annotate.tcr; "gene", FALSE and
#      Single 1 / Small 5 / Medium 20 / Large 100 / Hyperexpanded 500 as
#      before), then `Clone_size`: cloneSize without the "(0 < X <= 1)" part,
#      in bin order (the recode the dev scripts did by hand).
#   Writes the cell metadata, a one-row-per-sample table of the columns that
#   do not vary within a sample, and UMAPs of the label columns.
#
# Methods:
#   SingleR labels, cell-type levels, derived sample metadata and TCR
#   clonotypes (scRepertoire combineExpression, with clone-size groups) were
#   added to the integrated object, and UMAPs were drawn for the main
#   annotation columns.
#
# Inputs:   seurat_obj, labels (qs2), celltype_levels (rds), derived (rds),
#           tcr (qs2; absent without TCR data)
# Params:   label_prefix, sample_column, tcr, umap_columns, figure_prefix
# Outputs:  seurat_obj (qs2), cell_metadata (TSV), sample_metadata (TSV),
#           figures (folder of UMAPs)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(qs2)
})


#' Add SingleR labels as <prefix>_labels and <prefix>_pruned_labels
#'
#' @param seu Seurat object.
#' @param pred SingleR DataFrame (rownames = cells).
#' @param prefix Character.
#'
#' @return Seurat object.
add_singler_labels <- function(seu, pred, prefix) {
  idx <- match(colnames(seu), rownames(pred))
  if (any(is.na(idx))) log_message(sprintf("%d cells have no SingleR label", sum(is.na(idx))), "WARN")
  seu[[paste0(prefix, "_labels")]] <- pred$labels[idx]
  seu[[paste0(prefix, "_pruned_labels")]] <- pred$pruned.labels[idx]
  seu
}


#' Join a table to the cells' metadata and add its new columns
#'
#' @param seu Seurat object.
#' @param tbl Data frame.
#' @param seu.cols Character. Metadata columns to join on.
#' @param tbl.cols Character. Table columns matched to `seu.cols`.
#' @param prefix Character or NULL. Prefix for the added columns.
#'
#' @return Seurat object.
join_table <- function(seu, tbl, seu.cols, tbl.cols, prefix = NULL) {
  if (nrow(tbl) == 0) return(seu)
  md <- seu@meta.data[, seu.cols, drop = FALSE] %>% mutate(across(everything(), as.character))
  key_seu <- do.call(paste, c(md, sep = "\r"))
  key_tbl <- do.call(paste, c(lapply(tbl[, tbl.cols, drop = FALSE], as.character), sep = "\r"))
  idx <- match(key_seu, key_tbl)
  for (col in setdiff(colnames(tbl), tbl.cols)) {
    name <- if (is.null(prefix)) col else paste0(prefix, "_", col)
    seu[[name]] <- tbl[[col]][idx]
    lv <- if (is.factor(tbl[[col]])) paste(levels(tbl[[col]]), collapse = ", ") else "no level order"
    log_message(sprintf("Added %s (%s)", name, lv), "INFO")
  }
  if (!is.null(prefix)) {
    for (col in tbl.cols) {
      name <- paste0(prefix, "_", col)
      if (!name %in% colnames(seu@meta.data) && is.factor(tbl[[col]])) seu[[name]] <- tbl[[col]][idx]
    }
  }
  seu
}


#' One row per sample: the metadata columns that do not vary within a sample
#'
#' @param seu Seurat object.
#' @param sample.col Character.
#'
#' @return Data frame.
sample_level_metadata <- function(seu, sample.col) {
  meta <- seu@meta.data
  keep <- sapply(meta, function(col) all(tapply(col, meta[[sample.col]], function(x) length(unique(x)) == 1)))
  meta[, keep, drop = FALSE] %>% remove_rownames() %>% distinct()
}


p <- smk@params
seu <- qs2::qs_read(smk@input$seurat_obj)
log_message(sprintf("Loaded %d cells", ncol(seu)), "INFO")

seu <- add_singler_labels(seu, qs2::qs_read(smk@input$labels), p$label_prefix)

levels_tbl <- readRDS(smk@input$celltype_levels)
seu <- join_table(seu, levels_tbl, paste0(p$label_prefix, "_labels"), colnames(levels_tbl)[1], prefix = p$label_prefix)

derived <- readRDS(smk@input$derived)
if (nrow(derived) > 0) {
  src <- intersect(colnames(derived), colnames(seu@meta.data))
  seu <- join_table(seu, derived, src, src)
}

tcr <- if (length(smk@input$tcr) > 0) qs2::qs_read(smk@input$tcr) else list()
if (length(tcr) > 0) {
  suppressPackageStartupMessages(library(scRepertoire))
  t <- p$tcr
  seu$sample_barcode <- colnames(seu)
  bins <- unlist(t$clone_size)
  seu <- combineExpression(tcr, seu, cloneCall = t$clone_call, group.by = "sample",
                           proportion = isTRUE(t$proportion), cloneSize = bins)
  short <- sub(" \\(.*\\)$", "", as.character(seu$cloneSize))
  seu$Clone_size <- factor(short, levels = intersect(names(bins), unique(short)))
  log_message(sprintf("Cells with a clonotype: %d of %d", sum(!is.na(seu$CTaa)), ncol(seu)), "INFO")
  print(table(seu$Clone_size, useNA = "ifany"))
} else {
  log_message("No TCR data", "INFO")
}

for (col in p$umap_columns) {
  if (!col %in% colnames(seu@meta.data)) {
    log_message(sprintf("UMAP column '%s' not in the metadata; skipped", col), "WARN")
    next
  }
  g <- DimPlot(seu, reduction = "umap", group.by = col, shuffle = TRUE,
                label = grepl("label|celltype|cluster", col, ignore.case = TRUE), repel = TRUE) +
    guides(color = guide_legend(override.aes = list(size = 4), ncol = 1))
  plot_pdf_and_png(g, file.path(smk@output$figures, paste0(p$figure_prefix, "__UMAP_", col)), h = 10, w = 14,
                   caption = sprintf("UMAP of the integrated object (Harmony), cells coloured by %s.", col))
}

write.table(rownames_to_column(seu@meta.data, "cell"), smk@output$cell_metadata, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sample_level_metadata(seu, p$sample_column), smk@output$sample_metadata, sep = "\t", quote = FALSE, row.names = FALSE)
qs2::qs_save(seu, smk@output$seurat_obj)
log_message(sprintf("Saved %s", smk@output$seurat_obj), "DONE")
