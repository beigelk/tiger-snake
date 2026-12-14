###############################################################################
# Rule:     singler
# Purpose:  Label every cell with SingleR against one reference
#
# Description:
#   From run_singler.R (dev-kb). The integrated object's RNA counts are
#   log-normalised (as.SingleCellExperiment) and compared with the reference
#   in annotate.singler. The reference is either a celldex dataset name
#   (default MonacoImmuneData, as before; downloaded to the pipeline's cache
#   folder on first use) or a file: a SummarizedExperiment saved as .rds or
#   .qs2, or a CSV of genes (rows) by labels (columns) of log expression.
#   The labels come from the reference's `label_column` (label.fine).
#
# Methods:
#   Each cell was labelled with SingleR against the reference in the settings,
#   using the log-normalised expression of the integrated object.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   reference, label_column
# Outputs:  labels (qs2 DataFrame from SingleR), table (TSV: cell, labels,
#           pruned.labels, delta.next)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleR)
  library(SummarizedExperiment)
  library(qs2)
})


#' Load the SingleR reference and its labels
#'
#' @param reference Character. celldex function name or a file path.
#' @param label.column Character. colData column holding the labels.
#'
#' @return List with `ref` (matrix or SummarizedExperiment) and `labels`.
load_reference <- function(reference, label.column) {
  if (file.exists(reference)) {
    log_message(sprintf("Reference from file %s", reference), "INFO")
    if (grepl("\\.csv$", reference, ignore.case = TRUE)) {
      m <- as.matrix(read.csv(reference, row.names = 1, check.names = FALSE))
      return(list(ref = m, labels = colnames(m)))
    }
    se <- if (grepl("\\.qs2$", reference)) qs2::qs_read(reference) else readRDS(reference)
    return(list(ref = se, labels = colData(se)[[label.column]]))
  }
  log_message(sprintf("Reference celldex::%s()", reference), "INFO")
  se <- getExportedValue("celldex", reference)(ensembl = FALSE)
  list(ref = se, labels = colData(se)[[label.column]])
}


p <- smk@params
seu <- qs2::qs_read(smk@input$seurat_obj)
query <- as.SingleCellExperiment(JoinLayers(seu), assay = "RNA")
ref <- load_reference(p$reference, p$label_column)

log_message(sprintf("SingleR on %d cells", ncol(query)), "INFO")
pred <- SingleR(test = query, ref = ref$ref, labels = ref$labels, assay.type.test = "logcounts")
qs2::qs_save(pred, smk@output$labels)

tbl <- data.frame(cell = rownames(pred), labels = pred$labels, pruned.labels = pred$pruned.labels,
                  delta.next = pred$delta.next, check.names = FALSE)
write.table(tbl, smk@output$table, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("Labels: %s", paste(names(table(pred$labels)), table(pred$labels), sep = "=", collapse = ", ")), "DONE")
