###############################################################################
# Rule:     subset_object
# Purpose:  Make one analysis object from the annotated object (or from the
#           analysis' ALL object for TCR and other types)
#
# Description:
#   From prepare_analysis.R (dev-kb). Applies the analysis' subset_info rules
#   in order (see workflow/lib/R/subset.R). "NA", "null" and "false" strings
#   in the config mean NA, NULL and FALSE, as before. No rules = the object
#   unchanged.
#
# Methods:
#   The analysis object was taken from the annotated object (or from the
#   analysis' ALL object), keeping the cells that match the subset rules in
#   the settings.
#
# Inputs:   snakemake@input$seurat_obj
# Params:   subset_info (list of rules)
# Outputs:  seurat_obj (qs2), cell_counts (TSV of cells per subset column value)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "subset.R"))

normalize_value <- function(x) {
  if (is.null(x)) return(NULL)
  if (length(x) == 1 && is.character(x)) {
    if (tolower(x) == "null") return(NULL)
    if (tolower(x) == "false") return(FALSE)
    if (tolower(x) == "na") return(NA)
  }
  if (is.list(x)) x <- unlist(lapply(x, function(v) if (identical(tolower(as.character(v)), "na")) NA else v))
  x
}

seu <- qs2::qs_read(smk@input$seurat_obj)
log_message(sprintf("Loaded %d cells", ncol(seu)), "INFO")

counts <- list()
for (rule in smk@params$subset_info) {
  r <- lapply(rule, normalize_value)
  if (is.null(r$col) || is.null(r$criteria)) {
    if (!is.null(r$col) || !is.null(r$criteria)) stop("A subset_info rule needs both col and criteria")
    next
  }
  seu <- subset_seurat(
    seu, subset.col = r$col, subset.criteria = r$criteria, invert = isTRUE(r$invert),
    subset.tbl.file = r$table, table.id = r$table_id, seurat.id = r$seurat_id, leveling = r$leveling
  )
  col <- if (!is.null(r$table)) r$seurat_id else r$col
  tab <- as.data.frame(table(seu@meta.data[[col]], useNA = "ifany"))
  counts[[length(counts) + 1]] <- data.frame(column = col, value = tab[[1]], cells = tab[[2]])
}

out <- if (length(counts)) do.call(rbind, counts) else data.frame(column = character(), value = character(), cells = integer())
write.table(out, smk@output$cell_counts, sep = "\t", quote = FALSE, row.names = FALSE)
qs2::qs_save(seu, smk@output$seurat_obj)
log_message(sprintf("Saved %d cells to %s", ncol(seu), smk@output$seurat_obj), "DONE")
