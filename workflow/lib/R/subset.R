###############################################################################
# File:     subset.R
# Purpose:  Subset a Seurat object by metadata values or by an ID table
#
# Description:
#   subset_seurat(), filter_meta() and filter_table_ids() from the earlier
#   utils_seurat.R (dev-kb), used by prepare_analysis.R; same behaviour,
#   with snake-core logging instead of print(). One rule of an analysis'
#   subset_info is one call:
#     col, criteria          keep cells whose col is in criteria ("NA" = missing)
#     invert                 drop them instead
#     table, table_id,       take the IDs to keep from a CSV/TSV (rows whose col
#       seurat_id            matches criteria), matched to seurat_id in the object
#     leveling               new factor order of the column ("rev()" reverses it)
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "subset.R"))
###############################################################################

#' Read a CSV, TSV or TXT table with a header
#'
#' @param file Character path.
#' @return Data frame.
load_table <- function(file) {
  sep <- switch(tolower(tools::file_ext(file)), csv = ",", tsv = "\t", txt = "\t",
                stop("Unsupported table extension: ", file))
  read.table(file, sep = sep, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
}


#' Values of a column that match (or, with invert, do not match) the criteria
#'
#' @param meta Data frame.
#' @param col Character. Column.
#' @param criteria Vector of values; NA matches missing values.
#' @param invert Logical.
#' @return Character vector of the column's values to keep.
filter_meta <- function(meta, col, criteria, invert = FALSE) {
  if (!col %in% colnames(meta)) stop(sprintf("Column %s not found in the metadata", col))
  has_na <- any(is.na(criteria))
  non_na <- as.vector(criteria[!is.na(criteria)])
  v <- meta[[col]]
  keep <- if (invert) {
    (if (length(non_na) > 0) !(v %in% non_na) else TRUE) & (if (has_na) !is.na(v) else TRUE)
  } else {
    (if (length(non_na) > 0) v %in% non_na else FALSE) | (if (has_na) is.na(v) else FALSE)
  }
  unique(as.character(v[keep]))
}


#' IDs to keep from a table, limited to the IDs present in the object
#'
#' @param tbl Data frame.
#' @param subset.col,subset.criteria,invert As filter_meta(), applied to `tbl`.
#' @param table.id Column of `tbl` holding the IDs.
#' @param seu.obj Seurat object.
#' @param seurat.id Metadata column of the object holding the same IDs.
#' @return Character vector of IDs.
filter_table_ids <- function(tbl, subset.col, subset.criteria, table.id, seu.obj, seurat.id, invert = FALSE) {
  colnames(tbl) <- trimws(colnames(tbl))
  for (c in c(subset.col, table.id)) if (!c %in% colnames(tbl)) stop(sprintf("Column %s not found in the subset table", c))
  if (!seurat.id %in% colnames(seu.obj@meta.data)) stop(sprintf("Column %s not found in the object metadata", seurat.id))
  tbl <- tbl[!is.na(tbl[[table.id]]), , drop = FALSE]
  vals <- filter_meta(tbl, subset.col, subset.criteria, invert)
  ids <- as.character(tbl[[table.id]][as.character(tbl[[subset.col]]) %in% vals])
  intersect(ids, as.character(unique(seu.obj@meta.data[[seurat.id]])))
}


#' Subset a Seurat object by one rule and relevel the subset column
#'
#' @param seu.obj Seurat object.
#' @param subset.col,subset.criteria,invert See the file header.
#' @param subset.tbl.file,table.id,seurat.id Optional ID table (see header).
#' @param leveling NULL (keep the remaining levels), "rev()", or a vector of levels.
#' @return The subset object (unchanged, with a warning, when nothing matches).
subset_seurat <- function(seu.obj, subset.col, subset.criteria, invert = FALSE,
                          subset.tbl.file = NULL, table.id = NULL, seurat.id = NULL, leveling = NULL) {
  if (!is.null(subset.tbl.file) && !is.null(table.id)) {
    keep <- filter_table_ids(load_table(subset.tbl.file), subset.col, subset.criteria, table.id,
                             seu.obj, seurat.id, invert)
    col <- seurat.id
  } else {
    keep <- filter_meta(seu.obj@meta.data, subset.col, subset.criteria, invert)
    col <- subset.col
  }
  log_message(sprintf("Subset on %s = %s%s", subset.col, paste(subset.criteria, collapse = ", "),
                      if (isTRUE(invert)) " (inverted)" else ""), "INFO")
  if (length(keep) == 0) {
    log_message("No identities match this rule; the object is unchanged", "WARN")
    return(seu.obj)
  }
  n0 <- ncol(seu.obj)
  vals <- as.character(seu.obj@meta.data[[col]])
  cells <- colnames(seu.obj)[vals %in% keep | (is.na(vals) & any(is.na(keep)))]
  seu.obj <- subset(seu.obj, cells = cells)

  v <- seu.obj@meta.data[[col]]
  present <- unique(as.character(v))
  if (!is.null(leveling) && !identical(leveling, FALSE)) {
    lv <- if (length(leveling) == 1 && leveling == "rev()") {
      rev(intersect(if (is.factor(v)) levels(v) else sort(present), present))
    } else {
      unlist(leveling)[unlist(leveling) %in% present]
    }
    seu.obj@meta.data[[col]] <- factor(as.character(v), levels = lv)
  } else if (is.factor(v)) {
    seu.obj@meta.data[[col]] <- droplevels(v)
  }
  log_message(sprintf("Kept %d of %d cells; %s now: %s", ncol(seu.obj), n0, col,
                      paste(sort(present, na.last = TRUE), collapse = ", ")), "INFO")
  seu.obj
}
