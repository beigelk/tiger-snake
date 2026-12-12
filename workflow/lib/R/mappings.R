###############################################################################
# File:     mappings.R
# Purpose:  Add columns to a table from a mapping spec (JSON, YAML or a list)
#
# Description:
#   apply_json_mappings() from the old celltype_releveling.R and
#   get_new_metadata.R (two copies of the same function), unchanged in what
#   it does. A spec is a named list; each entry makes or relevels a column:
#
#     celltype_level_1:            # new column
#       source_column: celltype    # or source_columns: [a, b] (keys "a,b")
#       rules: {"Naive CD4 T cells": "CD4 T cells", ...}
#       levels: [CD4 T cells, CD8 T cells, ...]       # optional factor order
#       source_levels: [...]                          # optional, relevels the source
#     celltype:                    # an entry without rules only sets levels
#       original_column: labels    # (relevel spec: where the labels come from)
#       levels: [...]
#
#   Unmapped values stop the job (strict = TRUE), as before, and the message
#   lists them. Missing values are looked up as "NA".
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "mappings.R"))
###############################################################################

#' Read a mapping spec from a JSON or YAML file, or pass a list through
#'
#' @param spec Character path (.json, .yaml, .yml) or a named list (from the config).
#'
#' @return Named list.
read_mapping_spec <- function(spec) {
  if (is.null(spec) || length(spec) == 0) return(list())
  if (is.list(spec)) return(spec)
  if (grepl("\\.ya?ml$", spec, ignore.case = TRUE)) return(yaml::read_yaml(spec))
  jsonlite::fromJSON(spec, simplifyVector = TRUE)
}


#' Add or relevel columns of a data frame from a mapping spec
#'
#' @param meta.df Data frame.
#' @param spec Named list (see the file header).
#' @param strict Logical. Stop when a value has no rule. Default TRUE.
#'
#' @return `meta.df` with the new columns (factors where `levels` is given).
apply_mappings <- function(meta.df, spec, strict = TRUE) {
  for (new.col in names(spec)) {
    s <- spec[[new.col]]
    cols <- if (!is.null(s$source_columns)) s$source_columns else s$source_column

    if (is.null(s$rules)) {
      # Levels only (e.g. the original label column)
      if (!is.null(s$levels) && new.col %in% colnames(meta.df)) {
        meta.df[[new.col]] <- factor(meta.df[[new.col]], levels = unlist(s$levels))
      }
      next
    }
    if (is.null(cols)) stop("No source_column(s) defined for: ", new.col)
    missing.cols <- setdiff(cols, colnames(meta.df))
    if (length(missing.cols) > 0) stop("Column(s) not in the table for ", new.col, ": ", paste(missing.cols, collapse = ", "))

    keys <- if (length(cols) == 1) {
      k <- as.character(meta.df[[cols]])
      k[is.na(k)] <- "NA"
      k
    } else {
      apply(meta.df[, cols, drop = FALSE], 1, function(x) paste(ifelse(is.na(x), "NA", as.character(x)), collapse = ","))
    }
    rules <- unlist(s$rules)
    meta.df[[new.col]] <- unname(rules[keys])

    if (strict && any(is.na(meta.df[[new.col]]))) {
      stop("Unmapped values in ", new.col, ": ", paste(unique(keys[is.na(meta.df[[new.col]])]), collapse = "; "))
    }
    if (!is.null(s$levels)) meta.df[[new.col]] <- factor(meta.df[[new.col]], levels = unlist(s$levels))
    if (!is.null(s$source_levels) && length(cols) == 1) {
      meta.df[[cols]] <- factor(meta.df[[cols]], levels = unlist(s$source_levels))
    }
  }
  meta.df
}


#' Source columns a spec reads (entries with rules)
#'
#' @param spec Named list.
#'
#' @return Character vector.
mapping_source_columns <- function(spec) {
  unique(unlist(lapply(spec, function(s) if (!is.null(s$rules)) c(s$source_columns, s$source_column))))
}
