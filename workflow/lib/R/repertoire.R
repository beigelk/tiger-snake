###############################################################################
# File:     repertoire.R
# Purpose:  TCR repertoire helpers: TCR cell selection, clone-size counts and
#           bars, CDR3 clean-up for Trex, the Trex epitope database, epitope
#           count tables, clonalOverlap plots and shared-sequence matrices
#
# Description:
#   From tcr_plots.R, trex_analysis.R, annotate_epitopes.R,
#   get_epitope_tables.R, get_clonotype_overlap.R, get_epitope_overlap.R and
#   the epitope part of more_figures.R. The hard-coded Full_Condition,
#   Full_ID and cloneSize columns are arguments now.
#
# Usage (after snake_init()):
#   source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "repertoire.R"))
###############################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
})


#' Cells with a clonotype, after optional metadata filters
#'
#' @param seu Seurat object (annotated, with combineExpression columns).
#' @param clone_col Column that is NA for cells without a clonotype (CTaa).
#' @param filters List of {col, criteria, invert} rules, applied in order
#'   with filter_meta() from subset.R (NA in criteria matches missing values).
#' @return The subset object.
tcr_cells <- function(seu, clone_col = "CTaa", filters = list()) {
  if (!clone_col %in% colnames(seu@meta.data)) {
    stop(sprintf("Column %s not found: the annotated object has no TCR data", clone_col))
  }
  keep <- !is.na(seu@meta.data[[clone_col]])
  for (f in filters) {
    crit <- unlist(lapply(f$criteria, function(x) if (is.null(x) || identical(x, "NA")) NA else x))
    vals <- filter_meta(seu@meta.data, f$col, crit, isTRUE(f$invert))
    v <- as.character(seu@meta.data[[f$col]])
    keep <- keep & (v %in% vals | (is.na(v) & any(is.na(vals))))
  }
  log_message(sprintf("%d of %d cells have a clonotype and pass the filters", sum(keep), ncol(seu)), "INFO")
  if (!any(keep)) stop("No TCR cells left")
  subset(seu, cells = colnames(seu)[keep])
}


#' Make a metadata column a factor with the given (or present) levels
#'
#' @param seu Seurat object.
#' @param col Column.
#' @param levels NULL (keep factor levels, else sort) or a vector of levels.
#' @return The object.
set_levels <- function(seu, col, levels = NULL) {
  if (!col %in% colnames(seu@meta.data)) stop(sprintf("Column %s not found in the metadata", col))
  v <- seu@meta.data[[col]]
  lv <- if (!is.null(levels)) unlist(levels) else if (is.factor(v)) levels(v) else sort(unique(as.character(v)))
  lv <- lv[lv %in% as.character(v)]
  seu@meta.data[[col]] <- factor(as.character(v), levels = lv)
  seu
}


#' Cells per clone-size bin within each group
#'
#' @param meta Cell metadata.
#' @param group_col Column to group by (condition or sample).
#' @param size_col Clone-size column (cloneSize).
#' @return Long table: group, clone_size, count, proportion (within group).
clone_size_counts <- function(meta, group_col, size_col = "cloneSize") {
  g <- meta[[group_col]]
  s <- meta[[size_col]]
  if (!is.factor(s)) s <- factor(s)
  s <- droplevels(s)
  tibble(group = g, clone_size = s) %>%
    filter(!is.na(clone_size)) %>%
    count(group, clone_size, name = "count", .drop = FALSE) %>%
    group_by(group) %>%
    mutate(proportion = if (sum(count) > 0) count / sum(count) else 0) %>%
    ungroup()
}


#' Stacked bars of clone-size bins per group (the old tcr_plots.R style)
#'
#' @param tbl Output of clone_size_counts().
#' @param value "count" or "proportion".
#' @param xlab,title Labels.
#' @return A ggplot.
clone_size_barplot <- function(tbl, value = c("count", "proportion"), xlab = "Condition", title = NULL) {
  value <- match.arg(value)
  pal <- rev(hcl.colors(n = max(1, nlevels(tbl$clone_size)), palette = "inferno"))
  ggplot(tbl, aes(x = group, y = .data[[value]], fill = clone_size)) +
    geom_bar(stat = "identity", color = "black", linewidth = 0.1, width = 0.8) +
    scale_fill_manual(values = pal, drop = FALSE) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(title = title, x = xlab, y = if (value == "count") "Count" else "Relative abundance",
         fill = "Clone size") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"))
}


#' Keep the first sequence of each chain in combined CTaa strings
#'
#' combineExpression writes "TRA_TRB", with "a;b" when a cell has two
#' chains of one type. Trex only takes one sequence per chain (trex_analysis.R).
#'
#' @param x Character vector of CTaa values.
#' @return Character vector.
normalize_ctaa <- function(x) {
  vapply(strsplit(as.character(x), "_", fixed = TRUE), function(p) {
    if (length(p) == 0 || all(is.na(p))) return(NA_character_)
    paste(sub(";.*$", "", p), collapse = "_")
  }, character(1))
}


#' The Trex epitope database, optionally without multi-species entries
#'
#' Trex's annotateDB() looks up `Trex.database` by name. The global
#' environment comes before the package's data on that lookup, so the
#' filtered copy is assigned there (as annotate_epitopes.R did).
#'
#' @param chain Chain whose table is filtered ("TRB").
#' @param single_species_only Drop entries whose Epitope.species lists
#'   several species ("a;b").
#' @return The number of database rows kept for `chain`, invisibly.
use_trex_database <- function(chain = "TRB", single_species_only = TRUE) {
  db <- get("Trex.database", envir = asNamespace("Trex"))
  if (!chain %in% names(db)) stop(sprintf("Trex.database has no %s table", chain))
  n0 <- nrow(db[[chain]])
  if (isTRUE(single_species_only)) {
    db[[chain]] <- db[[chain]] %>% filter(!str_detect(Epitope.species, ";"))
  }
  assign("Trex.database", db, envir = .GlobalEnv)
  log_message(sprintf("Trex.database %s: %d of %d entries kept", chain, nrow(db[[chain]]), n0), "INFO")
  invisible(nrow(db[[chain]]))
}


#' Cells per value of one column, by the values of another (wide table)
#'
#' @param meta Cell metadata.
#' @param row_col Rows (e.g. TRB_Epitope.species).
#' @param col_col Columns (condition, cloneSize or sample).
#' @param row_name Name of the first column.
#' @return Data frame: one row per row_col value, one column per col_col value.
count_table <- function(meta, row_col, col_col, row_name = row_col) {
  m <- meta[!is.na(meta[[row_col]]), , drop = FALSE]
  if (nrow(m) == 0) return(setNames(data.frame(character(0)), row_name))
  cc <- m[[col_col]]
  if (is.factor(cc)) cc <- droplevels(cc)
  table(m[[row_col]], cc) %>%
    as.data.frame.matrix() %>%
    rownames_to_column(row_name)
}


#' File-name-safe text
#'
#' @param x Character.
#' @return x with spaces, slashes and brackets replaced; clone-size bins
#'   lose their range ("Large (20 < X <= 100)" -> "Large").
safe_name <- function(x) {
  x <- sub(" \\(.*$", "", as.character(x))
  gsub("[^A-Za-z0-9._+-]+", "_", x)
}


#' clonalOverlap heat map, plus its table
#'
#' @param seu Seurat object (one condition).
#' @param clone_call strict, gene, nt or aa.
#' @param method overlap, morisita, jaccard, cosine or raw.
#' @param chain TRA, TRB or both.
#' @param group_by Column whose values are compared (samples).
#' @return list(plot, table). The old scripts always passed method = "raw";
#'   the method is used now.
overlap_plot <- function(seu, clone_call, method, chain, group_by) {
  p <- scRepertoire::clonalOverlap(seu, cloneCall = clone_call, method = method,
                                   chain = chain, group.by = group_by) +
    scale_x_discrete(position = "top") +
    theme(axis.text.x = element_text(angle = 90)) +
    labs(title = sprintf("%s overlap (%s, %s)", method, clone_call, chain))
  tbl <- scRepertoire::clonalOverlap(seu, cloneCall = clone_call, method = method,
                                     chain = chain, group.by = group_by, exportTable = TRUE)
  list(plot = p, table = as.data.frame(tbl) %>% rownames_to_column("sample"))
}


#' Number of distinct values shared between each pair of samples
#'
#' @param meta Cell metadata.
#' @param sample_col Sample column.
#' @param value_col Values to compare (TRB_Epitope.sequence, CTaa, ...).
#' @return Square data frame (first column "sample"); the diagonal holds the
#'   number of distinct values per sample.
shared_value_matrix <- function(meta, sample_col, value_col) {
  pres <- meta %>%
    filter(!is.na(.data[[value_col]])) %>%
    distinct(sample = as.character(.data[[sample_col]]), value = .data[[value_col]]) %>%
    mutate(present = 1L) %>%
    pivot_wider(names_from = sample, values_from = present, values_fill = 0L)
  if (nrow(pres) == 0) return(data.frame(sample = character(0)))
  mat <- as.matrix(pres[, -1, drop = FALSE])
  shared <- t(mat) %*% mat
  as.data.frame(shared) %>% rownames_to_column("sample")
}


#' Fraction of epitope-annotated cells per species in each group
#'
#' @param meta Cell metadata (epitope-annotated cells).
#' @param group_cols Columns that define the groups (pasted with "__").
#' @param species_col Species column.
#' @param species NULL (all) or species to keep (after the fractions are computed).
#' @return Long table: group, species, n, fraction.
epitope_fractions <- function(meta, group_cols, species_col = "TRB_Epitope.species", species = NULL) {
  m <- meta[!is.na(meta[[species_col]]), , drop = FALSE]
  m$group <- do.call(paste, c(lapply(group_cols, function(c) safe_name(m[[c]])), sep = "__"))
  out <- m %>%
    count(group, species = .data[[species_col]], name = "n") %>%
    group_by(group) %>% mutate(fraction = n / sum(n)) %>% ungroup()
  keep <- unlist(species)
  if (length(keep)) out <- out %>% filter(.data$species %in% keep)
  out
}


#' Stacked bars of epitope species fractions per group
#'
#' @param fr Output of epitope_fractions().
#' @param title Title.
#' @return A ggplot.
epitope_fraction_barplot <- function(fr, title = NULL) {
  ggplot(fr, aes(x = group, y = fraction, fill = species)) +
    geom_bar(stat = "identity", color = "black", linewidth = 0.1) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = "Fraction of annotated cells", fill = "Epitope species", title = title) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.line = element_line(color = "black"))
}


#' PCA of the epitope species fractions of each group (more_figures.R)
#'
#' @param fr Output of epitope_fractions() with groups "<condition>__<clone size>".
#' @return list(plot, scores) or NULL when fewer than 3 groups or 2 varying species.
epitope_pca <- function(fr) {
  wide <- fr %>% select(group, species, fraction) %>%
    pivot_wider(names_from = species, values_from = fraction, values_fill = 0)
  mat <- as.matrix(wide[, -1, drop = FALSE])
  mat <- mat[, apply(mat, 2, sd) > 0, drop = FALSE]
  if (nrow(mat) < 3 || ncol(mat) < 2) {
    log_message("Too few groups or species for the epitope PCA; skipped", "WARN")
    return(NULL)
  }
  pca <- prcomp(mat, scale. = TRUE)
  ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  sc <- as.data.frame(pca$x[, 1:2]) %>%
    mutate(group = wide$group) %>%
    separate(group, into = c("condition", "clone_size"), sep = "__", fill = "right", remove = FALSE)
  p <- ggplot(sc, aes(PC1, PC2, color = clone_size, shape = condition, label = group)) +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(size = 2.5, show.legend = FALSE) +
    labs(x = sprintf("PC1 (%s%%)", ve[1]), y = sprintf("PC2 (%s%%)", ve[2]),
         title = "PCA of epitope species fractions") +
    theme_minimal()
  list(plot = p, scores = sc)
}
