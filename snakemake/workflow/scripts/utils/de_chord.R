# =============================================================================
# Compile DE results across comparisons + chord diagrams
#
# Works on the folder structure written by RunPairwiseDE(),
# RunPairwisePseudobulkDE() and RunPairwiseCloneSizePseudobulkDE():
#   <input_prefix>/<comparison>/<cell_type>/<comparison>__<cell_type>__results_raw.tsv
#
# Requires your utilities file (log_message, write_table) plus: circlize,
# readr, dplyr (and openxlsx if write_xlsx = TRUE).
#
# Typical use: one comparison per condition (e.g. the same clone-size contrast
# in Control / Disease A / Disease B), then a chord diagram per cell type that
# links each condition to its top DEGs, link width = |log2FC|.
# =============================================================================

.chord_null <- function(x, y) if (is.null(x)) y else x


#' Compile top DE genes across several comparisons
#'
#' Reads the per-cell-type result tables of each comparison, keeps significant
#' genes (padj, |log2FC|, optional pct filter), takes the top `top_n` per
#' comparison and cell type, and stacks everything into one table.
#'
#' @param comparisons Character vector of comparison folder names. The vector
#'   names are the display labels used as chord sectors, e.g.
#'   `c(Control = "Control_Hyperexpanded_vs_Single", Disease = "Disease_Hyperexpanded_vs_Single")`.
#'   Unnamed entries use the comparison name as label. Order = sector order.
#' @param input_prefix Folder containing the comparison folders. Default
#'   `CFG$de_output_prefix`.
#' @param cell_types Optional character vector to restrict cell types.
#' @param which "raw" (default; thresholds below are applied here) or "filtered"
#'   (tables already filtered by the DE run).
#' @param direction "positive" (higher in group1), "negative" (higher in
#'   group2) or "both" (top genes by |log2FC|).
#' @param top_n Genes kept per comparison x cell type.
#' @param min_pct Optional. Keep genes with pct.1 or pct.2 above this value.
#'   Only applied when the tables have pct.1/pct.2 columns (single-cell DE);
#'   pseudobulk tables do not, and the filter is then ignored.
#'
#' @return A data.frame with the original result columns plus `group` (display
#'   label). The attribute "group_order" holds the label order.
#' @export
CompileDEResults <- function(
    comparisons,
    input_prefix = CFG$de_output_prefix,
    cell_types = NULL,
    which = c("raw", "filtered"),
    direction = c("positive", "negative", "both"),
    top_n = 20,
    padj_thresh = CFG$filter_padj,
    log2fc_thresh = CFG$filter_log2fc,
    min_pct = NULL,
    log2fc_col = CFG$log2fc_col,
    padj_col = CFG$padj_col,
    label_col = CFG$label_col,
    verbose = TRUE
) {

  which <- match.arg(which)
  direction <- match.arg(direction)

  if (!requireNamespace("readr", quietly = TRUE)) stop("The 'readr' package is required.")
  if (length(comparisons) < 1) stop("'comparisons' must contain at least one comparison.")

  labels <- names(comparisons)
  if (is.null(labels)) labels <- rep("", length(comparisons))
  labels[labels == ""] <- comparisons[labels == ""]
  comparisons <- as.character(comparisons)
  if (anyDuplicated(labels)) stop("Group labels (names of 'comparisons') must be unique.")

  res_list <- list()
  pct_warned <- FALSE

  for (i in seq_along(comparisons)) {

    comp <- comparisons[i]
    lab <- labels[i]
    comp_dir <- file.path(input_prefix, comp)

    if (!dir.exists(comp_dir)) {
      log_message(sprintf("Comparison folder not found, skipping: %s", comp_dir), level = "WARN")
      next
    }

    cts <- list.dirs(comp_dir, full.names = FALSE, recursive = FALSE)
    if (!is.null(cell_types)) cts <- intersect(cts, cell_types)

    for (ct in cts) {

      in_file <- file.path(comp_dir, ct, sprintf("%s__%s__results_%s.tsv", comp, ct, which))

      if (!file.exists(in_file)) {
        if (isTRUE(verbose)) log_message(sprintf("No %s results for %s / %s.", which, lab, ct), level = "WARN")
        next
      }

      df <- as.data.frame(readr::read_tsv(in_file, show_col_types = FALSE))

      for (col in c(log2fc_col, padj_col, label_col)) {
        if (!col %in% colnames(df)) stop(sprintf("Column '%s' not found in %s", col, in_file))
      }

      lfc <- df[[log2fc_col]]
      keep <- !is.na(df[[padj_col]]) & df[[padj_col]] < padj_thresh &
        !is.na(lfc) & abs(lfc) > log2fc_thresh

      if (!is.null(min_pct)) {
        if (all(c("pct.1", "pct.2") %in% colnames(df))) {
          keep <- keep & (df$pct.1 > min_pct | df$pct.2 > min_pct)
        } else if (!pct_warned) {
          log_message("min_pct ignored: results have no pct.1/pct.2 columns (pseudobulk).", level = "INFO")
          pct_warned <- TRUE
        }
      }

      if (direction == "positive") keep <- keep & lfc > 0
      if (direction == "negative") keep <- keep & lfc < 0

      df <- df[keep, , drop = FALSE]
      if (nrow(df) == 0) next

      ord <- switch(direction,
                    positive = order(df[[log2fc_col]], decreasing = TRUE),
                    negative = order(df[[log2fc_col]]),
                    both     = order(abs(df[[log2fc_col]]), decreasing = TRUE))
      df <- utils::head(df[ord, , drop = FALSE], top_n)

      df$cell_type <- ct
      df$group <- lab
      res_list[[paste(lab, ct, sep = "__")]] <- df
    }
  }

  res <- if (length(res_list) > 0) dplyr::bind_rows(res_list) else data.frame()
  rownames(res) <- NULL
  attr(res, "group_order") <- labels

  log_message(
    sprintf(
      "Compiled %d genes (%s, top %d per comparison x cell type) across %d comparisons and %d cell types.",
      nrow(res), direction, top_n, length(comparisons),
      if (nrow(res) > 0) length(unique(res$cell_type)) else 0L
    ),
    level = "INFO"
  )

  res
}


#' Internal helper: order genes by the conditions they were found in
#'
#' Rule (left to right along the top of the chord):
#'   1. genes whose FIRST condition (in level order) comes earliest, so genes
#'      found in the reference level come first, then those starting at level 2, ...
#'   2. within that, fewer conditions first:  reference only -> reference + level 2
#'      -> reference + level 2 + level 3 ...
#'   3. ties: patterns containing earlier levels first (ref + L2 before ref + L3),
#'      then by strongest |log2FC|.
#' So with three conditions (A, B, C) the order is  A | A+B | A+C | A+B+C | B | B+C | C.
#' @keywords internal
.order_chord_genes <- function(tbl, group_order) {

  genes <- unique(tbl$to)

  mat <- matrix(0, nrow = length(genes), ncol = length(group_order),
                dimnames = list(genes, group_order))
  mat[cbind(match(tbl$to, genes), match(tbl$from, group_order))] <- tbl$value

  pres <- mat > 0
  first <- apply(pres, 1, function(r) if (any(r)) which(r)[1] else length(group_order) + 1L)
  n_grp <- rowSums(pres)
  key <- as.numeric(pres %*% 2^(rev(seq_along(group_order)) - 1))   # earlier levels weigh more
  strength <- apply(mat, 1, max)

  ord <- order(first, n_grp, -key, -strength)

  data.frame(
    gene = genes[ord],
    pattern = vapply(ord, function(i) {
      if (any(pres[i, ])) paste(group_order[pres[i, ]], collapse = " + ") else "none"
    }, character(1)),
    n_groups = as.integer(n_grp[ord]),
    stringsAsFactors = FALSE
  )
}


#' Internal helper: link table (from, to, value, pattern) for one cell type
#'
#' Fills missing group x gene combinations with 0 so every gene appears in
#' every sector. Link width is |log2FC| (circlize needs non-negative values;
#' direction is already fixed by the compile step). Rows are returned with
#' genes in left-to-right order (see `.order_chord_genes()`); `pattern` lists
#' the conditions each gene was found in.
#' @keywords internal
.make_chord_table <- function(
    compiled, cell_type, group_order,
    log2fc_col = "avg_log2FC", label_col = "gene"
) {

  df <- compiled[compiled$cell_type == cell_type, , drop = FALSE]
  if (nrow(df) == 0) return(NULL)

  genes <- unique(as.character(df[[label_col]]))

  grid <- expand.grid(
    from = group_order, to = genes, stringsAsFactors = FALSE
  )

  idx <- match(
    paste(grid$from, grid$to, sep = "\t"),
    paste(df$group, df[[label_col]], sep = "\t")
  )

  grid$value <- ifelse(is.na(idx), 0, abs(df[[log2fc_col]][idx]))

  info <- .order_chord_genes(grid, group_order)
  grid$pattern <- info$pattern[match(grid$to, info$gene)]

  grid <- grid[order(match(grid$to, info$gene), match(grid$from, group_order)), , drop = FALSE]
  rownames(grid) <- NULL

  grid
}


#' Internal helper: reproducible random colours for gene sectors
#' @keywords internal
.random_gene_colors <- function(genes, seed = 1, palette = "Dynamic") {

  if (length(genes) == 0) return(character(0))

  # do not disturb the user's global RNG state
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  }

  set.seed(seed)
  cols <- grDevices::hcl.colors(length(genes), palette)
  stats::setNames(sample(cols), genes)
}


#' Internal helper: draw one chord diagram on the current device
#'
#' Layout: condition sectors sit along the BOTTOM, in level order left to
#' right (reference level on the left); gene sectors run along the top, left to
#' right in the order from `.order_chord_genes()`. Gene sectors get random
#' colours; links take the colour of their condition.
#' @keywords internal
.draw_chord <- function(
    tbl, group_order, group_colors,
    gene_colors = NULL, gene_seed = 1,
    plot_title = NULL, big_gap = 20, label_cex = 0.8, link_alpha = 0.6
) {

  circlize::circos.clear()
  on.exit(circlize::circos.clear(), add = TRUE)

  tbl <- tbl[, c("from", "to", "value")]

  totals <- as.numeric(tapply(tbl$value, factor(tbl$from, levels = group_order), sum))
  groups <- group_order[!is.na(totals) & totals > 0]
  if (length(groups) == 0) stop("No links to draw.")

  tbl <- tbl[tbl$from %in% groups, , drop = FALSE]
  genes <- unique(tbl$to)                       # already left-to-right

  # ---- colours -------------------------------------------------------------
  if (is.null(gene_colors)) {
    gene_colors <- .random_gene_colors(genes, gene_seed)
  } else {
    gene_colors <- c(gene_colors, .random_gene_colors(setdiff(genes, names(gene_colors)), gene_seed))
  }
  grid_col <- c(group_colors[groups], gene_colors[genes])
  link_col <- grDevices::adjustcolor(unname(group_colors[tbl$from]), alpha.f = link_alpha)

  # ---- layout: genes clockwise across the top, then conditions (reversed) so
  #      they read left -> right along the bottom --------------------------------
  ng <- length(genes)
  nc <- length(groups)
  sector_order <- c(genes, rev(groups))

  sg <- min(1, 0.5 * (360 - 2 * big_gap) / max(1, ng + nc - 2))   # small gap, shrunk if many genes
  V <- sum(tbl$value)
  k <- (360 - 2 * big_gap - (ng - 1) * sg - (nc - 1) * sg) / (2 * V)   # degrees per unit value

  gene_arc <- V * k + (ng - 1) * sg
  cond_arc <- V * k + (nc - 1) * sg

  # rotate so the middle of the condition arc is at 6 o'clock (270 degrees)
  start_deg <- (270 + gene_arc + big_gap + cond_arc / 2) %% 360
  circlize::circos.par(start.degree = start_deg)

  gap_after <- stats::setNames(rep(sg, length(sector_order)), sector_order)
  gap_after[genes[ng]] <- big_gap          # between last gene and last condition
  gap_after[groups[1]] <- big_gap          # between reference condition and first gene

  circlize::chordDiagram(
    tbl,
    order = sector_order,
    grid.col = grid_col,
    col = link_col,
    # gap.after = gap_after,
    annotationTrack = "grid",
    preAllocateTracks = list(track.height = max(graphics::strwidth(c(groups, genes)))),
    scale = FALSE
  )

  circlize::circos.track(
    track.index = 1,
    panel.fun = function(x, y) {
      circlize::circos.text(
        circlize::CELL_META$xcenter, circlize::CELL_META$ylim[1],
        circlize::CELL_META$sector.index,
        facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = label_cex
      )
    },
    bg.border = NA
  )

  if (!is.null(plot_title)) graphics::title(main = plot_title, cex.main = 1.1)

  invisible(NULL)
}


#' Internal helper: draw a chord diagram to PDF and PNG
#' @keywords internal
.save_chord <- function(draw_fn, filename, h, w, res = 600, log = TRUE) {

  tryCatch({

    pdf_file <- paste0(filename, ".pdf")
    local({
      grDevices::pdf(pdf_file, height = h, width = w)
      on.exit(grDevices::dev.off(), add = TRUE)
      draw_fn()
    })

    png_file <- paste0(filename, ".png")
    local({
      grDevices::png(png_file, height = h, width = w, res = res, units = "in")
      on.exit(grDevices::dev.off(), add = TRUE)
      draw_fn()
    })

    if (isTRUE(log)) {
      log_message(sprintf("Saved chord diagram to %s and %s", pdf_file, png_file), level = "INFO")
    }

  }, error = function(e) {

    circlize::circos.clear()
    log_message(sprintf("Could not write chord diagram: %s", filename), level = "ERROR")
    log_message(conditionMessage(e), level = "ERROR")
    stop(e)
  })
}


#' Plot (or re-plot) a chord diagram for one cell type from compiled results
#'
#' Sectors = conditions (bottom, in level order left to right, reference on the
#' left) and genes (top, ordered left to right by the conditions they were found
#' in: reference only -> reference + level 2 -> ... -> all). Link width = |log2FC|;
#' links take their condition's colour; gene sectors use a random palette.
#' Use this to tweak a single diagram (colours, gap, title) from a table
#' returned by `CompileDEResults()`.
#'
#' @param compiled Output of `CompileDEResults()`.
#' @param cell_type Cell type to plot.
#' @param group_order Sector order; default = the order used when compiling.
#' @param group_colors Named character vector with one colour per condition
#'   (names = condition labels), e.g. c(Control = "#979797", `Disease A` = "#093ec7").
#'   Default: grey / blue / pink for the first three conditions, then `hcl.colors()`.
#' @param gene_colors Optional named vector of colours for gene sectors. Default:
#'   a random (but reproducible) palette.
#' @param gene_seed Seed for the random gene palette. Change it for a different
#'   colour arrangement.
#' @param link_alpha Link transparency (0-1).
#' @param direction Only used for the default title.
#' @param save,filename Save to `<filename>.pdf/.png`. If `save = FALSE` the
#'   diagram is drawn on the current device.
#' @return Invisibly, the link table used for the plot.
#' @export
PlotChord <- function(
    compiled, cell_type,
    group_order = NULL, group_colors = NULL,
    direction = c("positive", "negative", "both"),
    log2fc_col = CFG$log2fc_col, label_col = CFG$label_col,
    gene_colors = NULL, gene_seed = 1, link_alpha = 0.6,
    plot_title = NULL, big_gap = 20, label_cex = 0.8,
    save = FALSE, filename = NULL,
    height = .chord_null(CFG$chord_height, 10),
    width  = .chord_null(CFG$chord_width, 10),
    res    = .chord_null(CFG$chord_res, 600)
) {

  if (!requireNamespace("circlize", quietly = TRUE)) stop("The 'circlize' package is required.")
  direction <- match.arg(direction)

  if (!is.data.frame(compiled) || nrow(compiled) == 0) stop("'compiled' must be a non-empty data frame.")
  if (!cell_type %in% compiled$cell_type) stop(sprintf("Cell type '%s' not found in `compiled`.", cell_type))

  if (save && (is.null(filename) || !nzchar(filename))) stop("Must supply `filename` when `save = TRUE`.")

  if (is.null(group_order)) group_order <- .chord_null(attr(compiled, "group_order"), unique(compiled$group))

  if (is.null(group_colors)) {
    base_cols <- c("#979797", "#093ec7", "#df4573")
    n <- length(group_order)
    cols <- if (n <= length(base_cols)) base_cols[seq_len(n)] else c(base_cols, grDevices::hcl.colors(n - length(base_cols), "Dark 3"))
    group_colors <- stats::setNames(cols, group_order)
  }

  if (!all(group_order %in% names(group_colors)))
    stop("'group_colors' must have a colour for every group: ", paste(group_order, collapse = ", "))

  tbl <- .make_chord_table(compiled, cell_type, group_order, log2fc_col, label_col)
  if (is.null(tbl)) stop(sprintf("No genes for cell type '%s'.", cell_type))

  if (is.null(plot_title)) {
    plot_title <- sprintf(
      "%s: top DEGs (%s)", cell_type,
      switch(direction, positive = "higher in group1", negative = "higher in group2", both = "both directions")
    )
  }

  draw_fn <- function() {
    .draw_chord(
      tbl, group_order, group_colors,
      gene_colors = gene_colors, gene_seed = gene_seed,
      plot_title = plot_title, big_gap = big_gap, label_cex = label_cex, link_alpha = link_alpha
    )
  }

  if (save) {
    .save_chord(draw_fn, filename, h = height, w = width, res = res)
  } else {
    draw_fn()
  }

  invisible(tbl)
}


#' Internal: compile DE results and draw chord diagrams for ONE set of comparisons
#'
#' For each direction and cell type: compiles the top DEGs per comparison,
#' writes the compiled table and the chord link table, and saves the chord
#' diagram as PDF + PNG.
#'
#' Output:
#'   <output_prefix>/<set_name>/<set_name>__compiled_<direction>.{tsv,xlsx}
#'   <output_prefix>/<set_name>/<set_name>__chord_summary.{tsv,xlsx}
#'   <output_prefix>/<set_name>/<cell_type>/<set_name>__<cell_type>__chord_table_<direction>.tsv
#'   <output_prefix>/<set_name>/<cell_type>/<set_name>__<cell_type>__chord_<direction>.{pdf,png}
#'
#' @param set_name Label for this set of comparisons, used in folder/file names,
#'   e.g. "Hyperexpanded_v_Single".
#' @param directions Any of "positive", "negative" (one set of plots each).
#' @return Invisibly, list(compiled = by direction, summary = data.frame).
#' @keywords internal
.run_chord_set <- function(
    comparisons,
    input_prefix = CFG$de_output_prefix,
    output_prefix = paste0(CFG$de_output_prefix, "_chord"),
    set_name = "chord",
    cell_types = NULL,
    directions = c("positive", "negative"),
    which = c("raw", "filtered"),
    top_n = 20,
    padj_thresh = CFG$filter_padj,
    log2fc_thresh = CFG$filter_log2fc,
    min_pct = NULL,
    log2fc_col = CFG$log2fc_col, padj_col = CFG$padj_col, label_col = CFG$label_col,
    group_colors = NULL, gene_seed = 1, link_alpha = 0.6, big_gap = 20, label_cex = 0.8,
    write_tsv = TRUE, write_xlsx = TRUE, make_plots = TRUE,
    height = .chord_null(CFG$chord_height, 10),
    width  = .chord_null(CFG$chord_width, 10),
    res    = .chord_null(CFG$chord_res, 600),
    verbose = TRUE
) {

  which <- match.arg(which)
  directions <- match.arg(directions, c("positive", "negative"), several.ok = TRUE)

  if (make_plots && !requireNamespace("circlize", quietly = TRUE)) stop("The 'circlize' package is required.")

  out_root <- file.path(output_prefix, set_name)
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

  log_message(sprintf("Chord output directory: %s", normalizePath(out_root, mustWork = FALSE)), level = "START")

  compiled_list <- list()
  summary_list <- list()
  n_plots <- 0
  n_skipped <- 0
  n_failed <- 0

  t0 <- Sys.time()

  for (dir_i in directions) {

    log_message("============================================================", level = "INFO")
    log_message(sprintf("Direction: %s", dir_i), level = "INFO")

    compiled <- CompileDEResults(
      comparisons = comparisons, input_prefix = input_prefix, cell_types = cell_types,
      which = which, direction = dir_i, top_n = top_n,
      padj_thresh = padj_thresh, log2fc_thresh = log2fc_thresh, min_pct = min_pct,
      log2fc_col = log2fc_col, padj_col = padj_col, label_col = label_col,
      verbose = verbose
    )

    if (nrow(compiled) == 0) {
      log_message(sprintf("No genes passed the filters for direction '%s'.", dir_i), level = "WARN")
      n_skipped <- n_skipped + 1
      next
    }

    group_order <- attr(compiled, "group_order")
    compiled_list[[dir_i]] <- compiled

    if (write_tsv || write_xlsx) {
      write_table(
        compiled, filename = file.path(out_root, paste0(set_name, "__compiled_", dir_i)),
        tsv = write_tsv, xlsx = write_xlsx, log = verbose
      )
    }

    for (ct in sort(unique(compiled$cell_type))) {

      ct_dir <- file.path(out_root, ct)
      dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)
      file_prefix <- paste(set_name, ct, sep = "__")

      tbl <- .make_chord_table(compiled, ct, group_order, log2fc_col, label_col)

      n_genes <- length(unique(tbl$to))
      per_group <- vapply(group_order, function(g) sum(tbl$from == g & tbl$value > 0), integer(1))

      summary_list[[length(summary_list) + 1]] <- data.frame(
        direction = dir_i, cell_type = ct, n_genes = n_genes,
        t(stats::setNames(per_group, paste0("n_", make.names(group_order)))),
        stringsAsFactors = FALSE
      )

      pat <- table(tbl$pattern[!duplicated(tbl$to)])

      log_message(
        sprintf("%s (%s): %d genes; per group: %s", ct, dir_i, n_genes,
                paste(sprintf("%s=%d", group_order, per_group), collapse = ", ")),
        level = "INFO"
      )
      log_message(
        sprintf("  genes by condition pattern: %s",
                paste(sprintf("[%s]=%d", names(pat), as.integer(pat)), collapse = "; ")),
        level = "INFO"
      )

      if (write_tsv) {
        write_table(
          tbl, filename = file.path(ct_dir, paste0(file_prefix, "__chord_table_", dir_i)),
          tsv = TRUE, xlsx = FALSE, log = FALSE
        )
      }

      if (make_plots) {

        log_message(sprintf("Building chord diagram: %s (%s)", ct, dir_i), level = "PLOT")

        ok <- tryCatch({
          PlotChord(
            compiled, cell_type = ct, group_order = group_order, group_colors = group_colors,
            direction = dir_i, log2fc_col = log2fc_col, label_col = label_col,
            gene_seed = gene_seed, link_alpha = link_alpha, big_gap = big_gap, label_cex = label_cex,
            save = TRUE, filename = file.path(ct_dir, paste0(file_prefix, "__chord_", dir_i)),
            height = height, width = width, res = res
          )
          TRUE
        }, error = function(e) {
          log_message(sprintf("Chord diagram failed for %s (%s): %s", ct, dir_i, conditionMessage(e)), level = "ERROR")
          FALSE
        })

        if (ok) n_plots <- n_plots + 1 else n_failed <- n_failed + 1
      }
    }
  }

  summary_df <- if (length(summary_list) > 0) dplyr::bind_rows(summary_list) else data.frame()

  if (nrow(summary_df) > 0 && (write_tsv || write_xlsx)) {
    write_table(
      summary_df, filename = file.path(out_root, paste0(set_name, "__chord_summary")),
      tsv = write_tsv, xlsx = write_xlsx, log = verbose
    )
  }

  elapsed <- round(difftime(Sys.time(), t0, units = "secs"), 1)

  log_message(
    sprintf(
      "Finished chord diagrams (%s): %d plots saved, %d directions with no genes, %d failed, in %s seconds.",
      set_name, n_plots, n_skipped, n_failed, elapsed
    ),
    level = "DONE"
  )

  invisible(list(compiled = compiled_list, summary = summary_df))
}


# =============================================================================
# Automatic discovery of comparisons + user-facing entry points
# =============================================================================

.chord_safe <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

# Folder holding the clone-size DE results (what RunChord() reads by default)
.chord_default_input <- function(cfg = CFG) {
  .chord_null(
    cfg$chord_input_prefix,
    .chord_null(cfg$cs_output_prefix, paste0(cfg$de_output_prefix, "_clonesize"))
  )
}


#' List the comparisons available in a DE results folder
#'
#' Scans the comparison folders written by the DE functions and reads the
#' `condition`, `group1` and `group2` columns of each (first row of the first
#' results table), so you never have to type folder names.
#'
#' @return data.frame: comparison, condition, group1 (higher level), group2 (reference).
#' @export
ListDEComparisons <- function(input_prefix = .chord_default_input()) {

  if (!requireNamespace("readr", quietly = TRUE)) stop("The 'readr' package is required.")
  if (!dir.exists(input_prefix)) stop(sprintf("Folder not found: %s", input_prefix))

  comps <- list.dirs(input_prefix, full.names = FALSE, recursive = FALSE)

  rows <- lapply(comps, function(comp) {

    files <- list.files(
      file.path(input_prefix, comp), pattern = "__results_raw\\.tsv$",
      recursive = TRUE, full.names = TRUE
    )
    if (length(files) == 0) return(NULL)

    df <- tryCatch(
      as.data.frame(readr::read_tsv(files[1], n_max = 1, show_col_types = FALSE)),
      error = function(e) NULL
    )
    if (is.null(df) || nrow(df) == 0) return(NULL)

    get1 <- function(col) if (col %in% colnames(df)) as.character(df[[col]][1]) else NA_character_

    data.frame(
      comparison = comp, condition = get1("condition"),
      group1 = get1("group1"), group2 = get1("group2"),
      stringsAsFactors = FALSE
    )
  })

  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0) {
    return(data.frame(comparison = character(), condition = character(),
                      group1 = character(), group2 = character()))
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


#' Internal: turn (condition, clone_levels) into sets of comparisons to plot
#'
#' One set per clone-size contrast; within a set, one comparison (= one chord
#' sector) per condition. Works from the results folder, so nothing needs to be
#' re-specified.
#' @keywords internal
.resolve_chord_sets <- function(input_prefix, condition = NULL, clone_levels = NULL) {

  tab <- ListDEComparisons(input_prefix)

  if (nrow(tab) == 0) {
    stop(sprintf(
      "No DE results found in '%s'. Run the DE first, or point `input_prefix` at the results folder.",
      input_prefix
    ))
  }

  if (all(is.na(tab$condition))) {
    stop("These results have no 'condition' column (not clone-size results). ",
         "Supply `comparisons` manually, e.g. c(Control = \"<comparison folder>\", ...).")
  }

  tab <- tab[!is.na(tab$condition), , drop = FALSE]

  if (!is.null(condition)) {
    condition <- as.character(condition)
    missing_cond <- setdiff(condition, tab$condition)
    if (length(missing_cond) > 0) {
      stop(sprintf("Condition(s) not found in the results: %s. Available: %s",
                   paste(missing_cond, collapse = ", "),
                   paste(sort(unique(tab$condition)), collapse = ", ")))
    }
    tab <- tab[tab$condition %in% condition, , drop = FALSE]
    tab <- tab[order(match(tab$condition, condition)), , drop = FALSE]
  } else {
    tab <- tab[order(tab$condition), , drop = FALSE]
  }

  if (!is.null(clone_levels)) {
    clone_levels <- as.character(clone_levels)
    if (length(clone_levels) < 2) stop("'clone_levels' needs at least two values.")
    pairs <- lapply(combn(clone_levels, 2, simplify = FALSE), function(p) c(lower = p[1], higher = p[2]))
  } else {
    u <- unique(tab[, c("group1", "group2")])
    pairs <- lapply(seq_len(nrow(u)), function(i) c(lower = u$group2[i], higher = u$group1[i]))
  }

  sets <- list()

  for (p in pairs) {

    sub <- tab[tab$group1 == p[["higher"]] & tab$group2 == p[["lower"]], , drop = FALSE]
    sub <- sub[!duplicated(sub$condition), , drop = FALSE]

    if (nrow(sub) == 0) {
      log_message(
        sprintf("No results found for contrast %s vs %s; skipping.", p[["higher"]], p[["lower"]]),
        level = "WARN"
      )
      next
    }

    sets[[length(sets) + 1]] <- list(
      set_name = sprintf("%s_v_%s", .chord_safe(p[["higher"]]), .chord_safe(p[["lower"]])),
      comparisons = stats::setNames(sub$comparison, sub$condition)
    )
  }

  if (length(sets) == 0) stop("None of the requested contrasts were found in the results folder.")

  sets
}


#' Compile DE results and draw chord diagrams -- comparisons found automatically
#'
#' Finds the comparisons that were already generated in `input_prefix` (from
#' the `condition`/`group1`/`group2` columns of the results), so you do not
#' re-enter them. Each condition becomes one sector; one set of diagrams is
#' made per clone-size contrast. All diagrams, link tables and compiled tables
#' are written to disk (see `.run_chord_set()` for the file layout):
#'   <output_prefix>/<Higher>_v_<Lower>/<cell_type>/...__chord_<direction>.pdf/png
#'
#' @param condition Optional. Conditions to include, in sector order, using the
#'   same labels you passed to the DE run (e.g. `c("Control", "Disease A")`).
#'   NULL = every condition found.
#' @param clone_levels Optional. Clone-size levels (reference first). One chord
#'   set per pair. NULL = every contrast found in the results.
#' @param comparisons Optional manual override: a named character vector
#'   (label = comparison folder). When given, automatic discovery is skipped
#'   (use this for results without a `condition` column, e.g. RunPairwiseDE()).
#' @param set_name Only used with `comparisons`; default "chord".
#' @return Invisibly, a list (one element per contrast set).
#' @export
RunChordDE <- function(
    condition = NULL,
    clone_levels = NULL,
    comparisons = NULL,
    input_prefix = .chord_default_input(),
    output_prefix = paste0(input_prefix, "_chord"),
    set_name = NULL,
    cell_types = NULL,
    directions = c("positive", "negative"),
    which = c("raw", "filtered"),
    top_n = 20,
    padj_thresh = CFG$filter_padj,
    log2fc_thresh = CFG$filter_log2fc,
    min_pct = NULL,
    log2fc_col = CFG$log2fc_col, padj_col = CFG$padj_col, label_col = CFG$label_col,
    group_colors = NULL, gene_seed = 1, link_alpha = 0.6, big_gap = 20, label_cex = 0.8,
    write_tsv = TRUE, write_xlsx = TRUE, make_plots = TRUE,
    height = .chord_null(CFG$chord_height, 10),
    width  = .chord_null(CFG$chord_width, 10),
    res    = .chord_null(CFG$chord_res, 600),
    verbose = TRUE
) {

  which <- match.arg(which)

  if (!is.null(comparisons)) {
    sets <- list(list(set_name = .chord_null(set_name, "chord"), comparisons = comparisons))
  } else {
    sets <- .resolve_chord_sets(input_prefix, condition, clone_levels)
  }

  log_message(sprintf("Found %d chord set(s) in %s.", length(sets), input_prefix), level = "START")

  results <- list()

  for (s in sets) {

    log_message("############################################################", level = "INFO")
    log_message(
      sprintf("Chord set '%s': %s", s$set_name,
              paste(sprintf("%s <- %s", names(s$comparisons), s$comparisons), collapse = " | ")),
      level = "INFO"
    )

    if (length(s$comparisons) < 2) {
      log_message("Only one condition in this set; the diagram will have a single sector group.", level = "WARN")
    }

    results[[s$set_name]] <- .run_chord_set(
      comparisons = s$comparisons, input_prefix = input_prefix, output_prefix = output_prefix,
      set_name = s$set_name, cell_types = cell_types, directions = directions, which = which,
      top_n = top_n, padj_thresh = padj_thresh, log2fc_thresh = log2fc_thresh, min_pct = min_pct,
      log2fc_col = log2fc_col, padj_col = padj_col, label_col = label_col,
      group_colors = group_colors, gene_seed = gene_seed, link_alpha = link_alpha, big_gap = big_gap, label_cex = label_cex,
      write_tsv = write_tsv, write_xlsx = write_xlsx, make_plots = make_plots,
      height = height, width = width, res = res, verbose = verbose
    )
  }

  invisible(results)
}


#' Run the chord diagram pipeline with no comparison setup
#'
#' Pass the object returned by `RunCloneSizePseudobulkDE()` and everything
#' (results folder, conditions, clone-size levels) is taken from it:
#'
#'   res <- RunCloneSizePseudobulkDE(condition = c("Control", "Disease A"),
#'                                   clone_col = "cloneSize",
#'                                   clone_levels = c("Single", "Hyperexpanded"))
#'   RunChord(res)
#'
#' With no arguments it reads the results folder from CFG (`CFG$cs_output_prefix`)
#' and plots every condition and contrast it finds. `condition` / `clone_levels`
#' narrow the selection; any other named argument is passed to `RunChordDE()`
#' and overrides CFG.
#'
#' Optional CFG fields (defaults in brackets): CFG$chord_input_prefix
#' [CFG$cs_output_prefix], CFG$chord_output_prefix [<input>_chord],
#' CFG$chord_directions [positive, negative], CFG$chord_top_n [20],
#' CFG$chord_which ["raw"], CFG$chord_min_pct [NULL], CFG$chord_colors [NULL],
#' CFG$chord_gene_seed [1], CFG$chord_link_alpha [0.6],
#' CFG$chord_height/width [10], CFG$chord_res [600].
#' @export
RunChord <- function(de_res = NULL, condition = NULL, clone_levels = NULL, cfg = CFG, ...) {

  if (!is.null(de_res)) {
    if (is.null(de_res$output_prefix)) stop("'de_res' has no output_prefix; pass the object returned by RunCloneSizePseudobulkDE().")
    input_prefix <- de_res$output_prefix
    if (is.null(condition))    condition    <- de_res$condition_levels
    if (is.null(clone_levels)) clone_levels <- de_res$clone_levels
  } else {
    input_prefix <- .chord_default_input(cfg)
    if (is.null(clone_levels)) clone_levels <- cfg$clone_levels
  }

  args <- list(
    condition     = condition,
    clone_levels  = clone_levels,
    input_prefix  = input_prefix,
    output_prefix = cfg$chord_output_prefix,
    directions    = cfg$chord_directions,
    which         = cfg$chord_which,
    top_n         = cfg$chord_top_n,
    padj_thresh   = cfg$filter_padj,
    log2fc_thresh = cfg$filter_log2fc,
    min_pct       = cfg$chord_min_pct,
    log2fc_col    = cfg$log2fc_col,
    padj_col      = cfg$padj_col,
    label_col     = cfg$label_col,
    group_colors  = cfg$chord_colors,
    gene_seed     = cfg$chord_gene_seed,
    link_alpha    = cfg$chord_link_alpha,
    height        = cfg$chord_height,
    width         = cfg$chord_width,
    res           = cfg$chord_res,
    verbose       = cfg$verbose
  )

  extra <- list(...)
  args[names(extra)] <- extra
  args <- args[!vapply(args, is.null, logical(1))]   # unset CFG fields fall back to defaults

  do.call(RunChordDE, args)
}


# -----------------------------------------------------------------------------
# Example
# -----------------------------------------------------------------------------
# res <- RunCloneSizePseudobulkDE(
#   condition    = c("Control", "Disease A", "Disease B"),
#   clone_col    = "cloneSize",
#   clone_levels = c("Single", "Hyperexpanded")
# )
#
# RunChord(res)                                   # nothing else to specify
# RunChord(res, condition = c("Control", "Disease A"))   # subset / reorder sectors
# RunChord(res, top_n = 15, directions = "positive")
#
# # Later session, from disk only:
# ListDEComparisons()                             # what is available
# RunChord(clone_levels = c("Single", "Hyperexpanded"))
#
# # One cell type, custom colours (compile + plot):
# comp <- CompileDEResults(
#   c(Control = "Control_Hyperexpanded_vs_Single", `Disease A` = "Disease_A_Hyperexpanded_vs_Single"),
#   input_prefix = CFG$cs_output_prefix, direction = "positive", top_n = 15
# )
# PlotChord(comp, "CD8 T", direction = "positive")