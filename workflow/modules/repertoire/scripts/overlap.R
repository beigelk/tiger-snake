###############################################################################
# Rules:    clonotype_overlap, epitope_overlap
# Purpose:  Clonal overlap between the samples of each condition
#
# Description:
#   From get_clonotype_overlap.R (dev-kb) and get_epitope_overlap.R. For each
#   condition, scRepertoire clonalOverlap between samples for every clone
#   call x method in repertoire.overlap. Fixes: the old scripts passed
#   method = "raw" whatever the loop's method was (so all five files showed
#   raw counts), and get_epitope_overlap.R subset an undefined object `s`.
#   With epitopes_only (epitope_overlap) the cells are those with an epitope
#   call, and each condition also gets the number of distinct epitope
#   sequences each pair of samples shares (the code at the end of
#   get_epitope_overlap.R). A condition with fewer than 2 samples is skipped.
#
# Methods:
#   Clonal overlap between the samples of each condition was computed with
#   scRepertoire (clonalOverlap), using the clone definition and overlap
#   method in the settings.
#
# Inputs:   snakemake@input$seurat_obj (annotated or epitope_annotate object)
# Params:   cfg (repertoire config), figure_prefix, epitopes_only
# Outputs:  figures, tables (folders), index (TSV of what was written)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages({
  library(qs2)
  library(scRepertoire)
})
source(file.path(lib, "subset.R"))
source(file.path(lib, "repertoire.R"))

cfg <- smk@params$cfg
oc <- cfg$overlap
cond <- cfg$condition_col
samp <- cfg$sample_col
epi <- isTRUE(smk@params$epitopes_only)
chain <- if (cfg$chain == "both") "TRB" else cfg$chain

seu <- qs2::qs_read(smk@input$seurat_obj)
if (epi) {
  sp_col <- paste0(chain, "_Epitope.species")
  keep <- if (sp_col %in% colnames(seu@meta.data)) !is.na(seu@meta.data[[sp_col]]) else rep(FALSE, ncol(seu))
  log_message(sprintf("%d cells with an epitope call", sum(keep)), "INFO")
  seu <- if (any(keep)) subset(seu, cells = colnames(seu)[keep]) else NULL
} else {
  seu <- tcr_cells(seu, filters = cfg$cell_filter)
}

for (d in c(smk@output$figures, smk@output$tables)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
index <- list()
if (!is.null(seu)) {
  seu <- set_levels(seu, cond, cfg$condition_levels)
  for (g in levels(seu@meta.data[[cond]])) {
    sub <- subset(seu, cells = colnames(seu)[seu@meta.data[[cond]] %in% g])
    n_samp <- length(unique(sub@meta.data[[samp]]))
    if (n_samp < 2) {
      log_message(sprintf("%s: %d sample(s), no overlap", g, n_samp), "WARN")
      next
    }
    tag <- sprintf("%s__%s", smk@params$figure_prefix, safe_name(g))
    for (cc in unlist(oc$clone_calls)) {
      for (m in unlist(oc$methods)) {
        sfx <- paste(cfg$chain, cc, m, sep = "__")
        res <- tryCatch(overlap_plot(sub, cc, m, cfg$chain, samp), error = function(e) {
          log_message(sprintf("%s %s: %s", g, sfx, conditionMessage(e)), "WARN"); NULL
        })
        if (is.null(res)) next
        plot_pdf_and_png(res$plot, file.path(smk@output$figures, sprintf("%s__clonalOverlap__%s", tag, sfx)),
                         h = oc$height, w = oc$width,
                         caption = sprintf("Clonal overlap between the samples of %s (scRepertoire clonalOverlap, method %s, clone call %s, chain %s)%s.",
                                           g, m, cc, cfg$chain, if (epi) ", epitope-annotated cells only" else ""))
        f <- file.path(smk@output$tables, sprintf("%s__clonalOverlap__%s.tsv", tag, sfx))
        write.table(res$table, f, sep = "\t", quote = FALSE, row.names = FALSE)
        record_table(f, sprintf("Clonal overlap values between the samples of %s (%s, %s, %s).", g, m, cc, cfg$chain))
        index[[length(index) + 1]] <- tibble(condition = g, chain = cfg$chain, clone_call = cc, method = m,
                                             table = basename(f))
      }
    }
    if (epi) {
      seq_col <- paste0(chain, "_Epitope.sequence")
      f <- file.path(smk@output$tables, sprintf("%s__shared_epitope_sequences.tsv", tag))
      write.table(shared_value_matrix(sub@meta.data, samp, seq_col), f, sep = "\t", quote = FALSE, row.names = FALSE)
      index[[length(index) + 1]] <- tibble(condition = g, chain = chain, clone_call = "epitope_sequence",
                                           method = "shared_count", table = basename(f))
    }
  }
}
idx <- if (length(index)) bind_rows(index) else tibble(condition = character(), chain = character(),
                                                       clone_call = character(), method = character(), table = character())
write.table(idx, smk@output$index, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("Wrote %d overlap tables", nrow(idx)), "DONE")
