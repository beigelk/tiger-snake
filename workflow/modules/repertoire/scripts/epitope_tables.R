###############################################################################
# Rule:     epitope_tables
# Purpose:  Cells per epitope species by condition, by clone size within each
#           condition, and by sample within each condition and clone size
#
# Description:
#   From get_epitope_tables.R (dev-kb). File names: <prefix>__number_of_cells
#   __<condition column>.tsv, <prefix>__number_of_cells__<condition>__
#   <clone size column>.tsv and <prefix>__number_of_cells_per_epitope__by_
#   <condition>__<clone size bin>.tsv (bin without its range, as before).
#   The index lists every table written.
#
# Methods:
#   The number of cells assigned to each epitope species was counted by
#   condition, by clone-size group within each condition, and by sample within
#   each condition and clone-size group.
#
# Inputs:   snakemake@input$seurat_obj (epitope_annotate object)
# Params:   cfg (repertoire config), file_prefix
# Outputs:  tables (folder), index (TSV: level, group, file, rows)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
suppressPackageStartupMessages(library(qs2))
source(file.path(lib, "repertoire.R"))

cfg <- smk@params$cfg
chain <- if (cfg$chain == "both") "TRB" else cfg$chain
sp_col <- paste0(chain, "_Epitope.species")
cond <- cfg$condition_col
size <- cfg$clone_size_col
meta <- qs2::qs_read(smk@input$seurat_obj)@meta.data
dir.create(smk@output$tables, recursive = TRUE, showWarnings = FALSE)
base <- file.path(smk@output$tables, smk@params$file_prefix)
index <- list()
save_tbl <- function(tbl, file, level, group) {
  write.table(tbl, file, sep = "\t", quote = FALSE, row.names = FALSE)
  index[[length(index) + 1]] <<- tibble(level = level, group = group, file = basename(file), rows = nrow(tbl))
}

save_tbl(count_table(meta, sp_col, cond, "Epitope.species"),
         sprintf("%s__number_of_cells__%s.tsv", base, safe_name(cond)), "condition", "all")

groups <- if (is.factor(meta[[cond]])) levels(droplevels(meta[[cond]])) else sort(unique(meta[[cond]]))
for (g in groups) {
  m <- meta[meta[[cond]] %in% g, , drop = FALSE]
  save_tbl(count_table(m, sp_col, size, "Epitope.species"),
           sprintf("%s__number_of_cells__%s__%s.tsv", base, safe_name(g), safe_name(size)), "condition_clone_size", g)
}

meta$.grp <- paste0(meta[[cond]], "__", meta[[size]])
for (g in sort(unique(meta$.grp[!is.na(meta[[size]])]))) {
  m <- meta[meta$.grp == g, , drop = FALSE]
  parts <- strsplit(g, "__", fixed = TRUE)[[1]]
  save_tbl(count_table(m, sp_col, cfg$sample_col, "Epitope.species"),
           sprintf("%s__number_of_cells_per_epitope__by_%s__%s.tsv", base, safe_name(parts[1]), safe_name(parts[2])),
           "condition_clone_size_sample", g)
}
write.table(bind_rows(index), smk@output$index, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("Wrote %d tables", length(index)), "DONE")
