###############################################################################
# Rule:     relevel_celltypes
# Purpose:  Map every SingleR label to coarser cell-type levels, in order
#
# Description:
#   From celltype_releveling.R (dev-kb). Takes the unique SingleR labels and
#   applies the annotate.celltype_levels spec (the old
#   add_annotation_levels.json; a JSON/YAML file or the mapping itself in the
#   config): the entry with `original_column` names the label column and its
#   level order, every other entry maps a column to a new one
#   (celltype_level_1, ...). annotate_object joins the table to the cells
#   and prefixes its columns with annotate.singler.label_prefix.
#   With no spec, the table holds the labels only.
#
# Methods:
#   SingleR labels were mapped to the cell-type levels in the settings (for
#   example, CD4 and CD8 T cells to T cells), and each level was given a fixed
#   order for figures and tests.
#
# Inputs:   snakemake@input$labels (TSV from singler)
# Params:   spec
# Outputs:  table (TSV), rds (same table with factor levels)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "mappings.R"))

spec <- read_mapping_spec(smk@params$spec)
labels <- read_tsv(smk@input$labels, show_col_types = FALSE)

orig <- Filter(function(s) is.null(s$rules) && !is.null(s$original_column), spec)
label.col <- if (length(orig) > 0) names(orig)[1] else "celltype"
from.col <- if (length(orig) > 0) orig[[1]]$original_column else "labels"
if (!from.col %in% colnames(labels)) stop(sprintf("original_column '%s' is not a SingleR column (labels, pruned.labels)", from.col))

tbl <- tibble(!!label.col := sort(unique(labels[[from.col]])))
tbl <- apply_mappings(as.data.frame(tbl), spec)
log_message(sprintf("%d labels mapped to: %s", nrow(tbl), paste(colnames(tbl)[-1], collapse = ", ")), "INFO")

write.table(tbl, smk@output$table, sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(tbl, smk@output$rds)
log_message("Done", "DONE")
