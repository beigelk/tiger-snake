###############################################################################
# Rule:     derive_metadata
# Purpose:  Make new sample-level columns from the sample table
#
# Description:
#   From get_new_metadata.R (dev-kb; build_new_metadata.R in the working
#   copy). Applies the annotate.metadata_to_add spec (the old
#   metadata_to_add.json, a JSON/YAML file or the mapping itself) to the
#   distinct values of its source columns in the sample table, e.g.
#   Full_Condition -> Group with a level order. annotate_object joins the
#   result to the cells on those source columns. With no spec, the table is
#   empty and nothing is added.
#
# Methods:
#   New sample-level columns were derived from the sample table using the
#   rules in the settings and added to every cell of the sample.
#
# Inputs:   snakemake@input$sample_table (results/setup/samplesheet/sample_metadata.tsv)
# Params:   spec
# Outputs:  table (TSV), rds (with factor levels)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(tidyverse)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "mappings.R"))

spec <- read_mapping_spec(smk@params$spec)
meta <- read_tsv(smk@input$sample_table, show_col_types = FALSE, col_types = cols(.default = col_character()))

src <- mapping_source_columns(spec)
if (length(src) == 0) {
  log_message("No annotate.metadata_to_add spec; nothing to add", "INFO")
  new_meta <- data.frame()
} else {
  missing.cols <- setdiff(src, colnames(meta))
  if (length(missing.cols) > 0) stop("Source columns not in the sample table: ", paste(missing.cols, collapse = ", "))
  new_meta <- meta %>%
    select(all_of(src)) %>%
    mutate(across(everything(), trimws)) %>%
    distinct() %>%
    as.data.frame() %>%
    apply_mappings(spec)
  log_message(sprintf("Added %s from %s", paste(setdiff(colnames(new_meta), src), collapse = ", "), paste(src, collapse = ", ")), "INFO")
}

write.table(new_meta, smk@output$table, sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(new_meta, smk@output$rds)
log_message("Done", "DONE")
