###############################################################################
# Rule:     tcr_clones
# Purpose:  Combine every sample's TCR contigs into scRepertoire clonotypes
#
# Description:
#   The TCR half of add_tcr.R (dev-kb); the other half (combineExpression)
#   is in annotate_object. Reads each sample's
#   filtered_contig_annotations.csv and runs combineTCR with the samples
#   named by Sample_ID, so the cell names ("{Sample_ID}_{barcode}") match
#   the merged object. removeNA, removeMulti and filterMulti come from
#   annotate.tcr (all FALSE, as before). Samples without a contig file were
#   left out when the pipeline started and are listed in sample_status.tsv.
#
# Methods:
#   TCR contig annotations from Cell Ranger VDJ were combined across samples
#   with scRepertoire (combineTCR), and clonotypes were called with the clone
#   definition in the settings. Clone-size groups were assigned from the
#   clonotype frequency using the bins in the settings.
#
# Inputs:   snakemake@input$contigs (one CSV per sample)
# Params:   samples (Sample_IDs in the same order), remove_na, remove_multi, filter_multi
# Outputs:  combined (qs2 list of data frames, one per sample), summary (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(scRepertoire)
  library(qs2)
})

p <- smk@params
files <- unlist(smk@input$contigs)
contigs <- lapply(files, read.csv)
names(contigs) <- unlist(p$samples)
for (s in names(contigs)) log_message(sprintf("%s: %d contigs", s, nrow(contigs[[s]])), "INFO")

combined <- combineTCR(
  contigs,
  samples = names(contigs),
  removeNA = isTRUE(p$remove_na),
  removeMulti = isTRUE(p$remove_multi),
  filterMulti = isTRUE(p$filter_multi)
)
qs2::qs_save(combined, smk@output$combined)

summary <- data.frame(sample = names(combined), cells = sapply(combined, nrow),
                      clonotypes = sapply(combined, function(x) length(unique(x$CTaa))))
write.table(summary, smk@output$summary, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("%d cells with TCR data in %d samples", sum(summary$cells), nrow(summary)), "DONE")
