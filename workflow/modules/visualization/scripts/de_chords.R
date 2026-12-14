###############################################################################
# Rule:     de_chords
# Purpose:  Chord diagrams linking each condition to its top DE genes, per
#           cell type and contrast
#
# Description:
#   RunChordDE() (workflow/lib/R/chord.R, from de_chord.R; supersedes
#   deg_chords.R and sketch.R) on a DE result whose comparisons are made
#   within conditions: clone-size DE, or single-cell DE with group_by. Every
#   condition and contrast in the results folder is drawn.
#
# Methods:
#   Chord diagrams linked each condition to its top differentially expressed
#   genes, per cell type and contrast.
#
# Inputs:   snakemake@input$results (DE results folder), combined (its table)
# Params:   chords (visualization.chords), de (analysis.de thresholds)
# Outputs:  figures (folder of diagrams and their tables)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")
source(file.path(lib, "chord.R"))
suppressPackageStartupMessages({
  library(circlize)
  library(tidyverse)
})

ch <- smk@params$chords
args <- list(input_prefix = smk@input$results, output_prefix = smk@output$figures,
             directions = unlist(ch$directions), which = ch$which, top_n = ch$top_n,
             padj_thresh = smk@params$de$filter_padj, log2fc_thresh = smk@params$de$filter_log2fc,
             write_xlsx = FALSE, height = ch$height, width = ch$width)
combined <- readr::read_tsv(smk@input$combined, show_col_types = FALSE)

if ("group_by_value" %in% colnames(combined)) {
  # single-cell DE split by group_by: one chord set per contrast, one sector per group value
  sets <- combined %>% distinct(group_by_value, comparison, group1, group2)
  for (pair in split(sets, paste(sets$group1, sets$group2, sep = "_v_"))) {
    comps <- setNames(pair$comparison, pair$group_by_value)
    do.call(RunChordDE, c(args, list(comparisons = comps, set_name = paste(pair$group1[1], pair$group2[1], sep = "_v_"))))
  }
} else {
  # clone-size DE: conditions and contrasts come from the results folder
  do.call(RunChordDE, args)
}
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
log_message("Done", "DONE")
