###############################################################################
# Rule:     custom_script
# Purpose:  Run one of your own R scripts on a pipeline object
#
# Description:
#   Replaces running additional_manuscript_materials.R and similar scripts by
#   hand. The script runs in a fresh environment that holds:
#     seu      the Seurat object (annotated, or the entry's analysis object)
#     out_dir  the folder to write to (results/custom/<name>/output)
#     params   the entry's `params` (a list; empty by default)
#     lib_dir  workflow/lib/R, to source() the pipeline's functions
#   plus snake-core's log_message(), plot_pdf_and_png() and write_table().
#   Seurat, ggplot2, dplyr and qs2 are loaded.
#   Its messages go to the rule's log. An error in the script fails the job.
#
# Methods:
#   A user-supplied R script was run on the pipeline object named in the
#   settings, with the parameters in the settings.
#
# Inputs:   snakemake@input$seurat_obj, snakemake@input$script
# Params:   entry (the custom.scripts entry)
# Outputs:  out_dir (folder), done (TSV: name, script, files written)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(ggplot2)
  library(dplyr)
})

entry <- smk@params$entry
out_dir <- smk@output$out_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
env <- new.env(parent = globalenv())
env$seu <- qs2::qs_read(smk@input$seurat_obj)
env$out_dir <- out_dir
env$params <- entry$params %||% list()
env$lib_dir <- normalizePath(file.path(smk@scriptdir, "..", "..", "..", "lib", "R"))
log_message(sprintf("Running %s on %d cells", smk@input$script, ncol(env$seu)), "INFO")
sys.source(smk@input$script, envir = env, keep.source = FALSE)

files <- list.files(out_dir, recursive = TRUE)
write.table(data.frame(name = entry$name, script = smk@input$script, files = length(files)),
            smk@output$done, sep = "\t", quote = FALSE, row.names = FALSE)
log_message(sprintf("%s wrote %d file(s)", entry$name, length(files)), "DONE")
