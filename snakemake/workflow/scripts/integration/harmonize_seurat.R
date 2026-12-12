#!/usr/bin/env Rscript

###############################################################################
# File:        integrate_seurat.R
# Purpose:     Normalize, integrate (Harmony), and visualize Seurat object
#
# Description:
#   Loads a merged Seurat object, performs preprocessing (normalization,
#   scaling, PCA), runs clustering and UMAP before and after Harmony
#   integration, generates diagnostic plots, and saves the final object.
#
# Usage:
#   Rscript integrate_seurat.R \
#     --seurat_infile         <PATH> \
#     --figure_outfile_base   <PATH_BASE> \
#     --seurat_outfile        <PATH>
#
# Inputs:
#   --seurat_infile         Merged Seurat object (.qs2)
#
# Outputs:
#   --seurat_outfile        Harmonized Seurat object (.qs2)
#   --figure_outfile_base   Base path for UMAP plots (PDF/PNG)
#
# Dependencies:
#   tidyverse, qs2, Seurat, harmony
#   utils.R, utils_seurat.R
#
# Notes:
#   - Intended for pipeline execution (e.g., Snakemake)
#   - All logging routed through run_with_logging()
###############################################################################


# Set seet
# ------------------------------------------------------------------------------
set.seed(844377253)
# ------------------------------------------------------------------------------


# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------


# Arg parsing
# ------------------------------------------------------------------------------
library(optparse)

option_list <- list(
  make_option("--seurat_infile",        type = "character", help = "Input Seurat object [required]",       metavar = "PATH"),
  make_option("--figure_outfile_base",  type = "character", help = "Output figure base path [required]",   metavar = "PATH"),
  make_option("--seurat_outfile",       type = "character", help = "Output Seurat object [required]",      metavar = "PATH")
)

args <- parse_args(OptionParser(option_list = option_list))

required <- c("seurat_infile", "figure_outfile_base", "seurat_outfile")
missing  <- required[sapply(required, function(a) is.null(args[[a]]))]

if (length(missing) > 0) {
  stop(paste("Missing required arguments:", paste0("--", missing, collapse = ", ")))
}

if (!file.exists(args$seurat_infile)) {
  stop(sprintf("File not found: %s", args$seurat_infile))
}
# ------------------------------------------------------------------------------


# Load packages
# ------------------------------------------------------------------------------
packages <- c(
  "tidyverse",
  "qs2",
  "future",
  "Seurat",
  "harmony"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    log_message(sprintf("Package not installed, skipping: %s", pkg), level = "WARN")
  } else {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    log_message(sprintf("Loaded: %s", pkg))
  }
}
# ------------------------------------------------------------------------------


# Options
# ------------------------------------------------------------------------------
options(future.globals.maxSize = 300000 * 1024^2)
# ------------------------------------------------------------------------------


# MAIN
################################################################################
run_with_logging({

  log_message("Pipeline start", level = "START")

  # Load Seurat object
  # ----------------------------------------------------------------------------
  log_message(sprintf("Loading Seurat object: %s", args$seurat_infile))
  merged_seurat <- qs2::qs_read(args$seurat_infile)

  log_message(sprintf(
    "Loaded Seurat object: %d cells, %d features",
    ncol(merged_seurat),
    nrow(merged_seurat)
  ))
  # ----------------------------------------------------------------------------


  # Preprocessing
  # ----------------------------------------------------------------------------
  log_message("Joining layers")
  merged_seurat <- JoinLayers(merged_seurat)

  log_message("Normalize, scale, PCA")
  merged_seurat <- merged_seurat %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA()
  # ----------------------------------------------------------------------------


  # PCA selection
  # ----------------------------------------------------------------------------
  pcs <- get_pcs(merged_seurat)
  log_message(sprintf("Selected PCs: %d", pcs))
  # ----------------------------------------------------------------------------


  # Pre-integration clustering
  # ----------------------------------------------------------------------------
  log_message("Pre-integration clustering and UMAP")
  merged_seurat <- merged_seurat %>%
    FindNeighbors(dims = 1:pcs) %>%
    FindClusters() %>%
    RunUMAP(dims = 1:pcs, reduction = "pca")
  # ----------------------------------------------------------------------------


  # Harmony integration
  # ----------------------------------------------------------------------------
  log_message("Running Harmony integration")
  harmonized_seurat <- RunHarmony(
    object = merged_seurat,
    group.by.vars = "Full_ID"
  )
  # ----------------------------------------------------------------------------


  # Post-integration clustering
  # ----------------------------------------------------------------------------
  log_message("Post-integration clustering and UMAP")
  harmonized_seurat <- harmonized_seurat %>%
    RunUMAP(reduction = "harmony", dims = 1:20) %>%
    FindNeighbors(reduction = "harmony", dims = 1:20) %>%
    FindClusters()
  # ----------------------------------------------------------------------------


  # Visualization
  # ----------------------------------------------------------------------------
  log_message("Generating UMAP plots")

  p1 <- DimPlot(
    harmonized_seurat,
    group.by = "orig.ident",
    shuffle = TRUE,
    label = FALSE
  ) +
    guides(color = guide_legend(override.aes = list(size = 4), ncol = 1))

  p2 <- DimPlot(
    harmonized_seurat,
    group.by = "Group",
    shuffle = TRUE,
    label = TRUE
  ) +
    guides(color = guide_legend(override.aes = list(size = 4), ncol = 1))

  plot_pdf_and_png(
    plot   = p1,
    file   = paste0(args$figure_outfile_base, "_Sample"),
    h      = 15,
    w      = 15
  )

  plot_pdf_and_png(
    plot   = p2,
    file   = paste0(args$figure_outfile_base, "_Group"),
    h      = 15,
    w      = 15
  )

  log_message("Finished plotting")
  # ----------------------------------------------------------------------------


  # Save
  # ----------------------------------------------------------------------------
  qs2::qs_save(
    object = harmonized_seurat,
    file   = args$seurat_outfile
  )

  log_message(sprintf("Saved: %s", args$seurat_outfile), level = "DONE")
  # ----------------------------------------------------------------------------

})
################################################################################