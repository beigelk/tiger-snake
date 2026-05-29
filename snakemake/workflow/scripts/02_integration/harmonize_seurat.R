#!/usr/bin/env Rscript

# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------

# Arg parsing
# ------------------------------------------------------------------------------
library(argparse)

parser = ArgumentParser()

parser$add_argument("--seurat_infile",  required=TRUE, help="Input Seurat file")
parser$add_argument("--figure_outfile_base", required=TRUE, help="h5 counts file")
parser$add_argument("--seurat_outfile", required=TRUE, help="Metadata file")

args = parser$parse_args()

seurat_infile = args$seurat_infile
figure_outfile_base = args$figure_outfile_base
seurat_outfile = args$seurat_outfile
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  # Utility
  "tidyverse",
  "qs",
  "future",

  # Analysis
  "Seurat",
  "harmony"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(sprintf("Package %s is not installed.", pkg))
  } else {
    suppressPackageStartupMessages(
      library(pkg, character.only = TRUE)
    )
  }
}
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
options(future.globals.maxSize = 300000 * 1024^2)
# ------------------------------------------------------------------------------

# Load Seurat
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Loading merged Seurat object'), level = 'INFO')
merged_seurat = qread(
    file = seurat_infile
)
# ------------------------------------------------------------------------------

# NORMALIZE AND SCALE DATA, RUN PCA
# -----------------------------------------------------------------------------
# Normalize, Scale, PCA
log_msg(message = sprintf('Joining layers'), level = 'INFO')
merged_seurat = JoinLayers(merged_seurat)

log_msg(message = sprintf('Normalize, Scale, PCA'), level = 'INFO')
merged_seurat = merged_seurat %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA()
# -----------------------------------------------------------------------------

# GET PCs
# -----------------------------------------------------------------------------
# Check PCs
pcs = get_pcs(merged_seurat)
# -----------------------------------------------------------------------------

# GET CLUSTERS AND UMAP pre-integration
# -----------------------------------------------------------------------------
log_msg(message = sprintf('Clusters and UMAP pre-integration'), level = 'INFO')
merged_seurat = merged_seurat %>%
    FindNeighbors(dims = 1:pcs) %>%
    FindClusters() %>%
    RunUMAP(dims = 1:pcs, reduction = 'pca')
# -----------------------------------------------------------------------------

# Run Harmony
# -----------------------------------------------------------------------------
log_msg(message = sprintf('Running Harmony'), level = 'INFO')
harmonized_seurat = merged_seurat %>%
    RunHarmony(group.by.vars = 'Full_ID')
# -----------------------------------------------------------------------------

# GET CLUSTERS AND UMAP post-integration
# -----------------------------------------------------------------------------
log_msg(message = sprintf('Clusters and UMAP post-integration'), level = 'INFO')
harmonized_seurat = harmonized_seurat %>%
    RunUMAP(reduction = 'harmony', dims = 1:20) %>%
    FindNeighbors(reduction = "harmony", dims = 1:20) %>%
    FindClusters()
# -----------------------------------------------------------------------------

# DIMPLOTS TO LOOK AT GROUPS AND ID DISTRIBUTIONS
# ------------------------------------------------------------------------------
p1 = DimPlot(
    harmonized_seurat,
    group.by = 'orig.ident',
    shuffle = TRUE,
    label = FALSE
    ) +
    guides(color = guide_legend(override.aes = list(size = 4), ncol = 1))

p2 = DimPlot(
    harmonized_seurat,
    group.by = 'Group',
    shuffle = TRUE,
    label = TRUE
    ) +
    guides(color = guide_legend(override.aes = list(size = 4), ncol = 1))

plot_pdf_and_png(
    plot = p1,
    file = paste0(figure_outfile_base, '_Sample'),
    h = 15,
    w = 15
)

plot_pdf_and_png(
    plot = p2,
    file = paste0(figure_outfile_base, '_Group'),
    h = 15,
    w = 15
)

log_msg(message = sprintf('Finished plotting'), level = 'INFO')
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
log_msg(message = sprintf('Saving Harmonized Seurat object'), level = 'INFO')
qsave(
    x = harmonized_seurat,
    file = seurat_outfile
)
log_msg(message = sprintf('Harmonized Seurat object saved successfully'), level = 'INFO')
# ------------------------------------------------------------------------------