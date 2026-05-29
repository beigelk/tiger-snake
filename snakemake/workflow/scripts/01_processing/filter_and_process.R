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
parser$add_argument("--seurat_outfile", required=TRUE, help="Output Seurat file")
parser$add_argument("--qc_prefilt_pdf", required=TRUE, help="Pre-filt images file")
parser$add_argument("--qc_postfilt_pdf", required=TRUE, help="Post-filt images file")

args = parser$parse_args()

seurat_infile = args$seurat_infile
seurat_outfile = args$seurat_outfile
qc_prefilt_pdf = args$qc_prefilt_pdf
qc_postfilt_pdf = args$qc_postfilt_pdf
# ------------------------------------------------------------------------------

# Load packages
# ------------------------------------------------------------------------------
packages = c(
    # Utility
    "tidyverse",
    "qs",

    # Analysis
    "Seurat",

    # Plotting
    "cowplot"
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

# Set future globals maxSize
# ------------------------------------------------------------------------------
options(future.globals.maxSize = 30000 * 1024^2)
# ------------------------------------------------------------------------------

# FUNCTIONS
################################################################################
# GET NUMBER OF PCs TO USE (for FindNeighbors())
# ------------------------------------------------------------------------------
# More quantitative way of determining PCs (vs looking at elbow plot)
# https://github.com/hbctraining/scRNA-seq_online/blob/master/lessons/elbow_plot_metric.md
get_pcs = function(
  seurat.obj
) {
  
  # Determine percent of variation associated with each PC
  pct = seurat.obj[["pca"]]@stdev / sum(seurat.obj[["pca"]]@stdev) * 100
  
  # Calculate cumulative percents for each PC
  cumu = cumsum(pct)
  
  # Determine which PC exhibits cumulative percent
  # greater than 90% and % variation associated with the PC as less than 5
  co1 = which(cumu > 90 & pct < 5)[1]
  
  # Determine the difference between variation of PC and subsequent PC
  co2 = sort(
    which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1),
    decreasing = TRUE
  )[1] + 1
  
  # Minimum of the two calculation
  pcs = min(co1, co2)
  
  return(pcs)
  
}
# ------------------------------------------------------------------------------


# FILTER INDIVIDUAL SEURAT
# ------------------------------------------------------------------------------
process_seurat = function(
  seurat.obj,
  nCount.RNA.val,
  nFeature.RNA.min,
  nFeature.RNA.max,
  percent.mt.val
) {
  
  # ---------------------------------------------------------
  seurat.obj$percent.mt = PercentageFeatureSet(
    seurat.obj,
    pattern = '^MT-'
  )
  
  if (missing(nCount.RNA.val) && missing(nCount.RNA.val) && missing(percent.mt.val)) {
    log_msg(
      message = sprintf('Processing object without filtering'),
      level = 'INFO'
    )
  } else {
    log_msg(
      message = sprintf(
        paste(
          'Filtering',
          'nCount_RNA >', nCount.RNA.val, '&',
          'nFeature_RNA >', nFeature.RNA.min, '&',
          'nFeature_RNA <', nFeature.RNA.max, '&',
          'percent.mt <', percent.mt.val
        )
      ),
      level = 'INFO'
    )

    seurat.obj = subset(
      seurat.obj,
      subset = 
        nCount_RNA > nCount.RNA.val &
        nFeature_RNA > nFeature.RNA.min &
        nFeature_RNA < nFeature.RNA.max &
        percent.mt < percent.mt.val
    )
  }
  # ---------------------------------------------------------
  
  # NORMALIZE AND SCALE DATA, RUN PCA
  # ---------------------------------------------------------
  # Normalize, Scale, PCA
  seurat.obj = seurat.obj %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA()
  # ---------------------------------------------------------
  
  # GET PCs
  # ---------------------------------------------------------
  # Check the plot for PCs
  pcs = get_pcs(seurat.obj)
  # ---------------------------------------------------------
  
  # GET CLUSTERS AND UMAP
  # ---------------------------------------------------------
  seurat.obj = seurat.obj %>%
    FindNeighbors(dims = 1:pcs) %>%
    FindClusters() %>%
    RunUMAP(dims = 1:pcs, reduction = 'pca')
  # ---------------------------------------------------------

  return(seurat.obj)
  
}
# --------------------------------------------------------------------

# MAKE QC PLOTS OF ALL INDIVIDUAL SAMPLES
# --------------------------------------------------------------------
make_qc_plots = function(
  seurat.obj,
  filename
) {

  sample = seurat.obj@project.name
  
  DefaultAssay(seurat.obj) = 'RNA'
  
  # MAKE PLOTS
  umap.clust = DimPlot(
    seurat.obj,
    group.by = "seurat_clusters"
  ) +
  labs(title = sample, subtitle = "seurat_clusters")
  
  vln.rna = plot_grid(
    ggplot() +
    labs(title = sample) +
    theme(
      plot.title = element_text(size = 15, vjust = -0.5, face = 'bold')
    ),
    VlnPlot(
      seurat.obj,
      features = c("nCount_RNA", "nFeature_RNA", "percent.mt")
    ),
    ncol = 1,
    rel_heights = c(0.05, 1))
  
  # PDF
  pdf(file = filename, width = 8, height = 8)
  print(umap.clust)
  print(vln.rna)
  dev.off()
  
}
# --------------------------------------------------------------------------
################################################################################

# MAIN
################################################################################
# Read in Seurat object
# --------------------------------------------------------------------------
log_msg(message = sprintf('Loading Seurat object from file %s', seurat_infile), level = 'INFO')
seu = qread(seurat_infile)
log_msg(message = sprintf('Seurat object loaded from file %s', seurat_infile), level = 'INFO')

seu = process_seurat(seu)
log_msg(message = sprintf('Making pre-filt plots'), level = 'INFO')
make_qc_plots(
  seurat.obj = seu,
  filename = qc_prefilt_pdf
)

log_msg(message = sprintf('Processing Seurat object'), level = 'INFO')
seu = process_seurat(
  seurat.obj = seu,
  nCount.RNA.val = 800,
  nFeature.RNA.min = 500,
  nFeature.RNA.max = 4000,
  percent.mt.val = 10
)
log_msg(message = sprintf('Seurat object processed for sample'), level = 'INFO')

log_msg(message = sprintf('Making post-filt plots'), level = 'INFO')
make_qc_plots(
  seurat.obj = seu,
  filename = qc_postfilt_pdf
)

# Save the object
log_msg(message = sprintf('Saving Seurat object'), level = 'INFO')
qsave(
    x = seu,
    file = seurat_outfile
)
log_msg(message = sprintf('Seurat object saved'), level = 'INFO')
# --------------------------------------------------------------------------
################################################################################