
# ##########################################################################
# MAIN
# ##########################################################################
BiocManager::install(c("edgeR", "limma", "DESeq2"))
source("snakemake/workflow/scripts/utils/pseudobulk.R")
source("snakemake/workflow/scripts/utils/pseudobulk_clone.R")
source("snakemake/workflow/scripts/utils/de_chord.R")
source("snakemake/workflow/scripts/utils/de_and_fgsea.R")

library(Seurat)
library(edgeR)
library(limma)
library(DESeq2)
library(qs2)

library(tidyverse)
library(ggplot2)
library(ggrepel)
library(ggtext)

# --------------------------------------------------------------------------
# Load object
# --------------------------------------------------------------------------
seu <- qs::qread("output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs")

seu@meta.data$Group <- seu@meta.data %>%
  dplyr::mutate(
    Group = case_when(
      Full_Condition == "Control" ~ "Control",
      Full_Condition == "CH22" ~ "22q11.2DS NP",
      Full_Condition == "CH22 + Psychosis" ~ "22q11.2DS SCZ"
    )
  ) %>%
  pull(Group)

seu@meta.data$Group = factor(
  seu@meta.data$Group,
  levels = c(
    "Control",
    "22q11.2DS NP",
    "22q11.2DS SCZ"
  )
)

seu@meta.data$Clone_size <- seu@meta.data %>%
  dplyr::mutate(
    Clone_size = case_when(
      cloneSize == "Single (0 < X <= 1)"             ~ "Single",
      cloneSize == "Small (1 < X <= 5)"              ~ "Small",
      cloneSize == "Medium (5 < X <= 20)"            ~ "Medium",
      cloneSize == "Large (20 < X <= 100)"           ~ "Large",
      cloneSize == "Hyperexpanded (100 < X <= 565)" ~ "Hyperexpanded"
  )
) %>%
  pull(Clone_size)

seu@meta.data$Clone_size = factor(
  seu@meta.data$Clone_size,
  levels = c(
    "Single",
    "Small",
    "Medium",
    "Large",
    "Hyperexpanded"
  )
)

DimPlot(seu, group.by = "Clone_size")

# --------------------------------------------------------------------------
# Run pseudobulk analysis
# --------------------------------------------------------------------------
# HALLMARK 
CFG <- list(

  # -- Seurat / DE ------------------------------------------------------------
  seurat_obj        = seu,
  celltype_col      = "Monaco_celltype_level_1",
  condition_col     = "Group",
  condition_levels  =  c(
    "Control",
    "22q11.2DS NP",
    "22q11.2DS SCZ"
  ),
  assay             = "RNA",
  test_use          = "wilcox",
  min_cells         = 3,

  sample_col       = "sample.name",
  covariates       = c("Age", "Sex"),
  pb_output_prefix = "results/t_cells/Monaco_celltype_level_1/pseudobulk_de",  # optional
  pb_method        = "edgeR",                   # optional; or "DESeq2"


  de_output_prefix  = "results/t_cells/Monaco_celltype_level_1/pseudobulk_de",
  filter_log2fc     = 1,
  filter_padj       = 0.05,
  log2fc_col        = "avg_log2FC",
  padj_col          = "p_val_adj",
  label_col         = "gene",

  make_volano       = TRUE,
  volcano_height    = 5,
  volcano_width     = 6,
  volcano_res       = 600,
  volcano_top_n_labels = 10,   # genes labeled per direction on volcano plots

  # -- fgsea --------------------------------------------------------------
  fgsea_output_prefix = "results/t_cells/Monaco_celltype_level_1/pseudobulk_fgsea",
  pathway_species      = "Homo sapiens",
  pathway_category     = "H",        # msigdbr category, e.g. "H", "C2", "C5"
  pathway_subcategory  = NULL,       # e.g. "CP:KEGG", "GO:BP"
  pathway_name         = "hallmark", # short label used in filenames/titles
  fgsea_min_size       = 30,
  fgsea_max_size       = 500,
  fgsea_padj_thresh    = 0.05,
  fgsea_top_n          = 10,
  fgsea_res            = 600,

  verbose = TRUE
)

pb_res <- RunPseudobulkDE()

cfg_pb <- CFG
pb_fgsea <- RunFgsea(pb_res, cfg = cfg_pb)


# --------------------------------------------------------------------------
# Run pseudobulk analysis
# --------------------------------------------------------------------------
# HALLMARK 
CFG <- list(

  # -- Seurat / DE ------------------------------------------------------------
  seurat_obj        = seu,
  celltype_col      = "Monaco_celltype_level_4",
  condition_col     = "Group",
  condition_levels  =  c(
    "Control",
    "22q11.2DS NP",
    "22q11.2DS SCZ"
  ),
  assay             = "RNA",
  test_use          = "wilcox",
  min_cells         = 3,

  sample_col       = "sample.name",
  covariates       = c("Age", "Sex"),
  pb_output_prefix = "results/t_cells/Monaco_celltype_level_4/pseudobulk_de",  # optional
  pb_method        = "edgeR",                   # optional; or "DESeq2"


  de_output_prefix  = "results/t_cells/Monaco_celltype_level_4/pseudobulk_de",
  filter_log2fc     = 1,
  filter_padj       = 0.05,
  log2fc_col        = "avg_log2FC",
  padj_col          = "p_val_adj",
  label_col         = "gene",

  make_volano       = TRUE,
  volcano_height    = 5,
  volcano_width     = 6,
  volcano_res       = 600,
  volcano_top_n_labels = 10,   # genes labeled per direction on volcano plots

  # -- fgsea --------------------------------------------------------------
  fgsea_output_prefix = "results/t_cells/Monaco_celltype_level_4/pseudobulk_fgsea",
  pathway_species      = "Homo sapiens",
  pathway_category     = "H",        # msigdbr category, e.g. "H", "C2", "C5"
  pathway_subcategory  = NULL,       # e.g. "CP:KEGG", "GO:BP"
  pathway_name         = "hallmark", # short label used in filenames/titles
  fgsea_min_size       = 30,
  fgsea_max_size       = 500,
  fgsea_padj_thresh    = 0.05,
  fgsea_top_n          = 10,
  fgsea_res            = 600,

  verbose = TRUE
)

pb_res <- RunPseudobulkDE()

cfg_pb <- CFG
pb_fgsea <- RunFgsea(pb_res, cfg = cfg_pb)

# ---------------------------------------------------------------------------
# Combo plots
# ---------------------------------------------------------------------------
# combos <- list_fgsea_results()
# purrr::pwalk(combos, function(comparison, cell_type) {
#   PlotPathwayVolcanoCombo(
#     comparison = comparison,
#     cell_type = cell_type, #gsub(" |/", "_", cell_type),
#     top_n_pathways = 10,
#     save = TRUE
#   )
# })


# ---------------------------------------------------------------------------
# Hyperexpanded v. Single
# ---------------------------------------------------------------------------

# T cells only
seu_tcells = subset(seu, subset = Monaco_celltype_level_1 %in% c('CD4 T cells', 'CD8 T cells', 'Gamma delta T cells'))
DimPlot(seu_tcells, group.by = "Clone_size")

seu_tcells_clones = subset(seu_tcells, subset = Clone_size %in% c('Single', 'Hyperexpanded'))
seu_tcells_clones@meta.data$Clone_size = factor(
  seu_tcells_clones@meta.data$Clone_size,
  levels = c('Single', 'Hyperexpanded')
)
DimPlot(seu_tcells_clones, group.by = "Clone_size")


# ---------------------------------------------------------------------------
# Subset for each condition
# ---------------------------------------------------------------------------


clone_col = "Clone size"
# --------------------------------------------------------------------------
# Run pseudobulk analysis
# --------------------------------------------------------------------------
# HALLMARK 
CFG <- list(

  # -- Seurat / DE ------------------------------------------------------------
  seurat_obj        = seu_tcells_clones,
  celltype_col      = "Monaco_celltype_level_4",
  condition_col     = "Group",
  condition_levels  =  c(
    "Single",
    "Hyperexpanded"
  ),
  assay             = "RNA",
  test_use          = "wilcox",
  min_cells         = 3,

  sample_col       = "sample.name",
  covariates       = c("Age", "Sex"),
  pb_output_prefix = paste0("results/t_cells_cloneSize/pseudobulk_de"),  # optional
  pb_method        = "edgeR",                   # optional; or "DESeq2"


  de_output_prefix  = paste0("results/t_cells_cloneSize__", grp, "/de"),
  filter_log2fc     = 0,
  filter_padj       = 0.05,
  log2fc_col        = "avg_log2FC",
  padj_col          = "p_val_adj",
  label_col         = "gene",

  cs_output_prefix  = paste0("results/t_cells_cloneSize/pseudobulk_de"),
  cs_min_donors     = 1,
  chord_colors      = c(Control = "#979797", "22q11.2DS NP" = "#093ec7", "22q11.2DS SCZ" = "#df4573"),

  make_volano       = TRUE,
  volcano_height    = 5,
  volcano_width     = 6,
  volcano_res       = 600,
  volcano_top_n_labels = 10,   # genes labeled per direction on volcano plots

  # -- fgsea --------------------------------------------------------------
  fgsea_output_prefix = paste0("results/t_cells_cloneSize/pseudobulk_fgsea"),
  pathway_species      = "Homo sapiens",
  pathway_category     = "H",        # msigdbr category, e.g. "H", "C2", "C5"
  pathway_subcategory  = NULL,       # e.g. "CP:KEGG", "GO:BP"
  pathway_name         = "hallmark", # short label used in filenames/titles
  fgsea_min_size       = 30,
  fgsea_max_size       = 500,
  fgsea_padj_thresh    = 0.05,
  fgsea_top_n          = 10,
  fgsea_res            = 600,

  verbose = TRUE
)

res <- RunCloneSizePseudobulkDE(
  condition    = rev(c("Control", "22q11.2DS NP", "22q11.2DS SCZ")),
  clone_col    = clone_col,
  clone_levels = c("Single", "Hyperexpanded")   # reference first
)

RunChord(res)
