#!/usr/bin/env Rscript

library(argparse)
library(tidyverse)
library(Seurat)
library(qs)
library(pheatmap)

source('snakemake/workflow/scripts/utils/utils.R')

parser <- ArgumentParser()
parser$add_argument("--seurat_infile", required=TRUE)
parser$add_argument("--diffexp_files", nargs='+', required=TRUE, help="List of DE CSV files")
parser$add_argument("--outfile", required=TRUE)
args <- parser$parse_args()

# Load Seurat object
log_msg("Loading Seurat object", level="INFO")
seu <- qread(args$seurat_infile)
DefaultAssay(seu) <- "RNA"

# Collect top genes per cell type
top_genes_list <- list()

for (de_file in args$diffexp_files) {
  log_msg(sprintf("Reading DE results: %s", de_file), level="INFO")
  de <- read.csv(de_file)

  # Ensure positive log2FC only
  de <- de %>% filter(avg_log2FC > 0)

  # Identify the cell type column from filename
  cc <- strsplit(basename(de_file), "__")[[1]][5]  # depends on your filename convention

  top_genes <- de %>%
    arrange(desc(avg_log2FC)) %>%
    slice_head(n = 10) %>%
    pull(gene)

  top_genes_list[[cc]] <- top_genes
}

# Flatten to unique genes across all cell types
all_top_genes <- unique(unlist(top_genes_list))

log_msg(sprintf("Total top genes: %d", length(all_top_genes)), level="INFO")

# Suppose you have a Seurat object 'seu' and want top genes per cell type
DefaultAssay(seu) <- "RNA"

# top_genes_list is a list: names = cell types, values = top genes
all_top_genes <- unique(unlist(top_genes_list))

# If you want average expression per cell type:
avg_expr <- AverageExpression(
  object = seu,
  assays = "RNA",
  features = all_top_genes,
  group.by = celltype_col,
  slot = "data"
)$RNA  # returns a matrix: rows = genes, cols = cell types

# Optionally scale rows for heatmap
expr_mat_scaled <- t(scale(t(avg_expr)))

# Draw heatmap
log_msg("Generating heatmap", level="INFO")
pheatmap(
  mat = expr_mat_scaled,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 10,
  filename = args$outfile
)

log_msg(sprintf("Heatmap saved to %s", args$outfile), level="INFO")

# #!/usr/bin/env Rscript
# args = commandArgs(trailingOnly = TRUE)

# seurat_infile = ''


# nargs = 3
# if (length(args) == nargs) {
#   seurat_infile = args[1]
# } else if (length(args) != nargs) {
#     stop(paste(nargs, ' REQUIRED,', length(args), 'SUPPLIED'), call. = FALSE)
# }

# # Load packages
# library(tidyverse)
# library(qs)
# library(xlsx)
# library(readxl)

# library(Seurat)

# library(pheatmap)


# # --------------------------------------------------------------------------------------------------------
# # Should be the TCR T cell only object
# seurat_infile = 'output/objs/analysis/Harmonized_SeuObj_SingleRAnno_combinedTCR_Tcells_V3.qs'

# input_dir = 'output/tables/tcr/findmarkers_dge/by_celltype'
# # --------------------------------------------------------------------------------------------------------


# print(Sys.time())
# print('Loading TCR T cell Seurat object.')
# seu = qread(
#     file = seurat_infile
# )
# print(Sys.time())

# infiles = list.files(input_dir, full.names = TRUE)

# res_list = lapply(infiles, function(file) {
#   # Read the CSV file
#   df = read_excel(file)
  
#   # Extract the filename without the directory path
#   filename = basename(file)
  
#   # Add the filename as a new column (e.g., 'source_file')
#   df$cell_type = str_split(filename, '__')[[1]][3]

#   return(df)
# })

# # Combine all data frames into one
# res = bind_rows(res_list) %>%
#     rename(gene = `...1`)
# res

# top_genes = res %>%
#     filter(p_val_adj < 0.05) %>%
#     group_by(cell_type) %>%
#     arrange(cell_type, desc(abs(avg_log2FC))) %>%
#     slice_head(n = 10) %>%
#     ungroup()
# top_genes_unique = top_genes %>% pull(gene) %>% unique()
# print(top_genes, n = 60)

# top_genes_up = res %>%
#     filter(p_val_adj < 0.05) %>%
#     filter(avg_log2FC > 0) %>%
#     group_by(cell_type) %>%
#     arrange(cell_type, desc(avg_log2FC)) %>%
#     slice_head(n = 10) %>%
#     ungroup()
# print(top_genes_up, n = 60)
# top_genes_up_unique = top_genes_up %>% pull(gene) %>% unique()

# top_genes_down = res %>%
#     filter(p_val_adj < 0.05) %>%
#     filter(avg_log2FC < 0) %>%
#     group_by(cell_type) %>%
#     arrange(cell_type, avg_log2FC) %>%
#     slice_head(n = 10) %>%
#     ungroup()
# print(top_genes_down, n = 60)
# top_genes_down_unique = top_genes_down %>% pull(gene) %>% unique()


# # ----------------------



# # seu = seu_tcronly_tcells

# cells = names(seu$cloneSize[!is.na(seu$cloneSize)])
# seu = subset(seu, cells = cells)

# Monaco_combo = seu@meta.data %>%
#   mutate(
#     Monaco_combo = case_when(
#       Monaco_labels %in% c("Naive B cells", "Switched memory B cells", "Exhausted B cells", "Non-switched memory B cells", "Plasmablasts") ~ 'B cells',
#       Monaco_labels %in% c("Classical monocytes", "Non classical monocytes", "Intermediate monocytes") ~ 'Monocytes',
#       Monaco_labels %in% c("Progenitor cells", "Low-density neutrophils", "Low-density basophils") ~ 'Myeloid',
#       Monaco_labels %in% c("Myeloid dendritic cells", "Plasmacytoid dendritic cells") ~ 'DCs',
#       Monaco_labels %in% c("Natural killer cells") ~ 'NK',
#       Monaco_labels %in% c("Terminal effector CD8 T cells", "Central memory CD8 T cells", "Naive CD8 T cells", "Effector memory CD8 T cells", "MAIT cells") ~ 'CD8 T cells',
#       Monaco_labels %in% c("Th1 cells", "Th1/Th17 cells", "Th17 cells", "Th2 cells") ~ 'Memory CD4 T cells',
#       Monaco_labels %in% c("Vd2 gd T cells", "Non-Vd2 gd T cells") ~ 'Gamma delta T cells',
#       .default = Monaco_labels
#     )
#   )

# seu@meta.data$Monaco_combo = Monaco_combo$Monaco_combo
# seu@meta.data$CellType__CloneSize = paste0(seu@meta.data$Monaco_combo, '__', seu@meta.data$cloneSize)
# seu@meta.data$Condition__CloneSize = paste0(seu@meta.data$Condition, '__', seu@meta.data$cloneSize)
# seu@meta.data$Condition__CellType = paste0(seu@meta.data$Condition, '__', seu@meta.data$Monaco_combo)
# seu@meta.data$Condition__CellType__CloneSize = paste0(seu@meta.data$Condition, '__', seu@meta.data$Monaco_combo, '__', seu@meta.data$cloneSize)
# Idents(seu) = 'Condition__CellType__CloneSize'


# # -------------------

# # seu@meta.data$Full_Condition__Monaco_labels_grouped = paste0(seu@meta.data$Full_Condition, '__', seu@meta.data$Monaco_labels_grouped)
# # seu@meta.data$Condition__Monaco_labels_grouped = paste0(seu@meta.data$Condition, '__', seu@meta.data$Monaco_labels_grouped)

# seu_ch22 = subset(seu, subset = Condition == 'CH22')

# # seu_ch22@meta.data$cloneSize__Monaco_labels_grouped = paste0(seu_ch22@meta.data$cloneSize, '__', seu_ch22@meta.data$Monaco_labels_grouped)

# # avg_exp = AggregateExpression(seu_ch22, group.by = 'Full_Condition__Monaco_labels_grouped', assays = "RNA", slot = "data")
# # avg_exp = AggregateExpression(seu_ch22, group.by = 'Condition__CellType__CloneSize', assays = "RNA", slot = "data")

# seu_ch22_de = subset(seu_ch22, subset = cloneSize %in% c('Single (0 < X <= 1)', 'Hyperexpanded (100 < X <= 565)'))
# # -----------------------------------------------------

# agg_exp = AggregateExpression(seu_ch22_de, group.by = 'Condition__CellType__CloneSize', assays = "RNA", slot = "data")

# genes_to_plot = unique(top_genes_up_unique, top_genes_down_unique)
# # genes_to_plot = unique(top_genes_unique)
# avg_matrix = agg_exp$RNA
# avg_matrix = avg_matrix[genes_to_plot, ]

# pdf('clonzeSize__DEGs__heatmap__topgenes.pdf', height = 12, width = 7)
# pheatmap(avg_matrix, scale = "row", cluster_rows = TRUE, cluster_cols = FALSE)
# dev.off()

# avg_exp = AverageExpression(seu_ch22_de, group.by = 'Condition__CellType__CloneSize', assays = "RNA", slot = "data")

# genes_to_plot = unique(top_genes_up_unique, top_genes_down_unique)
# # genes_to_plot = unique(top_genes_unique)
# avg_matrix = avg_exp$RNA
# avg_matrix = avg_matrix[genes_to_plot, ]

# pdf('clonzeSize__DEGs__heatmap__topgenes__avg_exp.pdf', height = 12, width = 7)
# pheatmap(avg_matrix, scale = "row", cluster_rows = TRUE, cluster_cols = FALSE)
# dev.off()


# DoHeatmap(seu_ch22_de, group.by = 'Condition__CellType__CloneSize', features = genes_to_plot)
# dev.off()

# Idents(seu_ch22_de) = 'Condition__CellType__CloneSize'
# p = SCpubr::do_ExpressionHeatmap(
#   sample = seu_ch22_de,
#   features = genes_to_plot)

# p <- SCpubr::do_GroupwiseDEPlot(sample = seu_ch22_de,
#   group.by = 'CellType__CloneSize', 
#   de_genes = res %>% rename(cluster = cell_type),
#   min.cutoff = 0,
#   top_genes = 10,
#   use_viridis = TRUE,
#   viridis.palette.pvalue = "F",
#   viridis.palette.logfc = "E",
#   viridis.palette.expression = "D"
#   )

# pdf('clonzeSize__DEGs__heatmap__top10genes__scpubr.pdf', height = 10, width = 18)
# p
# dev.off()

# p <- SCpubr::do_GroupwiseDEPlot(sample = seu_ch22_de,
#   group.by = 'CellType__CloneSize', 
#   de_genes = res %>% rename(cluster = cell_type),
#   min.cutoff = 0,
#   top_genes = 20,
#   use_viridis = TRUE,
#   viridis.palette.pvalue = "F",
#   viridis.palette.logfc = "E",
#   viridis.palette.expression = "D"
#   )

# pdf('clonzeSize__DEGs__heatmap__top20genes__scpubr.pdf', height = 10, width = 26)
# p
# dev.off()



# print('Loading TCR T cell Seurat object.')
# seu = qread(
#     file = seurat_infile
# )

# # seu = seu_tcronly_tcells
# Monaco_combo = seu@meta.data %>%
#   mutate(
#     Monaco_combo = case_when(
#       Monaco_labels %in% c("Naive B cells", "Switched memory B cells", "Exhausted B cells", "Non-switched memory B cells", "Plasmablasts") ~ 'B cells',
#       Monaco_labels %in% c("Classical monocytes", "Non classical monocytes", "Intermediate monocytes") ~ 'Monocytes',
#       Monaco_labels %in% c("Progenitor cells", "Low-density neutrophils", "Low-density basophils") ~ 'Myeloid',
#       Monaco_labels %in% c("Myeloid dendritic cells", "Plasmacytoid dendritic cells") ~ 'DCs',
#       Monaco_labels %in% c("Natural killer cells") ~ 'NK',
#       Monaco_labels %in% c("Terminal effector CD8 T cells", "Central memory CD8 T cells", "Naive CD8 T cells", "Effector memory CD8 T cells", "MAIT cells") ~ 'CD8 T cells',
#       Monaco_labels %in% c("Th1 cells", "Th1/Th17 cells", "Th17 cells", "Th2 cells") ~ 'Memory CD4 T cells',
#       Monaco_labels %in% c("Vd2 gd T cells", "Non-Vd2 gd T cells") ~ 'Gamma delta T cells',
#       .default = Monaco_labels
#     )
#   )

# cells = names(seu$cloneSize[!is.na(seu$cloneSize)])
# seu = subset(seu, cells = cells)

# seu@meta.data$Monaco_combo = Monaco_combo$Monaco_combo
# seu@meta.data$CellType__CloneSize = paste0(seu@meta.data$Monaco_combo, '__', seu@meta.data$cloneSize)
# seu@meta.data$Condition__CloneSize = paste0(seu@meta.data$Condition, '__', seu@meta.data$cloneSize)
# seu@meta.data$Condition__CellType = paste0(seu@meta.data$Condition, '__', seu@meta.data$Monaco_combo)
# seu@meta.data$Condition__CellType__CloneSize = paste0(seu@meta.data$Condition, '__', seu@meta.data$Monaco_combo, '__', seu@meta.data$cloneSize)
# Idents(seu) = 'Condition__CellType__CloneSize'


# seu_ch22 = subset(seu, subset = Condition == 'CH22')
# seu_control = subset(seu, subset = Condition == 'Control')
# seu_ch22_psych = subset(seu, subset = Full_Condition == 'CH22 + Psychosis')
# seu_ch22_nopsych = subset(seu, subset = Full_Condition == 'CH22')


# # ---------------------
# library(SCpubr, lib.loc = '/mnt/isilon/Sullivan_Lab/DBHi/22q_beigelk/5prime/22q_5prime_SeuratAnalysis_V3/renv/library/linux-rhel-8.10/R-4.4/x86_64-redhat-linux-gnu')
# condition_name = 'Control'
# # ---------------------
# # ---------------------
# # ---------------------
# # ---------------------
# # ---------------------
# # ---------------------
# # ---------------------

# infiles = list.files('control/', full.names = TRUE)

# res_list = lapply(infiles, function(file) {
#   # Read the CSV file
#   df = read_excel(file)
  
#   # Extract the filename without the directory path
#   filename = basename(file)
  
#   # Add the filename as a new column (e.g., 'source_file')
#   df$cell_type = str_split(filename, '__')[[1]][3]

#   return(df)
# })

# # Combine all data frames into one
# res = bind_rows(res_list) %>%
#     rename(gene = `...1`)
# res

# obj_clones = subset(seu_control, subset = cloneSize %in% c('Single (0 < X <= 1)', 'Hyperexpanded (100 < X <= 565)'))

# Monaco_combo = obj_clones@meta.data %>%
#   mutate(
#     Monaco_combo = case_when(
#       Monaco_labels %in% c("Naive B cells", "Switched memory B cells", "Exhausted B cells", "Non-switched memory B cells", "Plasmablasts") ~ 'B cells',
#       Monaco_labels %in% c("Classical monocytes", "Non classical monocytes", "Intermediate monocytes") ~ 'Monocytes',
#       Monaco_labels %in% c("Progenitor cells", "Low-density neutrophils", "Low-density basophils") ~ 'Myeloid',
#       Monaco_labels %in% c("Myeloid dendritic cells", "Plasmacytoid dendritic cells") ~ 'DCs',
#       Monaco_labels %in% c("Natural killer cells") ~ 'NK',
#       Monaco_labels %in% c("Terminal effector CD8 T cells", "Central memory CD8 T cells", "Naive CD8 T cells", "Effector memory CD8 T cells", "MAIT cells") ~ 'CD8 T cells',
#       Monaco_labels %in% c("Th1 cells", "Th1/Th17 cells", "Th17 cells", "Th2 cells") ~ 'Memory CD4 T cells',
#       Monaco_labels %in% c("Vd2 gd T cells", "Non-Vd2 gd T cells") ~ 'Gamma delta T cells',
#       .default = Monaco_labels
#     )
#   )

# cells = names(obj_clones$cloneSize[!is.na(obj_clones$cloneSize)])
# obj_clones = subset(obj_clones, cells = cells)

# obj_clones@meta.data$Monaco_combo = Monaco_combo$Monaco_combo

# obj_clones@meta.data$Condition__CloneSize = paste0(obj_clones@meta.data$Condition, '__', obj_clones@meta.data$cloneSize)
# obj_clones@meta.data$CellType__CloneSize = paste0(obj_clones@meta.data$Monaco_combo, '__', obj_clones@meta.data$cloneSize)
# p <- SCpubr::do_GroupwiseDEPlot(sample = obj_clones,
#   group.by = 'CellType__CloneSize', 
#   de_genes = res %>% rename(cluster = cell_type),
#   min.cutoff = 0.004,
#   top_genes = 10,
#   use_viridis = TRUE,
#   viridis.palette.pvalue = "F",
#   viridis.palette.logfc = "E",
#   viridis.palette.expression = "D"
#   )

# pdf('Control__clonzeSize__DEGs__heatmap__top10genes__scpubr.pdf', height = 10, width = 18)
# p
# dev.off()

# p <- SCpubr::do_GroupwiseDEPlot(sample = obj_clones,
#   group.by = 'CellType__CloneSize', 
#   de_genes = res %>% rename(cluster = cell_type),
#   min.cutoff = 0,
#   top_genes = 20,
#   use_viridis = TRUE,
#   viridis.palette.pvalue = "F",
#   viridis.palette.logfc = "E",
#   viridis.palette.expression = "D"
#   )

# pdf('clonzeSize__DEGs__heatmap__top20genes__scpubr.pdf', height = 10, width = 26)
# p
# dev.off()


# seu_control_de = subset(seu_control, subset = cloneSize %in% c('Single (0 < X <= 1)', 'Hyperexpanded (100 < X <= 565)'))

# Idents(seu_ch22_de) = 'Condition__CellType__CloneSize'
# p = SCpubr::do_ExpressionHeatmap(
#   sample = seu_ch22_de,
#   features = genes_to_plot)

# p <- SCpubr::do_GroupwiseDEPlot(sample = seu_ch22_de,
#   group.by = 'CellType__CloneSize', 
#   de_genes = res %>% rename(cluster = cell_type),
#   min.cutoff = 0,
#   top_genes = 10,
#   use_viridis = TRUE,
#   viridis.palette.pvalue = "F",
#   viridis.palette.logfc = "E",
#   viridis.palette.expression = "D"
#   )

# pdf('clonzeSize__DEGs__heatmap__top10genes__scpubr.pdf', height = 10, width = 18)
# p
# dev.off()

# p <- SCpubr::do_GroupwiseDEPlot(sample = seu_ch22_de,
#   group.by = 'CellType__CloneSize', 
#   de_genes = res %>% rename(cluster = cell_type),
#   min.cutoff = 0,
#   top_genes = 20,
#   use_viridis = TRUE,
#   viridis.palette.pvalue = "F",
#   viridis.palette.logfc = "E",
#   viridis.palette.expression = "D"
#   )

# pdf('clonzeSize__DEGs__heatmap__top20genes__scpubr.pdf', height = 10, width = 26)
# p
# dev.off()



# MAIN ANALYSIS SIGNIFICANT CYTOKINES

# 22q_5prime_V3.1__SUB_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis_v_CH22__Monaco_celltype_level_3__Naive_CD4_T_cells.tsv
library(tidyverse)
library(readr)
# cytokines = read.table('input/metadata/cytokines_of_interest_v3_1.txt')$V1

# files = list.files(
#   'output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_4/tables/',
#   full.names = TRUE
# )
# tab = read.table(files[1], header = TRUE) %>% filter(p_val_adj < 0.05)
# tab %>% filter(gene %in% cytokines)


files <- list.files("output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_4/tables/", full.names = TRUE)
subset_list <- files[grepl("CH22_+_Psychosis_v_Control", files, fixed = TRUE)]

combined <- map_dfr(subset_list, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})

all = combined %>%
  filter(p_val_adj < 0.05) %>%
  # filter(source %in% c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells", "Naive_CD8_T_cells", "Terminal_effector_CD8_T_cells")) %>%
  filter(gene %in% cytokines) %>%
  arrange(source)

# ct = c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells")
# ct = c("Central_memory_CD8_T_cells", "Classical_monocytes", "Effector_memory_CD8_T_cells", 
# "Follicular_helper_T_cells", "Intermediate_monocytes", "MAIT_cells", 
# "Myeloid_dendritic_cells", "Naive_B_cells", "Naive_CD4_T_cells", 
# "Naive_CD8_T_cells", "Natural_killer_cells", "Non-Vd2_gd_T_cells", 
# "Non_classical_monocytes", "T_regulatory_cells", "Terminal_effector_CD4_T_cells", 
# "Terminal_effector_CD8_T_cells", "Th1-Th17_cells", "Th1_cells", 
# "Vd2_gd_T_cells")
ct = c("Central_memory_CD8_T_cells", "Effector_memory_CD8_T_cells",
"Naive_CD8_T_cells",
"Terminal_effector_CD8_T_cells", "MAIT cells")

for (cell in ct) {
  print(cell)
  print(
    all %>% filter(source == cell) %>% select(-source)
  )
}



files <- list.files("output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_4/tables/", full.names = TRUE)
subset_list <- files[grepl("CH22_v_Control", files, fixed = TRUE)]

combined <- map_dfr(subset_list, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})

all = combined %>%
  filter(p_val_adj < 0.05) %>%
  # filter(source %in% c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells")) %>%
  filter(gene %in% cytokines) %>%
  arrange(source)


# ct = c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells")
# ct = c("Central_memory_CD8_T_cells", "Classical_monocytes", "Effector_memory_CD8_T_cells", 
# "Follicular_helper_T_cells", "Intermediate_monocytes", "MAIT_cells", 
# "Myeloid_dendritic_cells", "Naive_B_cells", "Naive_CD4_T_cells", 
# "Naive_CD8_T_cells", "Natural_killer_cells", "Non-Vd2_gd_T_cells", 
# "Non_classical_monocytes", "T_regulatory_cells", "Terminal_effector_CD4_T_cells", 
# "Terminal_effector_CD8_T_cells", "Th1-Th17_cells", "Th1_cells", 
# "Vd2_gd_T_cells")
ct = c("Central_memory_CD8_T_cells", "Effector_memory_CD8_T_cells",
"Naive_CD8_T_cells",
"Terminal_effector_CD8_T_cells", "MAIT cells")

for (cell in ct) {
  print(cell)
  print(
    all %>% filter(source == cell) %>% select(-source)
  )
}





files <- list.files("output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_4/tables/", full.names = TRUE)
subset_list <- files[grepl("CH22_+_Psychosis_v_CH22", files, fixed = TRUE)]

combined <- map_dfr(subset_list, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})

all = combined %>%
  filter(p_val_adj < 0.05) %>%
  # filter(source %in% c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells")) %>%
  filter(gene %in% cytokines) %>%
  arrange(source)


# ct = c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells")
# ct = c("Central_memory_CD8_T_cells", "Classical_monocytes", "Effector_memory_CD8_T_cells", 
# "Follicular_helper_T_cells", "Intermediate_monocytes", "MAIT_cells", 
# "Myeloid_dendritic_cells", "Naive_B_cells", "Naive_CD4_T_cells", 
# "Naive_CD8_T_cells", "Natural_killer_cells", "Non-Vd2_gd_T_cells", 
# "Non_classical_monocytes", "T_regulatory_cells", "Terminal_effector_CD4_T_cells", 
# "Terminal_effector_CD8_T_cells", "Th1-Th17_cells", "Th1_cells", 
# "Vd2_gd_T_cells")
ct = c("Central_memory_CD8_T_cells", "Effector_memory_CD8_T_cells",
"Naive_CD8_T_cells",
"Terminal_effector_CD8_T_cells", "MAIT cells")

for (cell in ct) {
  print(cell)
  print(
    all %>% filter(source == cell) %>% select(-source)
  )
}











# SUB ANALYSIS SIGNIFICANT CYTOKINES

library(tidyverse)
library(readr)

files <- list.files("output/22q_5prime_V3.1/results/04_analysis/SUB_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_4/tables/", full.names = TRUE)
subset_list <- files[grepl("CH22_+_Psychosis_v_Control", files, fixed = TRUE)]

combined <- map_dfr(subset_list, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})

all = combined %>%
  filter(p_val_adj < 0.05) %>%
  filter(gene %in% cytokines) %>%
  arrange(source)

# ct = c("Central_memory_CD8_T_cells", "Classical_monocytes", "Effector_memory_CD8_T_cells", 
# "Follicular_helper_T_cells", "Intermediate_monocytes", "MAIT_cells", 
# "Myeloid_dendritic_cells", "Naive_B_cells", "Naive_CD4_T_cells", 
# "Naive_CD8_T_cells", "Natural_killer_cells", "Non-Vd2_gd_T_cells", 
# "Non_classical_monocytes", "T_regulatory_cells", "Terminal_effector_CD4_T_cells", 
# "Terminal_effector_CD8_T_cells", "Th1-Th17_cells", "Th1_cells", 
# "Vd2_gd_T_cells")
ct = c( "Naive_CD4_T_cells", "Central_memory_CD8_T_cells", "Effector_memory_CD8_T_cells", "Naive_CD8_T_cells", "Terminal_effector_CD8_T_cells", "MAIT cells")

for (cell in ct) {
  print(cell)
  print(
    all %>% filter(source == cell) %>% select(-source)
  )
}




files <- list.files("output/22q_5prime_V3.1/results/04_analysis/SUB_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_4/tables/", full.names = TRUE)
subset_list <- files[grepl("CH22_v_Control", files, fixed = TRUE)]

combined <- map_dfr(subset_list, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})

all = combined %>%
  filter(p_val_adj < 0.05) %>%
  # filter(source %in% c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells")) %>%
  filter(gene %in% cytokines) %>%
  arrange(source)

# ct = c("Central_memory_CD8_T_cells", "Classical_monocytes", "Effector_memory_CD8_T_cells", 
# "Follicular_helper_T_cells", "Intermediate_monocytes", "MAIT_cells", 
# "Myeloid_dendritic_cells", "Naive_B_cells", "Naive_CD4_T_cells", 
# "Naive_CD8_T_cells", "Natural_killer_cells", "Non-Vd2_gd_T_cells", 
# "Non_classical_monocytes", "T_regulatory_cells", "Terminal_effector_CD4_T_cells", 
# "Terminal_effector_CD8_T_cells", "Th1-Th17_cells", "Th1_cells", 
# "Vd2_gd_T_cells")
ct = c( "Naive_CD4_T_cells", "Central_memory_CD8_T_cells", "Effector_memory_CD8_T_cells", "Naive_CD8_T_cells", "Terminal_effector_CD8_T_cells", "MAIT cells")

for (cell in ct) {
  print(cell)
  print(
    all %>% filter(source == cell) %>% select(-source)
  )
}





files <- list.files("output/22q_5prime_V3.1/results/04_analysis/SUB_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_4/tables/", full.names = TRUE)
subset_list <- files[grepl("CH22_+_Psychosis_v_CH22", files, fixed = TRUE)]

combined <- map_dfr(subset_list, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})

all = combined %>%
  filter(p_val_adj < 0.05) %>%
  filter(gene %in% cytokines) %>%
  arrange(source)

# ct = c("Naive_CD4_T_cells", "Terminal_effector_CD4_T_cells", "Follicular_helper_T_cells", 'Th1_cells', "Th2_cells", "Th17_cells", "Th1-Th17_cells", "T_regulatory_cells")
# ct = c("Central_memory_CD8_T_cells", "Classical_monocytes", "Effector_memory_CD8_T_cells", 
# "Follicular_helper_T_cells", "Intermediate_monocytes", "MAIT_cells", 
# "Myeloid_dendritic_cells", "Naive_B_cells", "Naive_CD4_T_cells", 
# "Naive_CD8_T_cells", "Natural_killer_cells", "Non-Vd2_gd_T_cells", 
# "Non_classical_monocytes", "T_regulatory_cells", "Terminal_effector_CD4_T_cells", 
# "Terminal_effector_CD8_T_cells", "Th1-Th17_cells", "Th1_cells", 
# "Vd2_gd_T_cells")
ct = c( "Naive_CD4_T_cells", "Central_memory_CD8_T_cells", "Effector_memory_CD8_T_cells", "Naive_CD8_T_cells", "Terminal_effector_CD8_T_cells", "MAIT cells")

for (cell in ct) {
  print(cell)
  print(
    all %>% filter(source == cell) %>% select(-source)
  )
}













# tbls = c(
#   # 'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_4/tables/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis__cloneSize__Single_(0_<_X_<=_1)_v_Hyperexpanded_(100_<_X_<=_565)__Monaco_celltype_level_4__CD8_T_cells.tsv',
#   'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_4/tables/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis__cloneSize__Single_(0_<_X_<=_1)_v_Hyperexpanded_(100_<_X_<=_565)__Monaco_celltype_level_4__Follicular_helper_T_cells.tsv',
#   'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_4/tables/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis__cloneSize__Single_(0_<_X_<=_1)_v_Hyperexpanded_(100_<_X_<=_565)__Monaco_celltype_level_4__Gamma_delta_T_cells.tsv',
#   'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_4/tables/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis__cloneSize__Single_(0_<_X_<=_1)_v_Hyperexpanded_(100_<_X_<=_565)__Monaco_celltype_level_4__Memory_CD4_T_cells.tsv',
#   'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_4/tables/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis__cloneSize__Single_(0_<_X_<=_1)_v_Hyperexpanded_(100_<_X_<=_565)__Monaco_celltype_level_4__Naive_CD4_T_cells.tsv',
#   'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_4/tables/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis__cloneSize__Single_(0_<_X_<=_1)_v_Hyperexpanded_(100_<_X_<=_565)__Monaco_celltype_level_4__T_regulatory_cells.tsv',
#   'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_4/tables/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_+_Psychosis__cloneSize__Single_(0_<_X_<=_1)_v_Hyperexpanded_(100_<_X_<=_565)__Monaco_celltype_level_4__Terminal_effector_CD4_T_cells.tsv'

# )
library(Seurat)
library(scRepertoire)
library(tidyverse)
library(qs)
library(pheatmap)



s = qread('output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/objects/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Seurat.qs')

s@meta.data$Monaco_celltype_level_2__cloneSize = paste0(s@meta.data$Monaco_celltype_level_2, '__', s@meta.data$cloneSize)
s@meta.data$Monaco_celltype_level_3__cloneSize = paste0(s@meta.data$Monaco_celltype_level_3, '__', s@meta.data$cloneSize)

s_sub = subset(s, subset = cloneSize %in% c("Hyperexpanded (100 < X <= 565)", "Single (0 < X <= 1)"))




files <- list.files("output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_TCR/cloneSize__Monaco_celltype_level_2/tables/", full.names = TRUE)

subset_list <- files[grepl("CH22_+_Psychosis", files, fixed = TRUE)]

dput(levels(s@meta.data$Monaco_celltype_level_2))

cells = gsub(' ', '_', c("CD8 T cells", "Memory CD4 T cells", "CD4 T cells", "Gamma delta T cells"))

matches <- map(cells, ~ subset_list[str_detect(subset_list, fixed(.x))])
names(matches) <- cells

input = unique(unlist(unname(matches)))

combined <- map_dfr(input, function(f){

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})


all = combined %>%
  filter(p_val_adj < 0.05) %>%
  filter(pct.1 > 0.25 | pct.2 > 0.25) %>%
  arrange(desc(abs(avg_log2FC))) %>%
  group_by(source) %>%
  mutate(avg_log2FC = -avg_log2FC) %>%
  filter(avg_log2FC > 0) %>%
  slice_max(avg_log2FC, n = 10)
print(all, n =100)

avg <- AverageExpression(
  s_sub,
  features = unique(all$gene),
  group.by = "Monaco_celltype_level_2__cloneSize"
)

m = as.matrix(avg$RNA)[unique(all$gene), , drop = FALSE]


filename = '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Monaco_celltype_level_2__T_cells__cloneSize__Hyperexpanded_v_Single__diff_exp_heatmap.pdf'
pdf(filename, height = nrow(m)*0.3, width = ncol(m)*0.5)
pheatmap(
  m,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = 'white'
  # color = colorRampPalette(c("navy", "white", "firebrick3"))(100)
)
dev.off()



s = qread('output/22q_5prime_V3.1/results/annotation/objects/22q_5prime_V3.1__Seurat_AllMetadata.qs')

files <- list.files("output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_3/tables", full.names = TRUE)

subset_list <- files[grepl("CH22_v_Control", files, fixed = TRUE)]

# dput(levels(s@meta.data$Monaco_celltype_level_3))

cells = gsub(' ', '_', c("Terminal effector CD8 T cells", "Central memory CD8 T cells", 
"Naive CD8 T cells", "Effector memory CD8 T cells", "MAIT cells", 
"Naive CD4 T cells", "Memory CD4 T cells", "Terminal effector CD4 T cells", 
"Follicular helper T cells", "T regulatory cells", "Vd2 gd T cells", 
"Non-Vd2 gd T cells")
)

matches <- map(cells, ~ subset_list[str_detect(subset_list, fixed(.x))])
names(matches) <- cells

input = unique(unlist(unname(matches)))
# input = subset_list

combined <- map_dfr(input, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})

all = combined %>%
  filter(p_val_adj < 0.05) %>%
  filter(pct.1 > 0.25 | pct.2 > 0.25) %>%
  arrange(desc(abs(avg_log2FC))) %>%
  group_by(source) %>%
  mutate(avg_log2FC = -avg_log2FC) %>%
  filter(avg_log2FC > 0) %>%
  slice_max(avg_log2FC, n = 10)
print(all, n = 1000)

s@meta.data$Monaco_celltype_level_3__Full_Condition = paste0(s@meta.data$Monaco_celltype_level_3, '__', s@meta.data$Full_Condition)
avg = AverageExpression(
  s,
  features = unique(all$gene),
  group.by = "Monaco_celltype_level_3__Full_Condition"
)

m = as.matrix(avg$RNA)[unique(all$gene), , drop = FALSE]
m = m[, colnames(m) %in% paste0(gsub('_', ' ', cells), '--', unique(s@meta.data$Full_Condition))]

library(pheatmap)
filename = '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Full_Condition__CH22_v_Control__Monaco_celltype_level_3__T_cells__diff_exp_heatmap.pdf'
pdf(filename, height = nrow(m)*0.2, width = ncol(m)*0.6)
pheatmap(
  m,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = 'white'
  # color = colorRampPalette(c("navy", "white", "firebrick3"))(100)
)
dev.off()




files <- list.files("output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_ALL/Full_Condition__Monaco_celltype_level_1/tables", full.names = TRUE)

subset_list <- files[grepl("CH22_+_Psychosis_v_CH22", files, fixed = TRUE)]

# dput(levels(s@meta.data$Monaco_celltype_level_3))

cells = gsub(' ', '_', c("Terminal effector CD8 T cells", "Central memory CD8 T cells", 
"Naive CD8 T cells", "Effector memory CD8 T cells", "MAIT cells", 
"Naive CD4 T cells", "Memory CD4 T cells", "Terminal effector CD4 T cells", 
"Follicular helper T cells", "T regulatory cells", "Vd2 gd T cells", 
"Non-Vd2 gd T cells")
)

matches <- map(cells, ~ subset_list[str_detect(subset_list, fixed(.x))])
names(matches) <- cells

# input = unique(unlist(unname(matches)))
input = subset_list

combined <- map_dfr(input, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})


all = combined %>%
  filter(p_val_adj < 0.05) %>%
  filter(pct.1 > 0.25 | pct.2 > 0.25) %>%
  arrange(desc(abs(avg_log2FC))) %>%
  group_by(source) %>%
  mutate(avg_log2FC = -avg_log2FC) %>%
  filter(avg_log2FC > 0) %>%
  slice_max(avg_log2FC, n = 20)
print(all, n = 1000)

avg = AverageExpression(
  s,
  features = unique(all$gene),
  group.by = "Monaco_celltype_level_1"
)

m = as.matrix(avg$RNA)[unique(all$gene), , drop = FALSE]

library(pheatmap)
# filename = '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Monaco_celltype_level_3__T_cells__cloneSize__Hyperexpanded_v_Single__diff_exp_heatmap.pdf'
pdf(filename, height = nrow(m)*0.3, width = ncol(m)*0.5)
pheatmap(
  m,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = 'white'
  # color = colorRampPalette(c("navy", "white", "firebrick3"))(100)
)
dev.off()
















s = qread('output/22q_5prime_V3.1/results/annotation/objects/22q_5prime_V3.1__Seurat_AllMetadata.qs')
files <- list.files("output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_ALL/Sex__Monaco_celltype_level_1/tables", full.names = TRUE)

subset_list <- files[grepl("CH22_+_Psychosis_v_CH22", files, fixed = TRUE)]

# dput(levels(s@meta.data$Monaco_celltype_level_3))

# cells = gsub(' ', '_', c("Terminal effector CD8 T cells", "Central memory CD8 T cells", 
# "Naive CD8 T cells", "Effector memory CD8 T cells", "MAIT cells", 
# "Naive CD4 T cells", "Memory CD4 T cells", "Terminal effector CD4 T cells", 
# "Follicular helper T cells", "T regulatory cells", "Vd2 gd T cells", 
# "Non-Vd2 gd T cells")
# )

matches <- map(cells, ~ subset_list[str_detect(subset_list, fixed(.x))])
names(matches) <- cells

# input = unique(unlist(unname(matches)))
input = subset_list

combined <- map_dfr(input, function(f) {

  print(f)

  df <- read.table(f, sep = '\t', header = TRUE)

  # extract text after the last "__"
  label <- sub(".*__", "", basename(f))
  label <- gsub(".tsv", "", label)

  df$source <- label
  df
})


all = combined %>%
  filter(p_val_adj < 0.05) %>%
  filter(pct.1 > 0.25 | pct.2 > 0.25) %>%
  arrange(desc(abs(avg_log2FC))) %>%
  group_by(source) %>%
  mutate(avg_log2FC = -avg_log2FC) %>%
  filter(avg_log2FC > 0) %>%
  slice_max(avg_log2FC, n = 20)
print(all, n = 1000)

avg = AverageExpression(
  s,
  features = unique(all$gene),
  group.by = "Monaco_celltype_level_1"
)

m = as.matrix(avg$RNA)[unique(all$gene), , drop = FALSE]

library(pheatmap)
# filename = '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Monaco_celltype_level_3__T_cells__cloneSize__Hyperexpanded_v_Single__diff_exp_heatmap.pdf'
pdf(filename, height = nrow(m)*0.3, width = ncol(m)*0.5)
pheatmap(
  m,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = 'white'
  # color = colorRampPalette(c("navy", "white", "firebrick3"))(100)
)
dev.off()