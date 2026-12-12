args = commandArgs(trailingOnly = TRUE)

# Set variables
# ---------------------------------------------------------------------------------------------
seurat_infile = ''
proj_name = ''
# cytokine_list = ''
# ---------------------------------------------------------------------------------------------

# DEBUGGING
seurat_infile = 'snakemake/results/22q_5prime_V3/annotate_seurat/objects/22q_5prime_V3_AnnotatedSeurat.qs'
proj_name = '22q_5prime'

# Get arguments
# ---------------------------------------------------------------------------------------------
nargs = 2
if (length(args) == nargs) {
  seurat_infile = args[1]
  proj_name = args[2]
#   cytokine_list = args[3]
} else if (length(args) != nargs) {
    stop(paste(nargs, ' REQUIRED,', length(args), 'SUPPLIED'), call. = FALSE)
}
# ---------------------------------------------------------------------------------------------

# PACKAGES
# ############################################################################################
# Utility
library(tidyverse)
library(xlsx)
library(mgsub)
library(gridExtra)
library(hdf5r)
library(qs)

# Analysis
library(Seurat)
library(scCustomize)
library(speckle)
library(rstatix)
library(ggstatsplot)

# Viz
# remotes::install_github("pwwang/scplotter")
library(scplotter)
library(RColorBrewer)
library(ggplot2)
library(cowplot)
library(scales)
library(ggraph)
library(ggpubr)
# ############################################################################################


outdir_base = paste0('snakemake/results/', proj_name, '/composition/')
dir.create(outdir_base, recursive = TRUE, showWarnings = FALSE)



# FUNCTIONS
# ############################################################################################
# Plotting a PDF and PNG
# --------------------------------------------------------------------------------------------
plot_pdf_and_png = function(
  plot,
  filename,
  width,
  height
  )
{
  pdf(file = paste0(filename, '.pdf'), width = width, height = height)
  print(plot)
  dev.off()

  png(file = paste0(filename, '.png'), width = width, height = height, res = 600, unit = 'in')
  print(plot)
  dev.off()
}


# FUNCTION FOR RUNNING PROPELLER
# -------------------------------------------------------------------------------------------------------------
run_propeller = function(seu, anno.col, id.col, var.col, analysis.name) {

  cell_info = seu@meta.data %>%
    dplyr::select({{ anno.col }}, {{ id.col }}, {{ var.col }})

  # Run propeller
  res = propeller(
    clusters = cell_info[, anno.col],
    sample = cell_info[, id.col],
    group = cell_info[, var.col]
  )

  outdir = paste0(outdir_base, 'speckle/')
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  write.table(
    x = res,
    file = paste0(outdir, proj_name, '_CellCompositionTest_speckle_', analysis.name, '.csv'),
    sep = ',',
    quote = FALSE,
    row.names = FALSE
  )

}
# -------------------------------------------------------------------------------------------------------------

# BOXPLOT OF NUMBER OF CELLS FOR ALL CELLTYPES
# -------------------------------------------------------------------------------------------------------------
make_boxplot_cellnum_all = function(pivot_tbl, fill_col, plot_title, pal) {
  plot = ggplot(pivot_tbl, aes(x = name, y = value, fill = .data[[fill_col]])) +
    geom_boxplot(outlier.size = 0.1) +
    scale_fill_manual(values = pal) +
    ggtitle(paste0(plot_title)) +
    xlab("Cell type") +
    ylab("Number of cells") +
    theme(axis.text.x = element_text(size = 11, margin = unit(c(2, 0, 3, 0), "mm")),
          axis.text.y = element_text(size = 12),
          axis.title.x = element_text(size = 17, face = 'bold'),
          axis.title.y = element_text(size = 17, face = 'bold')) +
    scale_x_discrete(labels = function(x) str_wrap(x, width = 15)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0.95, face = 'bold'),
          plot.title = element_text(hjust = 0.5),
          plot.margin = margin(1,1,1,1, "cm"),
          plot.background = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.background = element_rect(fill = "#f6f6f6")) +
    scale_x_discrete(labels = label_wrap(100))
}
# -------------------------------------------------------------------------------------------------------------

# BOXPLOT OF PROPORTION OF CELLS FOR ALL CELLTYPES
# -------------------------------------------------------------------------------------------------------------
make_boxplot_cellprop_all = function(pivot_tbl, fill_col, plot_title, pal) {
  plot = ggplot(pivot_tbl, aes(x = name, y = value, fill = .data[[fill_col]])) +
    geom_boxplot(outlier.size = 0.1) +
    scale_fill_manual(values = pal) +
    ggtitle(paste0(plot_title)) +
    xlab("Cell type") +
    ylab("Percent of cells (%)") +
    theme(axis.text.x = element_text(size = 11, margin = unit(c(2, 0, 3, 0), "mm")),
          axis.text.y = element_text(size = 12),
          axis.title.x = element_text(size = 17, face = 'bold'),
          axis.title.y = element_text(size = 17, face = 'bold')) +
    scale_x_discrete(labels = function(x) str_wrap(x, width = 15)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0.95, face = 'bold'),
          plot.title = element_text(hjust = 0.5),
          plot.margin = margin(1,1,1,1, "cm"),
          plot.background = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.background = element_rect(fill = "#f6f6f6")) +
    scale_x_discrete(labels = label_wrap(100))
}
# -------------------------------------------------------------------------------------------------------------

# FUNCTIONS FOR MAKING TABLES AND PLOTTING
# -------------------------------------------------------------------------------------------------------------
AllCellTypeNumberPlots = function(seurat.obj, group.1, group.2, meta.var, anno.name, analysis.name, pal, w, h) {

  outdir = paste0(outdir_base, '/', anno.name, '/', 'num/')
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  datadir = paste0(outdir_base, 'speckle/')

  pvals = read.table(
    paste0(datadir, proj_name, '_CellCompositionTest_speckle_', analysis.name, '.csv'),
    sep = ',', header = TRUE) %>%
    dplyr::rename(name = BaselineProp.clusters) %>%
    mutate(
      group1 = gsub('PropMean.', '', colnames(.)[4]),
      group2 = gsub('PropMean.', '', colnames(.)[3])) %>%
    dplyr::select(c(1, 9, 10, 8)) %>%
    tibble() %>%
    mutate(
      .y. = 'value')

  meta.by.id = seurat.obj@meta.data %>%
    dplyr::select({{group.2}}, {{meta.var}}) %>%
    remove_rownames() %>%
    distinct()

  # Values to plot
  tbl = table(
    get(group.1, seurat.obj@meta.data),
    get(group.2, seurat.obj@meta.data)) %>%
    as.data.frame.matrix() %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column('id') %>%
    left_join(meta.by.id, by = join_by('id' == {{group.2}}))
  
  cell.types = get(group.1, seurat.obj@meta.data) %>% unique()
  
  tbl.pivot = tbl %>%
    pivot_longer(cols = cell.types)

  tbl.pivot$name = factor(
    tbl.pivot$name,
    levels = rev(levels(seurat.obj@meta.data[, group.1])))

  # ggplot2 boxplot -----------------
  # ---------------------------------
  plot_pdf_and_png(
    make_boxplot_cellnum_all(tbl.pivot, meta.var, analysis.name, pal),
    paste0(outdir, proj_name, '_BoxPlot_CellTypeNumber_', analysis.name),
    h = h, w = w)
  # ----------------------------------

  # ggpubr boxplot with sig vals -----
  # ----------------------------------
  stat.test <- tbl.pivot %>%
    group_by(name) %>%
    t_test(formula = as.formula(paste("value ~", meta.var))) %>%
    # adjust_pvalue(method = "bonferroni") %>%
    # rstatix::add_significance("p.adj") 
    left_join(pvals %>% select(name, FDR), by = 'name')
    
  # get rstatix object
  stat.test <- stat.test %>%
    add_xy_position(x = "name", dodge = 0.8) %>%
    filter(FDR < 0.05) %>%
    mutate(FDR = round(FDR, 3))

  bxp <- ggboxplot(
    tbl.pivot, x = "name", y = "value", 
    color = meta.var,
    palette = pal,
    legend = 'right',
    ylab = 'Number of cells',
    xlab = 'Cell type',
    outlier.size = 0.1
    ) + 
    stat_pvalue_manual(
      stat.test,
      label = "FDR",
      tip.length = 0.01,
      step.increase = 0.05
    ) +
    theme(
      plot.margin = unit(c(0.2, 0.2, 0.2, 0.8), "cm"),
      axis.text.x = element_text(size = 12, angle = 45, hjust = 1)
    )
  
  plot_pdf_and_png(
    bxp,
    paste0(outdir, proj_name, '_BoxPlot_CellTypeNumberSig_', analysis.name),
    h = h, w = w)
  # ----------------------------------  

}
# -------------------------------------------------------------------------------------------------------------

# -------------------------------------------------------------------------------------------------------------
AllCellTypePropPlots = function(seurat.obj, group.1, group.2, meta.var, anno.name, analysis.name, pal, w, h) {

  outdir = paste0(outdir_base, '/', anno.name, '/', 'prop/')
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  datadir = paste0(outdir_base, 'speckle/')
  
  pvals = read.table(
    paste0(datadir, proj_name, '_CellCompositionTest_speckle_', analysis.name, '.csv'),
    sep = ',', header = TRUE) %>%
    dplyr::rename(name = BaselineProp.clusters) %>%
    mutate(
      group1 = gsub('PropMean.', '', colnames(.)[4]),
      group2 = gsub('PropMean.', '', colnames(.)[3])) %>%
    dplyr::select(c(1, 9, 10, 8)) %>%
    tibble() %>%
    mutate(
      .y. = 'value')

  meta.by.id = seurat.obj@meta.data %>%
    dplyr::select({{group.2}}, {{meta.var}}) %>%
    remove_rownames() %>%
    distinct()

  # Values to plot
  tbl = table(
    get(group.1, seurat.obj@meta.data),
    get(group.2, seurat.obj@meta.data)) %>%
    as.data.frame.matrix() %>%
    t() %>%
    as.data.frame() %>%
    # https://stackoverflow.com/questions/55816037/divide-each-row-by-its-sum
    mutate(across(where(is.numeric)) / rowSums(across(where(is.numeric))) * 100) %>%
    rownames_to_column('id') %>%
    left_join(meta.by.id, by = join_by('id' == {{group.2}}))
  
  cell.types = get(group.1, seurat.obj@meta.data) %>% unique()
  
  tbl.pivot = tbl %>%
    pivot_longer(cols = cell.types)

  tbl.pivot$name = factor(
    tbl.pivot$name,
    levels = rev(levels(seurat.obj@meta.data[, group.1])))

  plot_pdf_and_png(
    print(make_boxplot_cellnum_all(tbl.pivot, meta.var, analysis.name, pal)),
    paste0(outdir, proj_name, '_BoxPlot_CellTypeProportion_', analysis.name),
    h = h, w = w)

  # ggpubr boxplot with sig vals -----
  # ----------------------------------
  stat.test <- tbl.pivot %>%
    group_by(name) %>%
    t_test(formula = as.formula(paste("value ~", meta.var))) %>%
    # adjust_pvalue(method = "bonferroni") %>%
    # rstatix::add_significance("p.adj") 
    left_join(pvals %>% select(name, FDR), by = 'name')
    
  # get rstatix object
  stat.test <- stat.test %>%
    add_xy_position(x = "name", dodge = 0.8) %>%
    filter(FDR < 0.05) %>%
    mutate(FDR = round(FDR, 3))

  bxp <- ggboxplot(
    tbl.pivot, x = "name", y = "value", 
    color = meta.var,
    palette = pal,
    legend = 'right',
    ylab = 'Percentage of cells (%)',
    xlab = 'Cell type',
    outlier.size = 0.1
    ) + 
    stat_pvalue_manual(
      stat.test,
      label = "FDR",
      tip.length = 0.01,
      step.increase = 0.05
    ) +
    theme(
      plot.margin = unit(c(0.2, 0.2, 0.2, 1.5), "cm"),
      axis.text.x = element_text(size = 12, angle = 40, hjust = 1),
      legend.text = element_text(size = 12),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12)

    )
  
  plot_pdf_and_png(
    bxp,
    paste0(outdir, proj_name, '_BoxPlot_CellTypeProportionSig_', analysis.name),
    h = h, w = w
  )
  # ----------------------------------  

}
# --------------------------------------------------------------------------------------------

run_wilcox_sc = function(seu, anno, sample.id, group, group.list) {

  outdir = paste0(outdir_base, 'wilcox/')
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  #### Wilcoxon test ###########################################################
  #### cell number by cell type by group
  seu$sample_category = paste0(seu@meta.data[, sample.id], ":", seu@meta.data[, group])
  sample_cells = data.frame(
    table( 
      "anno" = seu@meta.data[, anno],
      "sample_category" = seu@meta.data[, 'sample_category']
    )
  )

  total_by_sample = aggregate(
    sample_cells$Freq,
    list(sample_cells$sample_category),
    FUN = sum
  )
  colnames(total_by_sample) = c("sample_category", "Total")

  sample_cells$Frac = 0

  for (i in total_by_sample$sample_category) {
    sample_cells[which(sample_cells$sample_category == i), "Frac"] = 100 * sample_cells[which(sample_cells$sample_category == i), "Freq"] / total_by_sample[which(total_by_sample$sample_category == i), "Total"]
  }

  sample_cells[c('sample', 'category')] = str_split_fixed(sample_cells$sample_category, ':', 2)
  sample_cells$anno_sample <- paste0(sample_cells$anno, ":", sample_cells$sample)
  sample_cells$sample = as.factor(sample_cells$sample)
  sample_cells$anno = as.factor(sample_cells$anno)
  sample_cells$category = factor(sample_cells$category, levels = group.list)

  write.table(
    sample_cells,
    file = paste0(outdir, proj_name, '_', 'Proportions_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.csv'),
    quote = FALSE, sep = ',', row.names = FALSE
  )

  write.table(
    sample_cells,
    file = paste0(outdir, proj_name, '_', 'Proportions_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.tsv'),
    quote = FALSE, sep = '\t', row.names = FALSE
  )

  #### Boxplot
  ggplot(sample_cells, aes(x = anno, y = Frac, fill = category)) + 
    geom_boxplot(outlier.shape = NA) +
    theme_bw() + 
    theme(axis.text.x = element_text(vjust = 1, hjust = 0.95, angle = 45))

  #### Wilcoxon (2 groups)
  wilcox_res = data.frame(
    cell_type = character(),
    group1 = character(), 
    group2 = character(),
    n1 = numeric(),
    n2 = numeric(),
    statistic = numeric(),
    pvalue = numeric()
  )

  #### Wilcoxon (2 groups)
  ttest_res = data.frame(
    cell_type = character(),
    group1 = character(), 
    group2 = character(),
    n1 = numeric(),
    n2 = numeric(),
    statistic = numeric(),
    pvalue = numeric()
  )

  cell_types = levels(sample_cells$anno)
  groups = levels(sample_cells$category)
  for (cell_type in cell_types) {

    print(cell_type)

    target <- sample_cells[which(sample_cells$anno == cell_type & (sample_cells$category == groups[2] | sample_cells$category == groups[1])),]

    res = wilcox_test(Freq ~ category, data = target, p.adjust.method = "BH")
    # print(res)

    res = res %>%
      rename('var' = '.y.', pvalue = p) %>%
      mutate(cell_type = cell_type) %>%
      dplyr::select(cell_type, group1, group2, n1, n2, statistic, pvalue)

    wilcox_res = rbind(wilcox_res, res)

    res = t_test(Freq ~ category, data = target, p.adjust.method = "none")

    res = res %>%
      rename('var' = '.y.', pvalue = p) %>%
      mutate(cell_type = cell_type) %>%
      dplyr::select(cell_type, group1, group2, n1, n2, statistic, pvalue)

    ttest_res = rbind(ttest_res, res)
    # print(res)

  }

  wilcox_res$padj = p.adjust(wilcox_res$pvalue, method = "BH")

  ttest_res$padj = p.adjust(ttest_res$pvalue, method = "BH")

  write.table(
    wilcox_res,
    file = paste0(outdir, proj_name, '_', 'WilcoxRankSumResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.csv'),
    quote = FALSE, sep = ',', row.names = FALSE
  )
  
  write.table(
    wilcox_res,
    file = paste0(outdir, proj_name, '_', 'WilcoxRankSumResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.tsv'),
    quote = FALSE, sep = '\t', row.names = FALSE
  )

  write.table(
    ttest_res,
    file = paste0(outdir, proj_name, '_', 'TtestResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.csv'),
    quote = FALSE, sep = ',', row.names = FALSE
  )
  
  write.table(
    ttest_res,
    file = paste0(outdir, proj_name, '_', 'TtestResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.tsv'),
    quote = FALSE, sep = '\t', row.names = FALSE
  )
}
# ############################################################################################

# MAIN
# ############################################################################################
# Load in annotated object
message('Load Seurat object.')
seu = qread(
    file = seurat_infile
)

seu_22q = subset(
  seu,
   subset = Full_Condition %in% c('CH22', 'CH22 + Psychosis')
)

###############################################################################
###################### CH22 VERSUS CONTROL ####################################
###############################################################################
# Monaco_labels
# -----------------------------------------------------------------------------
run_propeller(
  seu,
  'Monaco_labels',
  'clin.ID',
  'Condition',
  'MonacoLabels__CH22_v_Control__Condition'
)

AllCellTypeNumberPlots(
  seu,
  group.1 = 'Monaco_labels',
  group.2 = 'clin.ID',
  meta.var = 'Condition',
  anno.name = 'MonacoLabels',
  analysis.name = 'MonacoLabels__CH22_v_Control__Condition',
  pal = c('#979797', '#633fdc'),
  w = 14, h = 10)

AllCellTypePropPlots(
  seu,
  group.1 = 'Monaco_labels',
  group.2 = 'clin.ID',
  meta.var = 'Condition',
  anno.name = 'MonacoLabels',
  analysis.name = 'MonacoLabels__CH22_v_Control__Condition',
  pal = c('#979797', '#633fdc'),
  w = 10, h = 6)
# -----------------------------------------------------------------------------

# Monaco_labels_grouped
# -----------------------------------------------------------------------------
run_propeller(
  seu,
  'Monaco_labels_grouped',
  'clin.ID',
  'Condition',
  'MonacoLabelsGrouped__CH22_v_Control__Condition'
)

AllCellTypeNumberPlots(
  seu,
  group.1 = 'Monaco_labels_grouped',
  group.2 = 'clin.ID',
  meta.var = 'Condition',
  anno.name = 'MonacoLabelsGroup',
  analysis.name = 'MonacoLabelsGrouped__CH22_v_Control__Condition',
  pal = c('#979797', '#633fdc'),
  w = 8, h = 8)

AllCellTypePropPlots(
  seu,
  group.1 = 'Monaco_labels_grouped',
  group.2 = 'clin.ID',
  meta.var = 'Condition',
  anno.name = 'MonacoLabelsGroup',
  analysis.name = 'MonacoLabelsGrouped__CH22_v_Control__Condition',
  pal = c('#979797', '#633fdc'),
  w = 8.5, h = 6)
# -----------------------------------------------------------------------------

# Monaco_labels_broad
# -----------------------------------------------------------------------------
run_propeller(
  seu,
  'Monaco_labels_broad',
  'clin.ID',
  'Condition',
  'MonacoLabelsBroad__CH22_v_Control__Condition'
)

AllCellTypeNumberPlots(
  seu,
  group.1 = 'Monaco_labels_broad',
  group.2 = 'clin.ID',
  meta.var = 'Condition',
  anno.name = 'MonacoLabelsBroad',
  analysis.name = 'MonacoLabelsBroad__CH22_v_Control__Condition',
  pal = c('#979797', '#633fdc'),
  w = 8, h = 8)

AllCellTypePropPlots(
  seu,
  group.1 = 'Monaco_labels_broad',
  group.2 = 'clin.ID',
  meta.var = 'Condition',
  anno.name = 'MonacoLabelsBroad',
  analysis.name = 'MonacoLabelsBroad__CH22_v_Control__Condition',
  pal = c('#979797', '#633fdc'),
  w = 5, h = 4)
# -----------------------------------------------------------------------------
###############################################################################
###############################################################################


###############################################################################
###################### CH22+psychosis VERSUS CH22 #############################
###############################################################################
# Monaco_labels
# -----------------------------------------------------------------------------
run_propeller(
  seu_22q,
  'Monaco_labels',
  'clin.ID',
  'Full_Condition',
  'MonacoLabels__CH22+psychosis_v_CH22-psychosis__Condition'
)

AllCellTypeNumberPlots(
  seu_22q,
  group.1 = 'Monaco_labels',
  group.2 = 'clin.ID',
  meta.var = 'Full_Condition',
  anno.name = 'MonacoLabels',
  analysis.name = 'MonacoLabels__CH22+psychosis_v_CH22-psychosis__Condition',
  pal = c('#093ec7', '#df4573'),
  w = 11, h = 6)

AllCellTypePropPlots(
  seu_22q,
  group.1 = 'Monaco_labels',
  group.2 = 'clin.ID',
  meta.var = 'Full_Condition',
  anno.name = 'MonacoLabels',
  analysis.name = 'MonacoLabels__CH22+psychosis_v_CH22-psychosis__Condition',
  pal = c('#093ec7', '#df4573'),
  w = 11, h = 6)
# -----------------------------------------------------------------------------

# Monaco_labels
# -----------------------------------------------------------------------------
run_propeller(
  seu_22q,
  'Monaco_labels_grouped',
  'clin.ID',
  'Full_Condition',
  'MonacoLabelsGrouped__CH22+psychosis_v_CH22-psychosis__Full_Condition'
)

AllCellTypeNumberPlots(
  seu_22q,
  group.1 = 'Monaco_labels_grouped',
  group.2 = 'clin.ID',
  meta.var = 'Full_Condition',
  anno.name = 'MonacoLabelsGrouped',
  analysis.name = 'MonacoLabelsGrouped__CH22+psychosis_v_CH22-psychosis__Full_Condition',
  pal = c('#093ec7', '#df4573'),
  w = 11, h = 6)

AllCellTypePropPlots(
  seu_22q,
  group.1 = 'Monaco_labels_grouped',
  group.2 = 'clin.ID',
  meta.var = 'Full_Condition',
  anno.name = 'MonacoLabelsGrouped',
  analysis.name = 'MonacoLabelsGrouped__CH22+psychosis_v_CH22-psychosis__Full_Condition',
  pal = c('#093ec7', '#df4573'),
  w = 11, h = 6)
# -----------------------------------------------------------------------------

# Monaco_labels_broad
# -----------------------------------------------------------------------------
run_propeller(
  seu_22q,
  'Monaco_labels_broad',
  'clin.ID',
  'Full_Condition',
  'MonacoLabelsBroad__CH22+psychosis_v_CH22-psychosis__Condition'
)

AllCellTypeNumberPlots(
  seu_22q,
  group.1 = 'Monaco_labels_broad',
  group.2 = 'clin.ID',
  meta.var = 'Full_Condition',
  anno.name = 'MonacoLabelsBroad',
  analysis.name = 'MonacoLabelsBroad__CH22+psychosis_v_CH22-psychosis__Condition',
  pal = c('#093ec7', '#df4573'),
  w = 6, h = 4)

AllCellTypePropPlots(
  seu_22q,
  group.1 = 'Monaco_labels_broad',
  group.2 = 'clin.ID',
  meta.var = 'Full_Condition',
  anno.name = 'MonacoLabelsBroad',
  analysis.name = 'MonacoLabelsBroad__CH22+psychosis_v_CH22-psychosis__Condition',
  pal = c('#093ec7', '#df4573'),
  w = 6, h = 4)

# -----------------------------------------------------------------------------
# #############################################################################
# #############################################################################










run_wilcox_sc(
  seu = seu,
  anno = 'Monaco_labels_broad',
  sample.id = 'clin.ID',
  group = 'Condition',
  group.list = c('Control', 'CH22')
)

run_wilcox_sc(
  seu = seu,
  anno = 'Monaco_labels',
  sample.id = 'clin.ID',
  group = 'Condition',
  group.list = c('Control', 'CH22')
)

run_wilcox_sc(
  seu = seu,
  anno = 'Monaco_labels_grouped',
  sample.id = 'clin.ID',
  group = 'Condition',
  group.list = c('Control', 'CH22')
)

run_wilcox_sc(
  seu = seu_22q,
  anno = 'Monaco_labels_broad',
  sample.id = 'clin.ID',
  group = 'Full_Condition',
  group.list = c('CH22', 'CH22 + Psychosis')
)

run_wilcox_sc(
  seu = seu_22q,
  anno = 'Monaco_labels',
  sample.id = 'clin.ID',
  group = 'Full_Condition',
  group.list = c('CH22', 'CH22 + Psychosis')
)

run_wilcox_sc(
  seu = seu_22q,
  anno = 'Monaco_labels_grouped',
  sample.id = 'clin.ID',
  group = 'Full_Condition',
  group.list = c('CH22', 'CH22 + Psychosis')
)
