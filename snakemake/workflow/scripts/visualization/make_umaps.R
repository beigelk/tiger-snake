args = commandArgs(trailingOnly = TRUE)

# Set variables
# ---------------------------------------------------------------------------------------------
seurat_infile = ''
proj_name = ''
umap_1 = ''
# ---------------------------------------------------------------------------------------------

# DEBUGGING
seurat_infile = 'snakemake/results/22q_5prime_V3/annotate_seurat/objects/22q_5prime_V3_AnnotatedSeurat.qs'
proj_name = '22q_5prime'
umap_1 = 'testing/umap1'

# Get arguments
# ---------------------------------------------------------------------------------------------
# nargs = 3
# if (length(args) == nargs) {
#   seurat_infile = args[1]
#   proj_name = args[2]
#   umap_1 = args[3]
# } else if (length(args) != nargs) {
#     stop(paste(nargs, ' REQUIRED,', length(args), 'SUPPLIED'), call. = FALSE)
# }
# ---------------------------------------------------------------------------------------------

# PACKAGES
# ############################################################################################
# Utility
library(tidyverse)
library(qs)

# Analsysis
library(Seurat)
library(speckle)

# Viz
# remotes::install_github("pwwang/scplotter")
library(scplotter)
library(RColorBrewer)
# ############################################################################################


# FUNCTIONS
# ############################################################################################
# ---------------------------------------------------------------------------------------------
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
# ---------------------------------------------------------------------------------------------

# Run propeller to get proportions
# ---------------------------------------------------------------------------------------------
run_propeller = function(
  cell_info,
  cluster.col,
  id.col,
  group.col
  )
{
  # Get the cell type proportions using speckle::propeller()
  prop_res = propeller(
    clusters = cell_info[, cluster.col],
    sample = cell_info[, id.col],
    group = cell_info[, group.col]
  )
  
  return(prop_res)
}
# ---------------------------------------------------------------------------------------------

# Plot UMAPS with scplotter
# ---------------------------------------------------------------------------------------------
# Plotting with scplotter to make publication-ready plots
plot_umaps = function(
  seu,
  cluster.col,
  id.col,
  group.col,
  plot.name,
  group1,
  group2,
  lab.dist,
  palette.cols
  )
{
  # # Get the cell type proportions using speckle::propeller()
  # cell_info = seu@meta.data
  # prop_res = run_propeller(cell_info, cluster.col, id.col, group.col)

  # # Add to the Seurat obect
  # prop_res_pivot = prop_res %>%
  #   select(1, 3, 4) %>%
  #   pivot_longer(cols = colnames(prop_res)[grep('^PropMean', colnames(prop_res))]) %>%
  #   dplyr::rename(Condition = 'name', Proportion = 'value', Celltype = 'BaselineProp.clusters') %>%
  #   mutate(Condition = gsub('\\.', ' ', gsub('PropMean.', '', Condition))) %>%
  #   unite('Condition_Celltype', c(Condition, Celltype), remove = FALSE)

  # props = cell_info %>%
  #   dplyr::select(group.col, cluster.col) %>%
  #   dplyr::rename(Condition = 'Condition', Celltype = cluster.col) %>%
  #   unite('Condition_Celltype', all_of(c('Condition', 'Celltype')), remove = FALSE) %>%
  #   left_join(prop_res_pivot, by = join_by('Condition_Celltype', 'Condition', 'Celltype')) %>%
  #   mutate(Proportion_Percent = round(Proportion * 100)) %>%
  #   unite('Condition_Celltype_Prop', all_of(c('Condition_Celltype', 'Proportion_Percent')), sep = '\n', remove = FALSE)

  # props_plot = props %>%
  #   dplyr::rename(Condition = !!sym(group.col)) %>%
  #   dplyr::select(Condition, Celltype, Proportion_Percent) %>%
  #   distinct()
  # print(props_plot)
  
  # seu@meta.data$Proportion_Percent = props$Proportion_Percent
  # seu@meta.data$Celltype = props$Celltype
  # seu@meta.data$Condition = props$Condition
  # seu@meta.data$Condition_Celltype = props$Condition_Celltype
  # seu@meta.data$Condition_Celltype_Prop = props$Condition_Celltype_Prop

  # seu@meta.data$Celltype = factor(
  #   seu@meta.data$Celltype,
  #   levels = rev(levels(seu@meta.data$Celltype))
  # )

  seu@meta.data[, cluster.col] = factor(
    seu@meta.data[, cluster.col],
    levels = rev(levels(seu@meta.data[, cluster.col]))
  )


  # seu_group1 = subset(seu, subset = Condition == group1)
  # seu_group2 = subset(seu, subset = Condition == group2)
  seu_group1 = subset(seu, subset = Full_Condition == group1)
  seu_group2 = subset(seu, subset = Full_Condition == group2)


  # palette.cols = c(brewer.pal(n = 12, name = "Paired"))#[c(2, 3, 4, 7, 8, 6, 10, 12)]
  # palette.cols = c(brewer.pal(n = 12, name = "Paired"))[c(2, 3, 4, 7, 8, 6, 10, 12)]
  p1 = CellDimPlot(seu_group1,
        split.by = group.col, group_by = cluster.col,
        # split.by = 'Condition', group_by = 'Celltype',
        # label = TRUE, label_size = 4, pt_size = 0.5, label_insitu = FALSE, label_bg_r = 0.15, label_repel = TRUE,
        palcolor = palette.cols,
        title = group1,
        # raster = FALSE
        raster_dpi = 600
      ) +
    theme(
      # strip.text.x = element_text(size = 30, face = "bold"),
      plot.title = element_text(size = 14, face = 'bold'),
      plot.subtitle = element_text(size = 12),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 10)
      ) +
      guides(
        color = guide_legend(ncol = 1)
      ) +
      labs(color = "Cell type") +
      NoLegend()

  p2 = CellDimPlot(seu_group2,
        split.by = group.col, group_by = cluster.col,
        # split.by = 'Condition', group_by = 'Celltype',
        # label = TRUE, label_size = 4, pt_size = 0.5, label_insitu = FALSE, label_bg_r = 0.15, label_repel = TRUE,
        palcolor = palette.cols,
        title = group2,
        # raster = FALSE
        raster_dpi = 600
      ) +
    theme(
      # strip.text.x = element_text(size = 30, face = "bold"),
      plot.title = element_text(size = 14, face = 'bold'),
      plot.subtitle = element_text(size = 12),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 10)
      ) +
      guides(
        color = guide_legend(ncol = 1)
      ) +
      labs(color = "Cell type")

  # p1 = fix_umap(p1, props_plot %>% filter(Condition == group1), lab.dist)
  # p2 = fix_umap(p2, props_plot %>% filter(Condition == group2), lab.dist)

  p_combo = p1 + p2
  plot_pdf_and_png(
    plot = p_combo,
    filename = paste0(plot.name),
    height = 5,
    width = 12
  )

}

fix_umap = function(
  umap.plot,
  custom.label.tab,
  lab.dist
  )
{
  umap.data = ggplot_build(umap.plot)

  # Extract the data for labels
  label.data = umap.data$data[[2]]  # This usually contains the label positions

  # Filter out the rows that contain labels
  label.coords = label.data[label.data$label != "", c("x", "y", "label")]

  custom.labels = label.coords %>%
    left_join(custom.label.tab, by = join_by('label' == 'Celltype')) %>%
    pull(Proportion_Percent)

  additional.text = data.frame(
      x = label.coords$x,  # adjust x position as needed
      y = label.coords$y - lab.dist,  # adjust y position as needed
      label = paste0(custom.labels, '%') 
  )

  final.plot = umap.plot +
      geom_text(data = additional.text, aes(x = x, y = y, label = label), 
                color = 'black', fontface = 'bold', size = 4)

  return(final.plot)
}
# ############################################################################################

# MAIN
# ############################################################################################
# Load in annotated object
# ------------------------------------------------------------------------------
print('Load Seurat object.')
seu = qread(
    file = seurat_infile
)
# ------------------------------------------------------------------------------

# Make UMAPS
# ------------------------------------------------------------------------------
# color.pal = scales::viridis_pal(option = 'turbo')(8)
n.cluster = seu@meta.data[, 'Monaco_labels'] %>% unique() %>% length()
# color.pal = c(brewer.pal(n = 12, name = "Paired")[c(1)], '#468CB2', brewer.pal(n = 12, name = "Paired"))
color.pal = c(brewer.pal(n = 12, name = "Paired"))
plot_umaps(
  seu = seu,
  cluster.col = 'Monaco_labels',
  id.col = 'Full_ID',
  group.col = 'Condition',
  plot.name = umap_1,
  group1 = 'Control',
  group2 = 'CH22',
  lab.dist = 0.7,
  palette.cols = color.pal
)

plot_umaps(
  seu = seu,
  cluster.col = 'Monaco_labels',
  id.col = 'Full_ID',
  group.col = 'Full_Condition',
  plot.name = umap_1,
  group1 = 'CH22',
  group2 = 'CH22 + Psychosis',
  lab.dist = 0.7,
  palette.cols = color.pal
)

# BROAD
n.cluster = seu@meta.data[, 'Monaco_labels_broad'] %>% unique() %>% length()
color.pal = c(brewer.pal(n = 12, name = "Paired")[c(1)], '#468CB2', brewer.pal(n = 12, name = "Paired")[c(3:12)])
plot_umaps(
  seu = seu,
  cluster.col = 'Monaco_labels_broad',
  id.col = 'Full_ID',
  group.col = 'Condition',
  plot.name = umap_1,
  group1 = 'Control',
  group2 = 'CH22',
  lab.dist = 0.7,
  palette.cols = color.pal[c(1, 2, 7, 8, 9)]
)

plot_umaps(
  seu = seu_22q,
  cluster.col = 'Monaco_labels_broad',
  id.col = 'Full_ID',
  group.col = 'Full_Condition',
  plot.name = 'UMAP_22q_Monaco_labels_broad',
  group1 = 'CH22',
  group2 = 'CH22 + Psychosis',
  lab.dist = 0.7,
  palette.cols = c(brewer.pal(n = 12, name = "Paired"))[c(2, 3, 4, 7, 8, 6, 10, 12)]
)
# ------------------------------------------------------------------------------
