# Dotplot — Add CD8 T cells to the dotplot




















# Source functions
# ------------------------------------------------------------------------------
source('snakemake/workflow/scripts/utils/utils.R')
source('snakemake/workflow/scripts/utils/utils_seurat.R')
# ------------------------------------------------------------------------------

# epitope comparison
# Within 22q+scz, combine hyperexpanded and large clone sizes.
# Then, within the hyperexp+large cells, compare the gene expression between Self-Ag cells and CMV cells.
seurat_infile = 'output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_TCR/objects/22q_5prime_V3.1__MAIN_ANALYSIS_TCR__Seurat.qs'

# Load packages
# ------------------------------------------------------------------------------
packages = c(
  "tidyverse",
  "Seurat",
  "qs"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package %s is not installed.", pkg))
  } else {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}
# ------------------------------------------------------------------------------

# Load Seurat object
# ------------------------------------------------------------------------------
log_message(msg = sprintf('Loading Seurat file.'), level = 'INFO')
seu = qread(file = seurat_infile)
log_message(msg = sprintf('Loaded Seurat file.'), level = 'INFO')

log_message(
  msg = sprintf(
      'Seurat total number of cells: %s\n',
      ncol(seu)
  ),
  level = 'INFO'
)
# ------------------------------------------------------------------------------

# 
# ------------------------------------------------------------------------------
epitope_obj = qs::qread('output/22q_5prime_V3/results/analysis/epitope_analysis/objects/22q_5prime_V3__TCR__anno_epitopes_editdist_2.qs')
epitope_obj = subset(epitope_obj, cells = colnames(seu))
# ------------------------------------------------------------------------------

all.equal(colnames(seu), colnames(epitope_obj))
seu
epitope_obj
# 
# ------------------------------------------------------------------------------
# Add the epitope info to the main Seurat object
epitope_cols = c("TRB_Epitope.target", "TRB_Epitope.sequence", "TRB_Epitope.species", "TRB_Tissue", "TRB_Cell.type", "TRB_Database")
epitope_data = epitope_obj@meta.data %>%
    dplyr::select(all_of(epitope_cols)) %>%
    rownames_to_column('sample_barcode')

all.equal(epitope_data$sample_barcode, colnames(seu))

for (col in setdiff(colnames(epitope_data), colnames(seu@meta.data))) {

    seu = AddMetaData(
        seu,
        metadata = epitope_data[[col]],
        col.name = col
    )

}

DimPlot(seu, group.by = 'TRB_Epitope.species')

identical(names(seu$TRB_Epitope.species), names(epitope_obj$TRB_Epitope.species))
identical(seu$TRB_Epitope.species, epitope_obj$TRB_Epitope.species)
# ------------------------------------------------------------------------------

# Combine Hyperexanded and Large Clone sizes
## Within the Hyperexpanded + Large cells, compare the gene expression betwee Self-Ag cells and CMV cells.
# ------------------------------------------------------------------------------
meta = seu@meta.data
meta = meta %>%
    mutate(
        cloneSize_revised = case_when(
            cloneSize %in% c("Large (20 < X <= 100)", "Hyperexpanded (100 < X <= 565)") ~ "Large + Hyperexpanded (20 < X <= 565)",
            .default = cloneSize
        )
    )
seu = AddMetaData(
    seu,
    metadata = meta[['cloneSize_revised']],
    col.name = 'cloneSize_revised'
)
DimPlot(seu, group.by = 'cloneSize_revised')
DimPlot(seu, group.by = 'TRB_Epitope.species')
DimPlot(seu, group.by = 'TRB_Epitope.species', split.by = 'cloneSize')


table(seu@meta.data$TRB_Epitope.species, seu@meta.data$sample.name)
table(seu@meta.data$TRB_Epitope.species, seu@meta.data$cloneSize)
# ------------------------------------------------------------------------------


# ------------------------------------------------------------------------------
# Subset to keep only the Large + Hyperexpanded (20 < X <= 565)
seu_sub = subset(
    seu,
    subset = cloneSize_revised == "Large + Hyperexpanded (20 < X <= 565)"
)
DimPlot(seu_sub, group.by = 'TRB_Epitope.species', split.by = 'cloneSize')

epitope_spp = c('SelfAg', 'CMV')
conditions = levels(seu_sub@meta.data[['Full_Condition']])

meta.col = 'TRB_Epitope.species'

for (condition in conditions) {
    seu_sub_cond = subset(
        seu_sub,
        subset = Full_Condition == condition
    )

    Idents(seu_sub_cond) = meta.col
    ident1 = epitope_spp[1]
    ident2 = epitope_spp[2]

    de = FindMarkers(
        object = seu_sub_cond,
        ident.1 = ident1,
        ident.2 = ident2,
        logfc.threshold = 0,
        min.pct = 0
    ) %>%
    rownames_to_column("gene") %>%
    dplyr::select("gene", "pct.1", "pct.2", "avg_log2FC", "p_val", "p_val_adj") %>%
    arrange(p_val_adj)

    outfile_raw = paste0(
        '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__', condition, '__', 
        meta.col, "__", ident1, "_v_", ident2, ".tsv"
    )
    outfile_raw = gsub(' ', '_', outfile_raw)
    write.table(de, outfile_raw, sep = "\t", quote = FALSE, row.names = FALSE)

    outfile_sig = paste0(
        '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__', condition, '__', 
        meta.col, "__", ident1, "_v_", ident2, "_pvaladj_0.05.tsv"
    )
    outfile_sig = gsub(' ', '_', outfile_sig)
    write.table(de %>% filter(p_val_adj < 0.05) %>% arrange(desc(avg_log2FC)), outfile_sig, sep = "\t", quote = FALSE, row.names = FALSE)
}



# DimPlots of SelfAg and CMV split by Full_Condition
seu_sub_epi = subset(
    seu_sub,
    subset = TRB_Epitope.species %in% epitope_spp
)

outfile_fig = paste0(
    '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__', 'Full_Condition', '__', 
    meta.col, "__", ident1, "_v_", ident2
)
outfile_fig = gsub(' ', '_', outfile_fig)

p1 = scplotter::CellDimPlot(
    seu_sub_epi,
    group_by = meta.col,
    split_by = 'Full_Condition'
)

plot_pdf_and_png(
    plot = p1,
    filename = outfile_fig,
    height = 4,
    width = 16
)



seu_sub_epi_cmv = subset(
    seu_sub,
    subset = TRB_Epitope.species == 'CMV'
)

outfile_fig = paste0(
    '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__', 'Full_Condition', '__', 
    meta.col, "__", 'CMV'
)
outfile_fig = gsub(' ', '_', outfile_fig)

p1 = scplotter::CellDimPlot(
    seu_sub_epi_cmv,
    group_by = 'Monaco_celltype_level_4',
    split_by = 'Full_Condition'
)

plot_pdf_and_png(
    plot = p1,
    filename = outfile_fig,
    height = 6,
    width = 20
)

seu_sub_epi_selfag = subset(
    seu_sub,
    subset = TRB_Epitope.species == 'SelfAg'
)

outfile_fig = paste0(
    '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__', 'Full_Condition', '__', 
    meta.col, "__", 'SelfAg'
)
outfile_fig = gsub(' ', '_', outfile_fig)

p1 = scplotter::CellDimPlot(
    seu_sub_epi_selfag,
    group_by = 'Monaco_celltype_level_4',
    split_by = 'Full_Condition'
)

plot_pdf_and_png(
    plot = p1,
    filename = outfile_fig,
    height = 6,
    width = 20
)
# ------------------------------------------------------------------------------

# table for the number of cells per cell type for SelfAg and CMV

for (condition in conditions) {

    seu_sub_epi_cond = subset(
        seu_sub_epi,
        subset = Full_Condition == condition
    )
    
    tbl = table(seu_sub_epi_cond@meta.data$Monaco_celltype_level_4, seu_sub_epi_cond@meta.data$TRB_Epitope.species) %>% 
        as.data.frame.matrix() %>%
        rownames_to_column('Monaco_celltype_level_4') %>%
         tibble()

    outfile_raw = paste0(
        '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__', condition, '__', 
        meta.col, "__number_of_cells_per_epitope_sp", ".tsv"
    )
    outfile_raw = gsub(' ', '_', outfile_raw)
    write.table(tbl, outfile_raw, sep = "\t", quote = FALSE, row.names = FALSE)
}


for (condition in conditions) {

    seu_sub_epi_cond = subset(
        seu_sub_epi,
        subset = Full_Condition == condition
    )
    
    # tbl = table(seu_sub_epi_cond@meta.data$Monaco_celltype_level_4, seu_sub_epi_cond@meta.data$TRB_Epitope.species) %>% 
    #     as.data.frame.matrix() %>%
    #     rownames_to_column('Monaco_celltype_level_4') %>%
    #      tibble()

    tbl = table(
        seu_sub_epi_cond@meta.data$Monaco_celltype_level_4,
        seu_sub_epi_cond@meta.data$TRB_Epitope.species
    )

    prop_tbl = prop.table(tbl, margin = 2)

    df = as.data.frame.matrix(prop_tbl) %>%
        rownames_to_column('Monaco_celltype_level_4') %>%
        tibble()

    outfile_raw = paste0(
        '22q_5prime_V3.1__MAIN_ANALYSIS_TCR__', condition, '__', 
        meta.col, "__proportion_of_cells_per_epitope_sp", ".tsv"
    )
    outfile_raw = gsub(' ', '_', outfile_raw)
    write.table(df, outfile_raw, sep = "\t", quote = FALSE, row.names = FALSE)
}






# Re-make cytokine heatmap
# ------------------------------------------------------------------------------
seurat_infile = 'output/22q_5prime_V3.1/results/analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs'

# Load Seurat object
# ------------------------------------------------------------------------------
log_msg(message = sprintf('Loading Seurat file.'), level = 'INFO')
seu = qread(file = seurat_infile)
log_msg(message = sprintf('Loaded Seurat file.'), level = 'INFO')

log_msg(
  message = sprintf(
      'Seurat total number of cells: %s\n',
      ncol(seu)
  ),
  level = 'INFO'
)
# ------------------------------------------------------------------------------

# FUNCTIONS
# ############################################################################################

# Dot plot of expression
# --------------------------------------------------------------------------------------------
exp_dotplot = function(
    seu,
    condition_col,
    celltype_col,
    celltypes=NULL,
    genes,
    outfile,
    height,
    width
    ) {

    if (!is.null(celltypes)) {

        celltypes_orig = celltypes
        
        if (class(celltypes) == 'list') {
            celltypes = unlist(celltypes)
        }

        seu = subset(seu, subset = !!sym(celltype_col) %in% celltypes)
        seu@meta.data[, celltype_col] = factor(
            seu@meta.data[, celltype_col],
            levels = celltypes
        )
    } else {
        celltypes = levels(seu@meta.data[, celltype_col])
    }

    condition_celltype = paste0(condition_col, '__', celltype_col)
    seu@meta.data[, condition_celltype] = seu@meta.data %>%
        mutate(!!sym(condition_celltype) := paste0(!!sym(condition_col), '_', !!sym(celltype_col))) %>%
        pull(!!sym(condition_celltype))

    condition_celltypes_levels = c(
        paste0(levels(seu@meta.data[, condition_col])[1], '_', celltypes_orig[[1]]),
        paste0(levels(seu@meta.data[, condition_col])[2], '_', celltypes_orig[[1]]),
        paste0(levels(seu@meta.data[, condition_col])[3], '_', celltypes_orig[[1]]),
        paste0(levels(seu@meta.data[, condition_col])[1], '_', celltypes_orig[[2]]),
        paste0(levels(seu@meta.data[, condition_col])[2], '_', celltypes_orig[[2]]),
        paste0(levels(seu@meta.data[, condition_col])[3], '_', celltypes_orig[[2]])
    )

    seu@meta.data[, condition_celltype] = factor(
        seu@meta.data[, condition_celltype],
        levels = condition_celltypes_levels 
    )

    print(condition_celltypes_levels)

    Idents(seu) = condition_celltype
    cdot = scCustomize::Clustered_DotPlot(
        seu,
        assay = 'RNA',
        group.by = condition_celltype,
        cluster_feature = FALSE,
        cluster_ident = FALSE,
        plot_padding = TRUE,
        features = genes
    )

    cdot = cdot[[2]]

    plot_pdf_and_png(
        cdot,
        filename = outfile,
        width = width,
        height = height
    )

    vln = VlnPlot(
        object = seu,
        features = cytokines,
        stack = TRUE,
        flip = TRUE
    )

    plot_pdf_and_png(
        vln,
        filename = paste0(outdir, proj_name, '__VlnPlot__B+Tcells__FullCondition__Cytokine__V3'),
        width = width,
        height = height + 5
    )

}
# --------------------------------------------------------------------------------------------
# ############################################################################################


# MAIN
# ############################################################################################
# Make outdir
proj_name = '22q_5prime_V3.1'
outdir = paste0('temp/results/', proj_name, '/cytokine_heatmaps_v3.1/figures/')
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Cytokine heatmap V3.1
# --------------------------------------------------------------------------------------------
# Load cytokine list
cytokine_list = 'input/metadata/cytokines_of_interest_v3_1.txt'
cytokines = read.table(cytokine_list)$V1

# Make dotplots
# B cells and T cells of interest
bcell_types = sort((seu@meta.data$Monaco_celltype_level_4 %>% levels()))[grep('B cells', sort((seu@meta.data$Monaco_celltype_level_4 %>% levels())))][c(2, 3, 4, 1)]
tcell_types = sort((seu@meta.data$Monaco_celltype_level_4 %>% levels()))[grep('CD8|CD4|Follicular|Th1|Th2|Th17|T regulatory', sort((seu@meta.data$Monaco_celltype_level_4 %>% levels())))][c(4, 7, 3, 9, 12, 10, 11, 5, 1, 2, 8, 6)]

exp_dotplot(
    seu = seu,
    condition_col = 'Full_Condition',
    celltype_col = 'Monaco_celltype_level_4',
    celltypes = list(bcell_types, tcell_types),
    genes = cytokines,
    outfile = paste0(outdir, proj_name, '__B+Tcells__FullCondition__Cytokine__V3.1'),
    height = 4.5,
    width = 15
)
# --------------------------------------------------------------------------------------------

DoHeatmap(object = seu, group.by = 'Monaco_celltype_level_4', features = cytokines)







# -- chi square MAIN_ANALYSIS_ALL ---------------------------------
s = qs::qread('output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs')

# Extract metadata
meta <- s@meta.data

# Build contingency table
tab <- table(meta$Condition, meta$Monaco_celltype_level_4)

# Run chi-square test
chi_res <- chisq.test(tab)

# View results
chi_res


# -- chi square SUB_ANALYSIS_ALL ---------------------------------
s = qs::qread('output/22q_5prime_V3.1/results/04_analysis/SUB_ANALYSIS_ALL/objects/22q_5prime_V3.1__SUB_ANALYSIS_ALL__Seurat.qs')

# Extract metadata
meta <- s@meta.data

# Build contingency table
tab <- table(meta$Full_Condition, meta$Monaco_celltype_level_4)

# Run chi-square test
chi_res <- chisq.test(tab)

# View results
chi_res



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
) {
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

  seu@meta.data[, cluster.col] = factor(
    seu@meta.data[, cluster.col],
    levels = rev(levels(seu@meta.data[, cluster.col]))
  )

  seu_group1 = subset(seu, subset = !!sym(group.col) == group1)
  seu_group2 = subset(seu, subset = !!sym(group.col) == group2)

  # palette.cols = c(brewer.pal(n = 12, name = "Paired"))#[c(2, 3, 4, 7, 8, 6, 10, 12)]
  # palette.cols = c(brewer.pal(n = 12, name = "Paired"))[c(2, 3, 4, 7, 8, 6, 10, 12)]
  p1 = CellDimPlot(seu_group1,
        split.by = group.col,
        group_by = cluster.col,
        # split.by = 'Condition', group_by = 'Celltype',
        # label = TRUE, label_size = 4, pt_size = 0.5, label_insitu = FALSE, label_bg_r = 0.15, label_repel = TRUE,
        palcolor = palette.cols,
        title = group1,
        raster = TRUE,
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
        split.by = group.col,
        group_by = cluster.col,
        # split.by = 'Condition', group_by = 'Celltype',
        # label = TRUE, label_size = 4, pt_size = 0.5, label_insitu = FALSE, label_bg_r = 0.15, label_repel = TRUE,
        palcolor = palette.cols,
        title = group2,
        raster = TRUE,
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
) {
  umap.data = ggplot_build(umap.plot)

  # Extract the data for labels
  label.data = umap.data$data[[2]]

  # Filter out the rows that contain labels
  label.coords = label.data[label.data$label != "", c("x", "y", "label")]

  custom.labels = label.coords %>%
    left_join(custom.label.tab, by = join_by('label' == 'Celltype')) %>%
    pull(Proportion_Percent)

  additional.text = data.frame(
      x = label.coords$x,
      y = label.coords$y - lab.dist,
      label = paste0(custom.labels, '%') 
  )

  final.plot = umap.plot +
      geom_text(data = additional.text, aes(x = x, y = y, label = label), 
                color = 'black', fontface = 'bold', size = 4)

  return(final.plot)
}



# FUNCTION FOR RUNNING PROPELLER
# -------------------------------------------------------------------------------------------------------------
run_propeller = function(seu, anno.col, id.col, var.col, analysis.name, project.name) {

  outdir_base = file.path('results', project.name)
  dir.create(outdir_base, recursive = TRUE, showWarnings = FALSE)

  cell_info = seu@meta.data %>%
    dplyr::select({{ anno.col }}, {{ id.col }}, {{ var.col }})

  # Run propeller
  res = propeller(
    clusters = cell_info[, anno.col],
    sample = cell_info[, id.col],
    group = cell_info[, var.col]
  )

  outdir = paste0(outdir_base, '/speckle/')
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  write.table(
    x = res,
    file = paste0(outdir, project.name, '_CellCompositionTest_speckle_', analysis.name, '.csv'),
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
AllCellTypeNumberPlots = function(seurat.obj, group.1, group.2, meta.var, anno.name, analysis.name, project.name, pal, w, h) {

  outdir_base = file.path('results', project.name)
  dir.create(outdir_base, recursive = TRUE, showWarnings = FALSE)

  outdir = paste0(outdir_base, '/', anno.name, '/', 'num/')
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  datadir = paste0(outdir_base, '/speckle/')

  pvals = read.table(
    paste0(datadir, project.name, '_CellCompositionTest_speckle_', analysis.name, '.csv'),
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
    paste0(outdir, project.name, '_BoxPlot_CellTypeNumber_', analysis.name),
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
    paste0(outdir, project.name, '_BoxPlot_CellTypeNumberSig_', analysis.name),
    h = h, w = w)
  # ----------------------------------  

}
# -------------------------------------------------------------------------------------------------------------

# -------------------------------------------------------------------------------------------------------------
AllCellTypePropPlots = function(seurat.obj, group.1, group.2, meta.var, anno.name, analysis.name, project.name, pal, w, h) {

  outdir_base = file.path('results', project.name)
  dir.create(outdir_base, recursive = TRUE, showWarnings = FALSE)

  outdir = paste0(outdir_base, '/', anno.name, '/', 'prop/')
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  datadir = paste0(outdir_base, '/speckle/')
  
  pvals = read.table(
    paste0(datadir, project.name, '_CellCompositionTest_speckle_', analysis.name, '.csv'),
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
    paste0(outdir, project.name, '_BoxPlot_CellTypeProportion_', analysis.name),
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
    outlier.size = 0.1,
    add = "none",
    width = 0.6,
    add.params = list(position = position_dodge(0.9))
    ) + 
    stat_pvalue_manual(
      stat.test,
      label = "FDR",
      tip.length = 0.01,
      step.increase = 0.05
    ) +
    theme(
      plot.margin = unit(c(0.2, 0.2, 0.2, 2.5), "cm"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
      axis.text.x = element_text(size = 12, angle = 40, hjust = 1),
      legend.text = element_text(size = 12),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12)

    )

  plot_pdf_and_png(
    bxp,
    paste0(outdir, project.name, '_BoxPlot_CellTypeProportionSig_', analysis.name),
    h = h, w = w
  )
  # ----------------------------------  

}
# --------------------------------------------------------------------------------------------

run_wilcox_sc = function(seu, anno, sample.id, group, group.list, project.name) {

  outdir_base = file.path('results', project.name)
  dir.create(outdir_base, recursive = TRUE, showWarnings = FALSE)

  outdir = paste0(outdir_base, '/wilcox/')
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
    file = paste0(outdir, project.name, '_', 'Proportions_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.csv'),
    quote = FALSE, sep = ',', row.names = FALSE
  )

  write.table(
    sample_cells,
    file = paste0(outdir, project.name, '_', 'Proportions_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.tsv'),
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
    file = paste0(outdir, project.name, '_', 'WilcoxRankSumResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.csv'),
    quote = FALSE, sep = ',', row.names = FALSE
  )
  
  write.table(
    wilcox_res,
    file = paste0(outdir, project.name, '_', 'WilcoxRankSumResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.tsv'),
    quote = FALSE, sep = '\t', row.names = FALSE
  )

  write.table(
    ttest_res,
    file = paste0(outdir, project.name, '_', 'TtestResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.csv'),
    quote = FALSE, sep = ',', row.names = FALSE
  )
  
  write.table(
    ttest_res,
    file = paste0(outdir, project.name, '_', 'TtestResults_', gsub(' ', '', group.list[2]), '_v_', gsub(' ', '', group.list[1]), '_', anno, '.tsv'),
    quote = FALSE, sep = '\t', row.names = FALSE
  )
}


# ############################################################################################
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

source('snakemake/workflow/scripts/utils/utils.R')

# -- Main analysis UMAP for manuscript -----------------------------------------------------------
s = qs::qread('output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs')

s@meta.data$Condition <- s@meta.data %>%
  mutate(
    Condition = case_when(
      Full_Condition == 'Control' ~ "Control",
      Full_Condition == 'CH22' ~ "22q11.2DS",
      Full_Condition == 'CH22 + Psychosis' ~ "22q11.2DS",
      TRUE ~ Condition
    )
  ) %>%
  pull(Condition)

s@meta.data$`Cell type` = paste0(s@meta.data$Monaco_celltype_level_4, ' ')
s@meta.data$`Cell type` = factor(
    s@meta.data$`Cell type`,
    levels = paste0(rev(levels(s@meta.data$Monaco_celltype_level_4)), ' ')
)

s@meta.data$Condition = factor(
    s@meta.data$Condition,
    levels = c('Control', '22q11.2DS')
)

run_propeller(
  s,
  'Cell type',
  'sample.name',
  'Condition',
  'Control_v_22q11.2DS',
  '22q_5prime_v3.1__MAIN_ANALYSIS'
)

AllCellTypeNumberPlots(
  s,
  group.1 = 'Cell type',
  group.2 = 'sample.name',
  meta.var = 'Condition',
  anno.name = 'Cell type',
  analysis.name = 'Control_v_22q11.2DS',
  project.name = '22q_5prime_v3.1__MAIN_ANALYSIS',
  pal = c('#979797', '#633fdc'),
  w = 8,
  h = 8
)

AllCellTypePropPlots(
  s,
  group.1 = 'Cell type',
  group.2 = 'sample.name',
  meta.var = 'Condition',
  anno.name = 'Cell type',
  analysis.name = 'Control_v_22q11.2DS',
  project.name = '22q_5prime_v3.1__MAIN_ANALYSIS',
  pal = c('#979797', '#633fdc'),
  w = 11,
  h = 6
)


s@meta.data$Condition <- s@meta.data %>%
  mutate(
    Condition = case_when(
      Full_Condition == 'Control' ~ "Control",
      Full_Condition == 'CH22' ~ "22q11.2DS NP",
      Full_Condition == 'CH22 + Psychosis' ~ "22q11.2DS SCZ",
      TRUE ~ Condition
    )
  ) %>%
  pull(Condition)

s@meta.data$`Cell type` = paste0(s@meta.data$Monaco_celltype_level_4, ' ')
s@meta.data$`Cell type` = factor(
    s@meta.data$`Cell type`,
    levels = paste0(rev(levels(s@meta.data$Monaco_celltype_level_4)), ' ')
)

s@meta.data$Condition = factor(
    s@meta.data$Condition,
    levels = c('Control', '22q11.2DS NP', '22q11.2DS SCZ')
)

s@meta.data$cloneSize = factor(
    s@meta.data$cloneSize,
    levels = c(
      "Hyperexpanded (100 < X <= 565)",
      "Large (20 < X <= 100)",
      "Medium (5 < X <= 20)",
      "Small (1 < X <= 5)",
      "Single (0 < X <= 1)" 
    )
)

meta_col = 'Condition'
# Clonal size by counts
clone_size_counts = table(
    s@meta.data[, meta_col],
    s@meta.data$cloneSize
    ) %>%
    as.data.frame.matrix() %>%
    rownames_to_column('group') %>%
    pivot_longer(
    cols = -group,
    names_to = "clone_size_category",
    values_to = "count"
)

clone_size_counts$group = factor(
    clone_size_counts$group,
    levels = levels(s@meta.data[, meta_col])
)

clone_size_props <- clone_size_counts %>%
  group_by(group) %>%                     # normalize within each meta group
  mutate(proportion = count / sum(count)) %>%
  ungroup()


# Plot
inferno_colors <- hcl.colors(n = length(unique(clone_size_counts$clone_size_category)), palette = "inferno")
p_clone = ggplot(clone_size_props, aes(x = group, y = proportion, fill = clone_size_category)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_fill_manual(values = rev(inferno_colors)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    title = 'Clone size relative abundance',
    x = "Condition",
    y = "Relative abundance",
    fill = "Clone size"
  ) +
  theme_minimal() +
  theme(
    plot.margin = margin(0.5, 0.5, 0.5, 0.5, "cm"),
    axis.title.y = element_text(size = 10, margin = unit(c(0, 3, 0, 0), "mm")),
    axis.title.x = element_text(size = 10, margin = unit(c(3, 0, 0, 0), "mm")),
    # axis.text.x = element_text(size = 10),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"), # add axis lines
    axis.ticks = element_line(color = "black")
  ) +
  coord_cartesian(clip = "off")
plot_pdf_and_png(
  plot = p_clone,
  filename = '22q_5prime_v3.1__MAIN_ANALYSIS__clonalHomeostatsis',
  height = 4,
  width = 6.5
)



s = subset(s, subset = Condition %in% c('22q11.2DS NP', '22q11.2DS SCZ'))

s@meta.data$Condition = factor(
    s@meta.data$Condition,
    levels = c('22q11.2DS NP', '22q11.2DS SCZ')
)

n.cluster = s@meta.data[, 'Cell type'] %>% unique() %>% length()
color.pal = c(brewer.pal(n = 12, name = "Paired"))
# color.pal = c(brewer.pal(n = 12, name = "Paired")[c(1)], '#468CB2', brewer.pal(n = 12, name = "Paired"))
# color.pal = scales::viridis_pal(option = 'turbo')(8)

plot_umaps(
  seu = s,
  cluster.col = 'Cell type',
  id.col = 'Full_ID',
  group.col = 'Condition',
  plot.name = 'output/22q_5prime_V3.1/results/other/22q_5prime__UMAP__MAIN_ANALYSIS_ALL__Monaco_celltype_level_4__22q_v_22q+psychosis_V3.1',
  group1 = '22q11.2DS NP',
  group2 = '22q11.2DS SCZ',
  lab.dist = 0.7,
  palette.cols = color.pal
)

run_propeller(
  s,
  'Cell type',
  'sample.name',
  'Condition',
  '22q11.2DS__SVZ_v_NP',
  '22q_5prime_v3.1__MAIN_ANALYSIS'
)

AllCellTypeNumberPlots(
  s,
  group.1 = 'Cell type',
  group.2 = 'sample.name',
  meta.var = 'Condition',
  anno.name = 'Cell type',
  analysis.name = '22q11.2DS__SVZ_v_NP',
  project.name = '22q_5prime_v3.1__MAIN_ANALYSIS',
  pal = c('#093ec7', '#df4573'),
  w = 8,
  h = 8
)

AllCellTypePropPlots(
  s,
  group.1 = 'Cell type',
  group.2 = 'sample.name',
  meta.var = 'Condition',
  anno.name = 'Cell type',
  analysis.name = '22q11.2DS__SVZ_v_NP',
  project.name = '22q_5prime_v3.1__MAIN_ANALYSIS',
  pal = c('#093ec7', '#df4573'),
  w = 11,
  h = 6
)




# -- Subanalysis UMAP for manuscript -----------------------------------------------------------
s = qs::qread('output/22q_5prime_V3.1/results/04_analysis/SUB_ANALYSIS_ALL/objects/22q_5prime_V3.1__SUB_ANALYSIS_ALL__Seurat.qs')

s@meta.data$Condition <- s@meta.data %>%
  mutate(
    Condition = case_when(
      Full_Condition == 'Control' ~ "Control",
      Full_Condition == 'CH22' ~ "22q11.2DS NP",
      Full_Condition == 'CH22 + Psychosis' ~ "22q11.2DS SCZ",
      TRUE ~ Condition
    )
  ) %>%
  pull(Condition)

s@meta.data$`Cell type` = paste0(s@meta.data$Monaco_celltype_level_4, ' ')
s@meta.data$`Cell type` = factor(
    s@meta.data$`Cell type`,
    levels = paste0(rev(levels(s@meta.data$Monaco_celltype_level_4)), ' ')
)

s@meta.data$Condition = factor(
    s@meta.data$Condition,
    levels = c('Control', '22q11.2DS NP', '22q11.2DS SCZ')
)

s@meta.data$cloneSize = factor(
    s@meta.data$cloneSize,
    levels = c(
      "Hyperexpanded (100 < X <= 565)",
      "Large (20 < X <= 100)",
      "Medium (5 < X <= 20)",
      "Small (1 < X <= 5)",
      "Single (0 < X <= 1)" 
    )
)

meta_col = 'Condition'
# Clonal size by counts
clone_size_counts = table(
    s@meta.data[, meta_col],
    s@meta.data$cloneSize
    ) %>%
    as.data.frame.matrix() %>%
    rownames_to_column('group') %>%
    pivot_longer(
    cols = -group,
    names_to = "clone_size_category",
    values_to = "count"
)

clone_size_counts$group = factor(
    clone_size_counts$group,
    levels = levels(s@meta.data[, meta_col])
)

clone_size_props <- clone_size_counts %>%
  group_by(group) %>%                     # normalize within each meta group
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Plot
inferno_colors <- hcl.colors(n = length(unique(clone_size_counts$clone_size_category)), palette = "inferno")
p_clone = ggplot(clone_size_props, aes(x = group, y = proportion, fill = clone_size_category)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_fill_manual(values = rev(inferno_colors)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    title = 'Clone size relative abundance',
    x = "Condition",
    y = "Relative abundance",
    fill = "Clone size"
  ) +
  theme_minimal() +
  theme(
    plot.margin = margin(0.5, 0.5, 0.5, 0.5, "cm"),
    axis.title.y = element_text(size = 10, margin = unit(c(0, 3, 0, 0), "mm")),
    axis.title.x = element_text(size = 10, margin = unit(c(3, 0, 0, 0), "mm")),
    # axis.text.x = element_text(size = 10),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"), # add axis lines
    axis.ticks = element_line(color = "black")
  ) +
  coord_cartesian(clip = "off")
plot_pdf_and_png(
  plot = p_clone,
  filename = '22q_5prime_v3.1__SUB_ANALYSIS__clonalHomeostatsis',
  height = 4,
  width = 7
)

s = subset(s, subset = Condition %in% c('22q11.2DS NP', '22q11.2DS SCZ'))

s@meta.data$Condition = factor(
    s@meta.data$Condition,
    levels = c('22q11.2DS NP', '22q11.2DS SCZ')
)

n.cluster = s@meta.data[, 'Cell type'] %>% unique() %>% length()
color.pal = c(brewer.pal(n = 12, name = "Paired"))
# color.pal = c(brewer.pal(n = 12, name = "Paired")[c(1)], '#468CB2', brewer.pal(n = 12, name = "Paired"))
# color.pal = scales::viridis_pal(option = 'turbo')(8)

plot_umaps(
  seu = s,
  cluster.col = 'Cell type',
  id.col = 'Full_ID',
  group.col = 'Condition',
  plot.name = 'output/22q_5prime_V3.1/results/other/22q_5prime__UMAP__SUB_ANALYSIS_ALL__Monaco_celltype_level_4__22q_v_22q+psychosis_V3.1',
  group1 = '22q11.2DS NP',
  group2 = '22q11.2DS SCZ',
  lab.dist = 0.7,
  palette.cols = color.pal
)

run_propeller(
  s,
  'Cell type',
  'sample.name',
  'Condition',
  '22q11.2DS__SVZ_v_NP',
  '22q_5prime_v3.1__SUB_ANALYSIS'
)

AllCellTypeNumberPlots(
  s,
  group.1 = 'Cell type',
  group.2 = 'sample.name',
  meta.var = 'Condition',
  anno.name = 'Cell type',
  analysis.name = '22q11.2DS__SVZ_v_NP',
  project.name = '22q_5prime_v3.1__SUB_ANALYSIS',
  pal = c('#093ec7', '#df4573'),
  w = 8,
  h = 8
)

AllCellTypePropPlots(
  s,
  group.1 = 'Cell type',
  group.2 = 'sample.name',
  meta.var = 'Condition',
  anno.name = 'Cell type',
  analysis.name = '22q11.2DS__SVZ_v_NP',
  project.name = '22q_5prime_v3.1__SUB_ANALYSIS',
  pal = c('#093ec7', '#df4573'),
  w = 11,
  h = 6
)




























# Main analysis UMAP for manuscript
s = qs::qread('output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs')

s@meta.data$Condition <- s@meta.data %>%
  mutate(
    case_when(
      Full_Condition == 'Control' ~ "Control",
      Full_Condition == 'CH22' ~ "22q11.2DS NP",
      Full_Condition == 'CH22 + Psychosis' ~ "22q11.2DS SCZ",
      TRUE ~ "C"
  )
)

s@meta.data$Monaco_celltype_level_4 = factor(
    s@meta.data$Monaco_celltype_level_4,
    levels = rev(levels(s@meta.data$Monaco_celltype_level_4))
)

s@meta.data$cloneSize = factor(
    s@meta.data$cloneSize,
    levels = c(
      "Hyperexpanded (100 < X <= 565)",
      "Large (20 < X <= 100)",
      "Medium (5 < X <= 20)",
      "Small (1 < X <= 5)",
      "Single (0 < X <= 1)" 
    )
)

meta_col = 'Condition'
# Clonal size by counts
clone_size_counts = table(
    s@meta.data[, meta_col],
    s@meta.data$cloneSize
    ) %>%
    as.data.frame.matrix() %>%
    rownames_to_column('group') %>%
    pivot_longer(
    cols = -group,
    names_to = "clone_size_category",
    values_to = "count"
)

clone_size_counts$group = factor(
    clone_size_counts$group,
    levels = levels(s@meta.data[, meta_col])
)

clone_size_props <- clone_size_counts %>%
  group_by(group) %>%                     # normalize within each meta group
  mutate(proportion = count / sum(count)) %>%
  ungroup()


# Plot
inferno_colors <- hcl.colors(n = length(unique(clone_size_counts$clone_size_category)), palette = "inferno")
p_clone = ggplot(clone_size_props, aes(x = group, y = proportion, fill = clone_size_category)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_fill_manual(values = rev(inferno_colors)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    title = 'Clone size relative abundance',
    x = "Condition",
    y = "Relative abundance",
    fill = "Clone size"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"), # add axis lines
    axis.ticks = element_line(color = "black")
  )
plot_pdf_and_png(
  plot = p_clone,
  filename = '22q_5prime_v3.1__MAIN_ANALYSIS__clonalHomeostatsis',
  height = 4,
  width = 6
)




# Main analysis UMAP for manuscript
s = qs::qread('output/22q_5prime_V3.1/results/04_analysis/SUB_ANALYSIS_ALL/objects/22q_5prime_V3.1__SUB_ANALYSIS_ALL__Seurat.qs')

s@meta.data$Condition <- s@meta.data %>%
  mutate(
    case_when(
      Full_Condition == 'Control' ~ "Control",
      Full_Condition == 'CH22' ~ "22q11.2DS NP",
      Full_Condition == 'CH22 + Psychosis' ~ "22q11.2DS SCZ",
      TRUE ~ "C"
  )
)

s@meta.data$Monaco_celltype_level_4 = factor(
    s@meta.data$Monaco_celltype_level_4,
    levels = rev(levels(s@meta.data$Monaco_celltype_level_4))
)

s@meta.data$cloneSize = factor(
    s@meta.data$cloneSize,
    levels = c(
      "Hyperexpanded (100 < X <= 565)",
      "Large (20 < X <= 100)",
      "Medium (5 < X <= 20)",
      "Small (1 < X <= 5)",
      "Single (0 < X <= 1)" 
    )
)

meta_col = 'Condition'
# Clonal size by counts
clone_size_counts = table(
    s@meta.data[, meta_col],
    s@meta.data$cloneSize
    ) %>%
    as.data.frame.matrix() %>%
    rownames_to_column('group') %>%
    pivot_longer(
    cols = -group,
    names_to = "clone_size_category",
    values_to = "count"
)

clone_size_counts$group = factor(
    clone_size_counts$group,
    levels = levels(s@meta.data[, meta_col])
)

clone_size_props <- clone_size_counts %>%
  group_by(group) %>%                     # normalize within each meta group
  mutate(proportion = count / sum(count)) %>%
  ungroup()


# Plot
inferno_colors <- hcl.colors(n = length(unique(clone_size_counts$clone_size_category)), palette = "inferno")
p_clone = ggplot(clone_size_props, aes(x = group, y = proportion, fill = clone_size_category)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_fill_manual(values = rev(inferno_colors)) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(
    title = 'Clone size relative abundance',
    x = "Condition",
    y = "Relative abundance",
    fill = "Clone size"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"), # add axis lines
    axis.ticks = element_line(color = "black")
  )
plot_pdf_and_png(
  plot = p_clone,
  filename = '22q_5prime_v3.1__SUB_ANALYSIS__clonalHomeostatsis',
  height = 6,
  width = 6
)



























library(patchwork)
# Epitope analysis figure
epi_22q = read_tsv(
    'output/22q_5prime_V3/results/analysis/get_epitope_tables/tables/22q_5prime_V3__Trex_annotated_epitopes__editdist2__number_of_cells__CH22__cloneSize.tsv',
    name_repair = 'minimal'
    ) %>% 
    filter(
        Epitope.species %in% c('EBV', 'CMV', 'SARS-CoV-2', 'InfluenzaA', 'Systemic lupus erythematosus', 'SelfAg')
    ) %>%
    rowwise() %>%
    mutate(total = sum(c_across(-Epitope.species))) %>%
    mutate(across(-c(Epitope.species, total), ~ .x / total)) %>%
    ungroup() %>%
    select(-total) %>%
    pivot_longer(
        cols = -Epitope.species,
        names_to = "celltype",
        values_to = "Proportion"
    ) %>%
    rename(`Epitope species` = 'Epitope.species', `Clone size (n)` = 'celltype') %>%
    mutate(`Epitope species` = case_when(
        `Epitope species` == 'InfluenzaA' ~ 'Influenza A',
        `Epitope species` == 'Systemic lupus erythematosus' ~ 'SLE',
        `Epitope species` == 'SelfAg' ~ 'Self Ag',
        .default = `Epitope species`
        )
    ) %>%
    mutate(
        `Clone size` = case_when(
            `Clone size (n)` == "Hyperexpanded (100 < X <= 565)" ~ "Hyperexpanded",
            `Clone size (n)` == "Large (20 < X <= 100)" ~ "Large",
            `Clone size (n)` == "Medium (5 < X <= 20)" ~ "Medium",
            `Clone size (n)` == "Small (1 < X <= 5)" ~ "Small",
            `Clone size (n)` == "Single (0 < X <= 1)" ~ "Single"
        )
    ) %>%
    mutate(
        `Clone size (n)` = factor(
            `Clone size (n)`,
            levels = c("Hyperexpanded (100 < X <= 565)", "Large (20 < X <= 100)", "Medium (5 < X <= 20)", "Small (1 < X <= 5)", "Single (0 < X <= 1)")
        ),
        `Clone size` = factor(
            `Clone size`,
            levels = c("Hyperexpanded", "Large", "Medium", "Small", "Single")
        ),
        `Epitope species` = factor(
            `Epitope species`,
            levels = c("EBV", "CMV", "SARS-CoV-2", "Influenza A", "SLE", 'Self Ag')
        )
    )

okabe_ito <- c(
  "#E69F00", "#56B4E9", "#009E73",
  "#F0E442", "#0072B2", "#D55E00",
  "#CC79A7", "#000000"
)
# pal <- brewer.pal(8, "Set1")
# pal <- colorRampPalette(base_cols)(5)
# pal <- colorRampPalette(okabe_ito)(5)
pal <- okabe_ito[c(1, 2, 3, 5, 6, 7)]
names(pal) <- unique(epi_22q$`Epitope species`)

p_22q = ggplot(epi_22q, aes(x = `Clone size`, y = Proportion, fill = `Epitope species`)) +
    geom_col(width = 0.6, position = position_dodge(width = 0.8)) +
    theme_classic() +
    scale_fill_manual(values = pal) +
    # scale_fill_viridis_d(option = "turbo") +
    labs(x = "Clone size", y = "Proportion") +
    theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    )

# ggplot(epi_22q, aes(x = `Clone size`, y = Proportion, fill = `Epitope species`)) +
#     geom_col(position = "stack") +
#     scale_fill_manual(values = pal) +
#     # scale_fill_viridis_d(option = "turbo") +
#     theme_classic() +
#     labs(x = "Clone size", y = "Proportion") +
#     theme(
#         axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
#     )



epi_control = read_tsv(
    'output/22q_5prime_V3/results/analysis/get_epitope_tables/tables/22q_5prime_V3__Trex_annotated_epitopes__editdist2__number_of_cells__Control__cloneSize.tsv',
    name_repair = 'minimal'
    ) %>% 
    filter(
        Epitope.species %in% c('EBV', 'CMV', 'SARS-CoV-2', 'InfluenzaA', 'Systemic lupus erythematosus', 'SelfAg')
    ) %>%
    rowwise() %>%
    mutate(total = sum(c_across(-Epitope.species))) %>%
    mutate(across(-c(Epitope.species, total), ~ .x / total)) %>%
    ungroup() %>%
    select(-total) %>%
    pivot_longer(
        cols = -Epitope.species,
        names_to = "celltype",
        values_to = "Proportion"
    ) %>%
    rename(`Epitope species` = 'Epitope.species', `Clone size (n)` = 'celltype') %>%
    mutate(`Epitope species` = case_when(
        `Epitope species` == 'InfluenzaA' ~ 'Influenza A',
        `Epitope species` == 'Systemic lupus erythematosus' ~ 'SLE',
        `Epitope species` == 'SelfAg' ~ 'Self Ag',
        .default = `Epitope species`
        )
    ) %>%
    mutate(
        `Clone size` = case_when(
            `Clone size (n)` == "Hyperexpanded (100 < X <= 565)" ~ "Hyperexpanded",
            `Clone size (n)` == "Large (20 < X <= 100)" ~ "Large",
            `Clone size (n)` == "Medium (5 < X <= 20)" ~ "Medium",
            `Clone size (n)` == "Small (1 < X <= 5)" ~ "Small",
            `Clone size (n)` == "Single (0 < X <= 1)" ~ "Single"
        )
    ) %>%
    mutate(
        `Clone size (n)` = factor(
            `Clone size (n)`,
            levels = c("Hyperexpanded (100 < X <= 565)", "Large (20 < X <= 100)", "Medium (5 < X <= 20)", "Small (1 < X <= 5)", "Single (0 < X <= 1)")
        ),
        `Clone size` = factor(
            `Clone size`,
            levels = c("Hyperexpanded", "Large", "Medium", "Small", "Single")
        ),
        `Epitope species` = factor(
            `Epitope species`,
            levels = c("EBV", "CMV", "SARS-CoV-2", "Influenza A", "SLE", 'Self Ag')
        )
    )

okabe_ito <- c(
  "#E69F00", "#56B4E9", "#009E73",
  "#F0E442", "#0072B2", "#D55E00",
  "#CC79A7", "#000000"
)
# pal <- brewer.pal(8, "Set1")
# pal <- colorRampPalette(base_cols)(5)
# pal <- colorRampPalette(okabe_ito)(5)
pal <- okabe_ito[c(1, 2, 3, 5, 6, 7)]
names(pal) <- unique(epi_control$`Epitope species`)

p_control = ggplot(epi_control, aes(x = `Clone size`, y = Proportion, fill = `Epitope species`)) +
    geom_col(width = 0.6, position = position_dodge(width = 0.8)) +
    theme_classic() +
    scale_fill_manual(values = pal) +
    # scale_fill_viridis_d(option = "turbo") +
    labs(x = "Clone size", y = "Proportion") +
    theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    )

# ggplot(epi_control, aes(x = `Clone size`, y = Proportion, fill = `Epitope species`)) +
#     geom_col(position = "stack") +
#     scale_fill_manual(values = pal) +
#     # scale_fill_viridis_d(option = "turbo") +
#     theme_classic() +
#     labs(x = "Clone size", y = "Proportion") +
#     theme(
#         axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
#     )




# Epitope analysis figure
epi_22qscz = read_tsv(
    'output/22q_5prime_V3/results/analysis/get_epitope_tables/tables/22q_5prime_V3__Trex_annotated_epitopes__editdist2__number_of_cells__CH22 + Psychosis__cloneSize.tsv',
        name_repair = 'minimal'
    ) %>% 
    filter(
        Epitope.species %in% c('EBV', 'CMV', 'SARS-CoV-2', 'InfluenzaA', 'Systemic lupus erythematosus', 'SelfAg')
    ) %>%
    rowwise() %>%
    mutate(total = sum(c_across(-Epitope.species))) %>%
    mutate(across(-c(Epitope.species, total), ~ .x / total)) %>%
    ungroup() %>%
    select(-total) %>%
    pivot_longer(
        cols = -Epitope.species,
        names_to = "celltype",
        values_to = "Proportion"
    ) %>%
    rename(`Epitope species` = 'Epitope.species', `Clone size (n)` = 'celltype') %>%
    mutate(`Epitope species` = case_when(
        `Epitope species` == 'InfluenzaA' ~ 'Influenza A',
        `Epitope species` == 'Systemic lupus erythematosus' ~ 'SLE',
        `Epitope species` == 'SelfAg' ~ 'Self Ag',
        .default = `Epitope species`
        )
    ) %>%
    mutate(
        `Clone size` = case_when(
            `Clone size (n)` == "Hyperexpanded (100 < X <= 565)" ~ "Hyperexpanded",
            `Clone size (n)` == "Large (20 < X <= 100)" ~ "Large",
            `Clone size (n)` == "Medium (5 < X <= 20)" ~ "Medium",
            `Clone size (n)` == "Small (1 < X <= 5)" ~ "Small",
            `Clone size (n)` == "Single (0 < X <= 1)" ~ "Single"
        )
    ) %>%
    mutate(
        `Clone size (n)` = factor(
            `Clone size (n)`,
            levels = c("Hyperexpanded (100 < X <= 565)", "Large (20 < X <= 100)", "Medium (5 < X <= 20)", "Small (1 < X <= 5)", "Single (0 < X <= 1)")
        ),
        `Clone size` = factor(
            `Clone size`,
            levels = c("Hyperexpanded", "Large", "Medium", "Small", "Single")
        ),
        `Epitope species` = factor(
            `Epitope species`,
            levels = c("EBV", "CMV", "SARS-CoV-2", "Influenza A", "SLE", 'Self Ag')
        )
    )

okabe_ito <- c(
  "#E69F00", "#56B4E9", "#009E73",
  "#F0E442", "#0072B2", "#D55E00",
  "#CC79A7", "#000000"
)
# pal <- brewer.pal(8, "Set1")
# pal <- colorRampPalette(base_cols)(5)
# pal <- colorRampPalette(okabe_ito)(5)
pal <- okabe_ito[c(1, 2, 3, 5, 6, 7)]
names(pal) <- unique(epi_22qscz$`Epitope species`)

p_22qscz = ggplot(epi_22qscz, aes(x = `Clone size`, y = Proportion, fill = `Epitope species`)) +
    geom_col(width = 0.6, position = position_dodge(width = 0.8)) +
    theme_classic() +
    scale_fill_manual(values = pal) +
    # scale_fill_viridis_d(option = "turbo") +
    labs(x = "Clone size", y = "Proportion") +
    theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
    )

# ggplot(epi_22q, aes(x = `Clone size`, y = Proportion, fill = `Epitope species`)) +
#     geom_col(position = "stack") +
#     scale_fill_manual(values = pal) +
#     # scale_fill_viridis_d(option = "turbo") +
#     theme_classic() +
#     labs(x = "Clone size", y = "Proportion") +
#     theme(
#         axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)
#     )

epi_control$Condition = "Control"
epi_22q$Condition = "22q11.2DS NP"
epi_22qscz$Condition = "22q11.2DS SCZ"

df_all <- dplyr::bind_rows(epi_control, epi_22q, epi_22qscz) %>%
    mutate(Condition = factor(Condition, levels = c('Control', "22q11.2DS NP", "22q11.2DS SCZ")))

p_all = ggplot(df_all, aes(x = `Clone size`, y = Proportion, fill = `Epitope species`)) +
    geom_col(width = 0.6, position = position_dodge(width = 0.8)) +
    facet_wrap(~ Condition, nrow = 1) +
    theme_classic() +
    scale_fill_manual(values = pal) +
    # scale_fill_viridis_d(option = "turbo") +
    labs(x = "Clone size", y = "Proportion") +
    theme(
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        plot.title = element_text(vjust = 0.5, hjust = 0.5)) +
    labs(
        title = 'Proportion of cells per annotated epitope species'
    )

plot_pdf_and_png(
    plot = p_all,
    filename = '22q_5prime_V3.1__Epitope_annotations__v1',
    height = 3.75,
    width = 9
)
