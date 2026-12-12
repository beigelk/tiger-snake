args = commandArgs(trailingOnly = TRUE)

# Set variables
# ---------------------------------------------------------------------------------------------
seurat_infile = ''
proj_name = ''
# cytokine_list = ''
# ---------------------------------------------------------------------------------------------

# # DEBUGGING
# seurat_infile = 'snakemake/results/22q_5prime_V3/annotate_seurat/objects/22q_5prime_V3_AnnotatedSeurat.qs'
# proj_name = '22q_5prime'
# DEBUGGING
seurat_infile = 'output/22q_5prime_V3.1/results/annotation/objects/22q_5prime_V3.1__Seurat_AllMetadata.qs'
proj_name = '22q_5prime_V3.1'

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
library(qs)

# Analsysis
library(Seurat)

# Viz
# remotes::install_github("pwwang/scplotter")
library(scplotter)
library(RColorBrewer)
# ############################################################################################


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
# --------------------------------------------------------------------------------------------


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
outdir = paste0('temp/results/', proj_name, '/cytokine_heatmaps/figures/')
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Load in annotated object
message('Load Seurat object.')
seu = qread(
    file = seurat_infile
)

# Cytokine heatmap V3.1
# --------------------------------------------------------------------------------------------
# Load cytokine list
cytokine_list = 'input/metadata/cytokines_of_interest.txt'
cytokines = read.table(cytokine_list)$V1

# Make dotplots
# B cells and T cells of interest
bcell_types = (seu@meta.data$Monaco_celltype_level_4 %>% unique())[c(19, 25, 26, 27)]
tcell_types = (seu@meta.data$Monaco_celltype_level_4 %>% unique())[c(2, 6, 8, 17, 5, 14, 7, 13)]
exp_dotplot(
    seu = seu,
    condition_col = 'Full_Condition',
    celltype_col = 'Monaco_labels',
    celltypes = list(tcell_types, bcell_types),
    genes = cytokines,
    outfile = paste0(outdir, proj_name, '__B+Tcells__FullCondition__Cytokine__V3'),
    height = 4.5,
    width = 12
)
# --------------------------------------------------------------------------------------------

# Cytokine heatmap V3.1
# --------------------------------------------------------------------------------------------
# Load cytokine list
cytokine_list = 'metadata/cytokines_of_interest_v3_1.txt'
cytokines = read.table(cytokine_list)$V1

# Make dotplots
# B cells and T cells of interest
bcell_types = (seu@meta.data$Monaco_labels %>% unique())[c(19, 25, 26, 27)]
tcell_types = (seu@meta.data$Monaco_labels %>% unique())[c(2, 6, 8, 17, 5, 14, 7, 13)]
exp_dotplot(
    seu = seu,
    condition_col = 'Full_Condition',
    celltype_col = 'Monaco_labels',
    celltypes = list(tcell_types, bcell_types),
    genes = cytokines,
    outfile = paste0(outdir, proj_name, '__B+Tcells__FullCondition__Cytokine__V3.1'),
    height = 4.5,
    width = 12
)
# --------------------------------------------------------------------------------------------

DoHeatmap(object = seu, group.by = 'Monaco_labels', features = cytokines)



