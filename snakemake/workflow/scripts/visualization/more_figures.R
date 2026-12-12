# source('renv/activate.R')
seurat_infile = ''
project_name = ''
edit_dist = ''
tbls_base = ''
figs_base = ''
touch_complete = ''

args = commandArgs(trailingOnly = TRUE)

nargs = 6
if (length(args) == nargs) {
    seurat_infile = args[1]
    project_name = args[2]
    edit_dist = args[3]
    tbls_base = args[4]
    figs_base = args[5]
    touch_complete = args[6]
} else if (length(args) != nargs) {
    stop(paste(nargs, ' REQUIRED,', length(args), 'SUPPLIED'), call. = FALSE)
}

print(args)

for (dir in c(tbls_base, figs_base)) {
  if (!dir.exists(dirname(dir))) {
    message("Creating directory: ", dirname(dir))
    dir.create(dirname(dir), showWarnings = FALSE, recursive = TRUE)
  }
}


# TESTING
seurat_infile = 'output/22q_5prime_V3/results/annotation/annotate_seurat/objects/22q_5prime_V3__AnnotatedSeurat.qs'
# seurat_infile = 'output/22q_5prime_V3/results/analysis/epitope_analysis/objects/22q_5prime_V3__TCR__anno_epitopes_editdist_2.qs'

# FUNCTIONS ################################################################################
plot_pdf_and_png = function(plot, filename, width, height) {
  pdf(file = paste0(filename, '.pdf'), width = width, height = height)
  print(plot)
  dev.off()

  png(file = paste0(filename, '.png'), width = width, height = height, res = 300, unit = 'in')
  print(plot)
  dev.off()
}
# ###########################################################################################

# ###########################################################################################
# Utility
library(tidyverse)
library(qs)

# Analysis
library(Seurat)
library(scRepertoire)

library(scplotter)
library(RColorBrewer)
library(SCpubr)

# Read in object
# --------------------------------------------------------------------------------------
seu = qs::qread(seurat_infile)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
figs_base = 'output/22q_5prime_V3/results/analysis/more_figures/'
dir.create(figs_base, showWarnings = FALSE)
# --------------------------------------------------------------------------------------

# # --------------------------------------------------------------------------------------
# group.col = 'Sex'
# cluster.col = 'Monaco_labels'

# color.pal = c(brewer.pal(n = 12, name = "Paired")[c(1)], '#468CB2', brewer.pal(n = 12, name = "Paired")[c(3:12)])
# p1 = CellDimPlot(
#         seu,
#         split.by = group.col, group_by = cluster.col,
#         # split.by = 'Condition', group_by = 'Celltype',
#         # label = TRUE, label_size = 4, pt_size = 0.5, label_insitu = FALSE, label_bg_r = 0.15, label_repel = TRUE,
#         palcolor = color.pal,
#         # raster = FALSE
#         raster_dpi = 600
#     ) +
#     theme(
#         # strip.text.x = element_text(size = 30, face = "bold"),
#         plot.title = element_text(size = 14, face = 'bold'),
#         plot.subtitle = element_text(size = 12),
#         axis.text = element_text(size = 10),
#         axis.title = element_text(size = 10)
#     ) +
#     guides(
#         color = guide_legend(ncol = 1)
#     ) +
#     labs(color = "Cell type") +
#     NoLegend()

# # --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
group_by_var = 'Sex'
p = DimPlot(seu, group.by = group_by_var)
plot_pdf_and_png(
    plot = p,
    file = paste0(figs_base, '22q_5prime__UMAP__group_by_', group_by_var),
    height = 8,
    width = 8
)

w = length(seu@meta.data[, group_by_var] %>% unique()) * 5
p = DimPlot(
        seu, group.by = 'Monaco_labels_grouped', split.by = group_by_var
    ) +
    guides(color = guide_legend(ncol = 1, override.aes = list(size = 4)))
plot_pdf_and_png(
    plot = p,
    file = paste0(figs_base, '22q_5prime__UMAP__split_by_', group_by_var),
    height = 8,
    width = w
)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
group_by_var = 'Race'
p = DimPlot(seu, group.by = group_by_var)
plot_pdf_and_png(
    plot = p,
    file = paste0(figs_base, '22q_5prime__UMAP__group_by_', group_by_var),
    height = 8,
    width = 8
)

w = length(seu@meta.data[, group_by_var] %>% unique()) * 5
p = DimPlot(
        seu, group.by = 'Monaco_labels_grouped', split.by = group_by_var
    ) +
    guides(color = guide_legend(ncol = 1, override.aes = list(size = 4)))
plot_pdf_and_png(
    plot = p,
    file = paste0(figs_base, '22q_5prime__UMAP__split_by_', group_by_var),
    height = 8,
    width = w
)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
group_by_var = 'Ethnicity'
p = DimPlot(seu, group.by = group_by_var)
plot_pdf_and_png(
    plot = p,
    file = paste0(figs_base, '22q_5prime__UMAP__group_by_', group_by_var),
    height = 8,
    width = 8
)

w = length(seu@meta.data[, group_by_var] %>% unique()) * 5
p = DimPlot(
        seu, group.by = 'Monaco_labels_grouped', split.by = group_by_var
    ) +
    guides(color = guide_legend(ncol = 1, override.aes = list(size = 4)))
plot_pdf_and_png(
    plot = p,
    file = paste0(figs_base, '22q_5prime__UMAP__split_by_', group_by_var),
    height = 8,
    width = w
)
# --------------------------------------------------------------------------------------
# --------------------------------------------------------------------------------------











library(scplotter)
pdf('temp.pdf')
# --------------------------------------------------------------------------------------
group.col = 'Sex'
cluster.col = 'Monaco_labels'
p3 <- SCpubr::do_BarPlot(
    seu, 
    group.by = group.col,
    split.by = cluster.col,
    plot.title = "With split.by - position = stack",
    position = "stack",
    flip = FALSE
)

p4 <- SCpubr::do_BarPlot(
    seu, 
    group.by = group.col,
    split.by = cluster.col,
    plot.title = "With split.by - position = fill",
    position = "fill",
    flip = FALSE
)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
group.col = 'Monaco_labels'
cluster.col = 'Sex'
p3 <- SCpubr::do_BarPlot(
    seu, 
    group.by = group.col,
    split.by = cluster.col,
    plot.title = "With split.by - position = stack",
    position = "stack",
    flip = FALSE
)

p4 <- SCpubr::do_BarPlot(
    seu, 
    group.by = group.col,
    split.by = cluster.col,
    plot.title = "With split.by - position = fill",
    position = "fill",
    flip = FALSE
)
# --------------------------------------------------------------------------------------


# --------------------------------------------------------------------------------------
# Apply second grouping.
group.col = 'Monaco_labels'
split.col = 'Sex'
p <- SCpubr::do_BoxPlot(
    sample = seu,
    feature = "nCount_RNA",
    split.by = split.col 
)
p
# --------------------------------------------------------------------------------------
group.col = 'Sex'
ident.col = 'Monaco_labels'
CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    position = 'stack',
    x_text_angle = 60
)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
group.col = 'Sex'
ident.col = 'Monaco_labels_broad'
CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    position = 'stack',
    x_text_angle = 60
)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
group.col = 'Monaco_labels'
ident.col = 'Age'
CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    position = 'stack',
    x_text_angle = 60
)



# --------------------------------------------------------------------------------------
group.col = 'Monaco_labels_broad'
ident.col = 'Age'
CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    position = 'stack',
    x_text_angle = 60
)
# --------------------------------------------------------------------------------------
dev.off()







seu@meta.data$Age_group = seu@meta.data %>%
    mutate(
        Age_group = case_when(
            Age < 25 ~ '< 25 years old',
            Age >= 25 ~ '>= 25 years old',
        )
    ) %>%
    pull(Age_group)

# --------------------------------------------------------------------------------------
group.col = 'Monaco_labels_broad'
ident.col = 'Age_group'

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    position = 'stack',
    x_text_angle = 60
)
# --------------------------------------------------------------------------------------

# --------------------------------------------------------------------------------------
group.col = 'Monaco_labels'
ident.col = 'Age_group'

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    position = 'stack',
    x_text_angle = 60
)
# --------------------------------------------------------------------------------------



# --------------------------------------------------------------------------------------
group.col = 'Full_Condition'
ident.col = 'Age_group'

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    position = 'stack',
    x_text_angle = 60
)
# --------------------------------------------------------------------------------------


table(
    seu@meta.data$Full_ID,
    seu@meta.data$Full_Condition
)

seu@meta.data %>%
    dplyr::select('Full_ID', 'Condition', 'Full_Condition', 'Age', 'Age_group') %>%
    remove_rownames() %>%
    distinct()
































CellStatPlot(
    seu,
    ident = ident.col,
    split_by = "Condition",
    x_text_angle = 60
)

CellStatPlot(
    seu,
    ident = ident.col,
    frac = 'group',
    group_by = "Condition",
    x_text_angle = 60
)


## #####################################################################################
## #####################################################################################
## #####################################################################################
tcr = qs::qread(
    'output/22q_5prime_V3/results/analysis/epitope_analysis/objects/22q_5prime_V3__TCR__anno_epitopes_editdist_2.qs'
)





tcr@meta.data$Full_Condition__cloneSize = paste0(
    tcr@meta.data$Full_Condition,
    '__',
    tcr@meta.data$cloneSize
)


epitope_sp_counts = table(
    tcr@meta.data$Full_Condition__cloneSize,
    tcr@meta.data$TRB_Epitope.species
) %>% t()

epi_list = c('EBV', 'CMV', 'SARS-CoV-2', 'InfluenzaA', 'Systemic lupus erythematosus', 'SelfAg')
epitope_sp_prop = prop.table(epitope_sp_counts) %>%
    as.data.frame() %>%
    dplyr::filter(Var1 %in% epi_list)


wide_df <- epitope_sp_prop %>%
  pivot_wider(
    names_from = Var1,
    values_from = Freq,
    values_fill = 0
  )

pca_matrix <- wide_df %>%
  select(-Var2) %>%
  as.matrix()

pca_matrix2 <- pca_matrix[, apply(pca_matrix, 2, sd) > 0]

pca <- prcomp(pca_matrix2, scale. = TRUE)

plot(pca$x[,1], pca$x[,2],
     xlab = "PC1",
     ylab = "PC2",
     main = "PCA of Freq values")

text(pca$x[,1], pca$x[,2],
     labels = wide_df$Var2,  # or another vector of labels
     pos = 3,                    # position above the point
     cex = 0.7)                  # font size


library(ggplot2)
library(ggrepel)

wide_df = wide_df %>%
  separate(Var2, into = c("Full_Condition", "cloneSize"), sep = "__")

scores <- as.data.frame(pca$x)
scores$cloneSize <- str_split(wide_df$cloneSize, '__')
scores$Full_Condition <- str_split(wide_df$Full_Condition, '__')
scores$cloneSize <- as.factor(wide_df$cloneSize)
scores$Full_Condition <- as.factor(wide_df$Full_Condition)

ggplot(scores,
    aes(x = PC1, y = PC2,
                   color = cloneSize,
                   shape = Full_Condition, label = label)) +
  geom_point(size = 3) +
#   geom_text_repel(size = 3) +
  theme_minimal() +
  labs(title = "PCA Plot with Labels")


CellStatPlot(
    seu,
    group_by = group.col,
    ident = ident.col,
    frac = 'group',
    x_text_angle = 60
)

## #####################################################################################
## #####################################################################################
## #####################################################################################

















































# Look at shared epitopes
# --------------------------------------------------------------------------------------
for (group in unique(seu@meta.data[, 'Full_Condition']))
{
    print(group)

    Idents(seu) = 'Full_Condition'
    cells_to_keep = WhichCells(
        seu, 
        ident = c(group)
    )

    # Subset keeping only cells in group
    seu_sub = subset(
        seu,
        cells = cells_to_keep
    )
    chain = 'TRB'
    for (clone_call in c('strict', 'nt', 'aa')) 
    {
        
        for (overlap_method in c("overlap", "morisita", "jaccard", "cosine", "raw"))
        {

            # Plot the clonal overlap (raw number of overlapping clones)
            p = clonalOverlap(
                seu_sub, 
                cloneCall = clone_call,
                group.by = 'Full_ID',
                method = 'raw',
                chain = chain
            ) +
            scale_x_discrete(position = "top") +
            theme(
                axis.text.x = element_text(angle = 90)
            )

            file_suffix = paste(chain, clone_call, overlap_method, sep = '__')
            plot_pdf_and_png(
                plot = p,
                file = paste0(figs_base, 'editdist', edit_dist, '__', group, '__', 'clonalOverlap__', file_suffix),
                height = 8,
                width = 8
            )
        }
    }
}

# --------------------------------------------------------------------------------------

write.table('complete', file = touch_complete)


# # DEBUG -----------------------------------------
# library(Seurat)
# library(scRepertoire)
# Idents(s) = 'Full_Condition'
# cells_to_keep = WhichCells(
#     s, 
#     ident = c('Control')
# )

# # Subset keeping only cells that had CHD Surgery data
# seu_sub = subset(
#     s,
#     cells = cells_to_keep
# )

# p = clonalOverlap(
#     seu_sub, 
#     cloneCall = 'strict',
#     group.by = 'Full_ID',
#     method = 'raw',
#     chain = 'TRB'
# ) +
# theme(
#     axis.text.x = element_text(angle = 90)
# )
# print(p)
