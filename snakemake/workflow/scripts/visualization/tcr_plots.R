
meta_col = 'Full_Condition'

# Clonal size by counts
clone_size_counts = table(
    seu@meta.data[, meta_col],
    seu@meta.data$cloneSize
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
    levels = levels(seu@meta.data[, meta_col])
)

clone_size_props <- clone_size_counts %>%
  group_by(group) %>%                     # normalize within each meta group
  mutate(proportion = count / sum(count)) %>%
  ungroup()


# Plot
inferno_colors <- hcl.colors(n = length(unique(clone_size_counts$clone_size_category)), palette = "inferno")
p1 = ggplot(clone_size_counts, aes(x = group, y = count, fill = clone_size_category)) +
            geom_bar(stat = "identity", color = "black", width = 0.8) +
            scale_fill_manual(values = rev(inferno_colors)) +
            scale_y_continuous(expand = c(0, 0)) +
            labs(
                title = 'Clone size per group (count)',
                x = "Condition",
                y = "Count",
                fill = "Clone Size"
            ) +
            theme_minimal() +
            theme(
                axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
                panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                axis.line = element_line(color = "black"), # add axis lines
                axis.ticks = element_line(color = "black")
            )

p2 = ggplot(clone_size_props, aes(x = group, y = proportion, fill = clone_size_category)) +
            geom_bar(stat = "identity", color = "black", width = 0.8) +
            scale_fill_manual(values = rev(inferno_colors)) +
            scale_y_continuous(expand = c(0, 0)) +
            labs(
                title = 'Clone size per group (relative abundance)',
                x = "Condition",
                y = "Relative abundance",
                fill = "Clone Size"
            ) +
            theme_minimal() +
            theme(
                axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
                panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                axis.line = element_line(color = "black"), # add axis lines
                axis.ticks = element_line(color = "black")
            )


pdf('plot.pdf', height = 5, width = 6)
p1
p2
dev.off()

plot_pdf_and_png(
    plot = p,
    filename = '22q_5prime_V3__clonalHomeostasis__Sample__count_binning__TRB',
    width = 10,
    height = 6
)






contig_anno_file = 'snakemake/results/22q_5prime_V3/tcr_analysis/objects/22q_5prime_V3_contig_anno.qs'
seurat_infile = 'snakemake/results/22q_5prime_V3/tcr_analysis/objects/22q_5prime_V3_combined_TCR.qs'
seurat_infile_subset = 'snakemake/results/22q_5prime_V3/tcr_analysis/objects/22q_5prime_V3_AnnotatedSeurat_TCR_Tcells.qs'

project_name = ''
sample_exclusion_file = ''
tcr_dir = ''

# Load packages
# ----------------------------------------------------------------------------------------
## Utility
library(tidyverse)
library(qs)
library(readxl)

# Analysis
library(Seurat)
library(scRepertoire)
## library(SCpubr)
# ----------------------------------------------------------------------------------------

# Functions
# ----------------------------------------------------------------------------------------
# Plot figure as PDF and PNG
plot_pdf_and_png = function(plot, filename, width, height) {

  pdf(file = paste0(filename, '.pdf'), width = width, height = height)
  print(plot)
  dev.off()

  png(file = paste0(filename, '.png'), width = width, height = height, res = 600, unit = 'in')
  print(plot)
  dev.off()

}
# ----------------------------------------------------------------------------------------

# Load files
# ------------------------------------------------------------------------------------
contig_anno = qs::qread(contig_anno_file)
combined_TCR = qs::qread(seurat_infile)
seu_tcr_tcells = qs::qread(seurat_infile_subset)
# ------------------------------------------------------------------------------------

# Plotting
# ------------------------------------------------------------------------------------
# Make a figure showing aggregate data in the stacked columns (for Full_Condition)
# https://www.borch.dev/uploads/screpertoire/articles/clonal_dynamics#clonalhomeostasis-examining-clonal-space

# Clonal size by proportion
# TRB only
plot_pdf_and_png(
    plot = clonalHomeostasis(
        seu_tcr_tcells,
        cloneCall = 'gene',
        chain = 'TRB'
    ) + 
    theme(
        axis.text.x = element_text(angle = 90, hjust = 1)
    ) +
    labs(title = 'Stacked Bar Plot of Clone Category (Proportional Thresholds) per Sample (TRB)')
    ,
    filename = '22q_5prime_V3__clonalHomeostasis__Sample__proportion_binning__TRB',
    width = 10,
    height = 6
)
# # Both chains
# plot_pdf_and_png(
#     plot = clonalHomeostasis(
#         seu_tcr_tcells,
#         cloneCall = 'gene',
#         chain = 'both'
#     ) + 
#     theme(
#         axis.text.x = element_text(angle = 90, hjust = 1)
#     )
#     ,
#     filename = '22q_5prime_V3__clonalHomeostasis__Sample__proportion_binning__TRA+TRB',
#     width = 10,
#     height = 6
# )


# Clonal size by counts
clone_size_counts = table(
    seu_tcr_tcells@meta.data$Full_ID,
    seu_tcr_tcells@meta.data$cloneSize
) %>%
as.data.frame.matrix() %>%
rownames_to_column('sample_id') %>%
pivot_longer(
cols = -sample_id,
names_to = "clone_size_category",
values_to = "count"
)

# Plot
inferno_colors <- hcl.colors(n = length(unique(clone_size_counts$clone_size_category)), palette = "inferno")
plot_pdf_and_png(
    plot = ggplot(clone_size_counts, aes(x = sample_id, y = count, fill = clone_size_category)) +
            geom_bar(stat = "identity", color = "black", size = 0.1) +
            scale_fill_manual(values = rev(inferno_colors)) +
            scale_y_continuous(expand = c(0, 0)) +
            labs(
                title = 'Stacked Bar Plot of Clone Category (Count Thresholds) per Sample (TRB)',
                x = "Sample ID",
                y = "Count",
                fill = "Clone Size"
            ) +
            theme_minimal() +
            theme(
                axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
                panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                axis.line = element_line(color = "black"), # add axis lines
                axis.ticks = element_line(color = "black")
            ),
    filename = '22q_5prime_V3__clonalHomeostasis__Sample__count_binning__TRB',
    width = 10,
    height = 6
)

# Clonal size by counts
clone_size_counts = table(
    seu_tcr_tcells@meta.data$Full_Condition,
    seu_tcr_tcells@meta.data$cloneSize
) %>%
as.data.frame.matrix() %>%
rownames_to_column('Condition') %>%
pivot_longer(
cols = -Condition,
names_to = "clone_size_category",
values_to = "count"
)

# Plot
inferno_colors <- hcl.colors(n = length(unique(clone_size_counts$clone_size_category)), palette = "inferno")
plot_pdf_and_png(
    plot = ggplot(clone_size_counts, aes(x = Condition, y = count, fill = clone_size_category)) +
            geom_bar(stat = "identity", color = "black", size = 0.1) +
            scale_fill_manual(values = rev(inferno_colors)) +
            scale_y_continuous(expand = c(0, 0)) +
            labs(
                title = 'Stacked Bar Plot of Clone Category (Count Thresholds) per Condition (TRB)',
                x = "Condition",
                y = "Count",
                fill = "Clone Size"
            ) +
            theme_minimal() +
            theme(
                plot.title = element_text(size = 10),
                axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
                panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                axis.line = element_line(color = "black"), # add axis lines
                axis.ticks = element_line(color = "black")
            ),
    filename = '22q_5prime_V3__clonalHomeostasis__Condition__count_binning__TRB',
    width = 6,
    height = 4
)
