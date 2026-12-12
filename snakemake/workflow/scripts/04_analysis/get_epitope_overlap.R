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

# Read in object
# --------------------------------------------------------------------------------------
seu = qs::qread(seurat_infile)
# --------------------------------------------------------------------------------------

# Keep only cells with epitope species
# --------------------------------------------------------------------------------------
s = subset(s, subset = !is.na(TRB_Epitope.species))
# --------------------------------------------------------------------------------------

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

    # Subset keeping only cells that had CHD Surgery data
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

# write.table('complete', file = touch_complete)


# # # DEBUG -----------------------------------------
# # library(Seurat)
# # library(scRepertoire)

# s = qs::qread('output/22q_5prime_V3/results/analysis/epitope_analysis/objects/22q_5prime_V3__TCR__anno_epitopes_editdist_2.qs')

# Idents(s) = 'Full_Condition'

# # Subset keeping only cells that had CHD Surgery data
# cells_to_keep = WhichCells(
#     s,
#     ident = c('Control')
# )
# seu_sub = subset(
#     s,
#     cells = cells_to_keep
# )

# # plot
# clonalOverlap(
#     seu_sub,
#     cloneCall = 'strict',
#     group.by = 'Full_ID',
#     method = 'raw',
#     chain = 'TRB'
# ) +
# theme(
#     axis.text.x = element_text(angle = 90)
# )

# seu_sub_sub = subset(seu_sub, subset = !is.na(TRB_Epitope.species))

# # plot
# p = clonalOverlap(
#     seu_sub_sub,
#     cloneCall = 'strict',
#     group.by = 'Full_ID',
#     method = 'raw',
#     chain = 'TRB'
# ) +
# theme(
#     axis.text.x = element_text(angle = 90)
# )
# print(p)

# Subset keeping only cells that had CHD Surgery data
cells_to_keep = WhichCells(
    s,
    ident = c('CH22 + Psychosis')
)
seu_sub = subset(
    s,
    cells = cells_to_keep
)


library(tidyverse)
df = seu_sub@meta.data
# First, create a presence/absence matrix of clonotypes by sample
presence_matrix <- df %>%
  distinct(Full_ID, TRB_Epitope.sequence) %>%  # unique clonotypes per sample
  mutate(present = 1) %>%
  pivot_wider(names_from = Full_ID, values_from = present, values_fill = 0)

# Convert to matrix form (excluding the clonotype column)
mat <- presence_matrix %>%
  select(-TRB_Epitope.sequence) %>%
  as.matrix()

rownames(mat) <- presence_matrix$TRB_Epitope.sequence

# Now compute pairwise intersections: count of shared clonotypes between samples
shared_counts <- t(mat) %*% mat

print(shared_counts)