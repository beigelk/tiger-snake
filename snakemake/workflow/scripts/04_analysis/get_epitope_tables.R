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

# Read in object
# --------------------------------------------------------------------------------------
seu = qs::qread(seurat_infile)
# --------------------------------------------------------------------------------------

# Write the epitope species data to a table
# --------------------------------------------------------------------------------------
epi_sp = table(seu@meta.data$TRB_Epitope.species, seu@meta.data$Full_Condition) %>% 
    as.data.frame.matrix() %>%
    rownames_to_column('Epitope.species')
write.table(
    epi_sp,  
    paste0(tbls_base, 'editdist', edit_dist, '__number_of_cells__Full_Condition.tsv'),
    sep = '\t',
    quote = FALSE,
    row.names = FALSE
)
# --------------------------------------------------------------------------------------

# Write the epitope species data to a table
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

  epi_sp = table(seu_sub@meta.data$TRB_Epitope.species, seu_sub@meta.data$cloneSize) %>% 
    as.data.frame.matrix() %>%
    rownames_to_column('Epitope.species')
  write.table(
    epi_sp,  
    paste0(tbls_base, 'editdist', edit_dist, '__number_of_cells__', group, '__cloneSize', '.tsv'),
    sep = '\t',
    quote = FALSE,
    row.names = FALSE
  )

}

# --------------------------------------------------------------------------------------

# Write the epitope species data to a table
# --------------------------------------------------------------------------------------
# Add new metadata catefory for condition (Full_Condition) and cloneSize
seu@meta.data[, 'Full_Condition__cloneSize'] = paste0(seu@meta.data[, 'Full_Condition'], '__', seu@meta.data[, 'cloneSize'])
for (group in unique(seu@meta.data[, 'Full_Condition__cloneSize'])) {

  print(group)

  Idents(seu) = 'Full_Condition__cloneSize'

  # Identify cells in this group
  cells_to_keep = WhichCells(
    seu, 
    ident = c(group)
  )

  # Subset keeping only cells that had CHD Surgery data
  seu_sub = subset(
    seu,
    cells = cells_to_keep
  )

  epi_sp = table(seu_sub@meta.data$TRB_Epitope.species, seu_sub@meta.data$Full_ID) %>% 
    as.data.frame.matrix() %>%
    rownames_to_column('Epitope.species')

  write.table(
    epi_sp,  
    paste0(tbls_base, 'editdist', edit_dist, '__number_of_cells_per_epitope__by_', str_split(group, " \\(")[[1]][1], '.tsv'),
    sep = '\t',
    quote = FALSE,
    row.names = FALSE
  )
}

# --------------------------------------------------------------------------------------

write.table('complete', file = touch_complete)