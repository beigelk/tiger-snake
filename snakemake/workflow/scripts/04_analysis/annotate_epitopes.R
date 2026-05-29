# source('renv/activate.R')
seurat_infile = ''
project_name = ''
edit_dist = ''
tbls_base = ''
figs_base = ''
seurat_outfile = ''

args = commandArgs(trailingOnly = TRUE)

nargs = 6
if (length(args) == nargs) {
    seurat_infile = args[1]
    project_name = args[2]
    edit_dist = args[3]
    tbls_base = args[4]
    figs_base = args[5]
    seurat_outfile = args[6]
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
# library(scRepertoire)
library(Trex)
# ###########################################################################################

# ###########################################################################################
# ###########################################################################################
# Read in object
# --------------------------------------------------------------------------------------
s = qs::qread(seurat_infile)
# --------------------------------------------------------------------------------------

# Adjust the databse to only contain entries with a single Epitope.species
# --------------------------------------------------------------------------------------
# Trex.database.orig = Trex.database
Trex.datbase_specific = Trex.database$TRB %>%
  filter(!str_detect(Epitope.species, ";"))

Trex.database$TRB = Trex.datbase_specific
# --------------------------------------------------------------------------------------

# FUNCTION FOR DIFFERENT EDIT DISTANCES
########################################################################################
annotate_epitopes = function(
  seu.obj,
  edit.dist
) {
  # Run the annotation function with a specified edit distance
  # --------------------------------------------------------------------------------------
  seu.obj = annotateDB(
    seu.obj,
    chains = "TRB", 
    edit.distance = edit.dist
  )

  qs::qsave(
    seu.obj,
    paste0(seurat_outfile)
  )
  # --------------------------------------------------------------------------------------

  # Write the epitope species data to a table
  # --------------------------------------------------------------------------------------
  epi_sp = table(seu.obj@meta.data$TRB_Epitope.species, seu.obj@meta.data$Full_Condition) %>% 
    as.data.frame.matrix() %>%
    rownames_to_column('Epitope.species')
  write.table(
    epi_sp,  
    paste0(tbls_base, 'editdist', edit.dist, '__number_of_cells__Full_Condition.tsv'),
    sep = '\t',
    quote = FALSE,
    row.names = FALSE
  )
  # --------------------------------------------------------------------------------------

  # Subset to only keep TCR cells that were annotated
  # --------------------------------------------------------------------------------------
  s_epi_anno = subset(seu.obj, subset = !is.na(TRB_Epitope.species))
  # --------------------------------------------------------------------------------------

  # Make plots of the cloneSize
  # --------------------------------------------------------------------------------------
  plot_pdf_and_png(
    plot = 
      DimPlot(
        s_epi_anno,
        group.by = 'cloneSize',
        split.by = 'Condition'
      ),
    file = paste0(figs_base, 'editdist', edit.dist, '__Full_Condition'),
    height = 5,
    width = 10
  )
  # --------------------------------------------------------------------------------------

  # Show subjects with annotated epitopes
  # --------------------------------------------------------------------------------------
  plot_pdf_and_png(
    plot = 
      DimPlot(
        s_epi_anno,
        group.by = 'Sample_ID',
        split.by = 'Condition'
      ),
    file = paste0(figs_base, 'editdist', edit.dist, '__SubjectID__FullCondition'),
    height = 5,
    width = 12
  )
  # --------------------------------------------------------------------------------------

# Main
annotate_epitopes(
  seu.obj = s,
  edit.dist = edit_dist
)