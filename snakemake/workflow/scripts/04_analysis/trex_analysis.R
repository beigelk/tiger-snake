

# source('renv/activate.R')
seurat_infile = ''
project_name = ''
seurat_outfile = ''
# args = commandArgs(trailingOnly = TRUE)
print(.libPaths())
nargs = 3
if (length(args) == nargs) {
    seurat_infile = args[1]
    project_name = args[2]
    seurat_outfile = args[3]
} else if (length(args) != nargs) {
    stop(paste(nargs, ' REQUIRED,', length(args), 'SUPPLIED'), call. = FALSE)
}


# Following this process: https://www.borch.dev/uploads/screpertoire/articles/trex


# Utility
library(tidyverse)
library(qs)

# Analysis
library(Seurat)
# library(scRepertoire)
library(Trex)

s = qs::qread(seurat_infile)

colorblind_vector <- hcl.colors(n=7, palette = "inferno", fixup = TRUE)
Seurat::DimPlot(s, group.by = "cloneSize") +
    scale_color_manual(values=rev(colorblind_vector[c(1,3,4,5,7)]))
dev.off()

scRepertoire::clonalCompare(s, 
                  top.clones = 20, 
                  samples = c("CH22", "CH22 + Psychosis"), 
                  cloneCall="aa", 
                  graph = "alluvial")
dev.off()

hyperexp_clones = s@meta.data %>% filter(cloneSize == 'Hyperexpanded (100 < X <= 565)') %>% unique()

# CoNGAfy will generate representative cells using either the mean or PCA dim space to
# identify a single cell that has the minimum Euclidean disance across a clone.
s_conga = CoNGAfy(
  s,
  method = 'dist'
)

# Some of the CTaa sequences have two aa sequences separated by a semicolon.
# These are too long because runTrex cannot accept aa sequences > 60
# Call stack summary:
# runTrex() -> maTrex() -> checkLength(TCR[[1]])
# https://github.com/BorchLab/Trex/blob/484d1acad8f5ba8bc673cb8b95c90b7444bc4d1d/R/runTrex.R#L75
# https://github.com/BorchLab/Trex/blob/484d1acad8f5ba8bc673cb8b95c90b7444bc4d1d/R/runTrex.R#L32
# https://github.com/BorchLab/Trex/blob/484d1acad8f5ba8bc673cb8b95c90b7444bc4d1d/R/utils.R#L98
# In checkLength():
    # stop("Models have been trained on cdr3 sequences 
    #      less than 60 amino acid residues. Please
    #      filter the larger sequences before running")
# Debug reminder:
#   y = getTCR(s, chains = 'both')
#   checkLength(y[[1]]) # throws error re: aa lengh
normalize_clonotype <- function(clono_vector) {
  sapply(clono_vector, function(clono) {
    parts <- str_split(clono, '_')[[1]]
    tcra <- parts[1]
    tcrb <- parts[2]

    if (grepl(";", tcra)) {
      tcra <- str_split(tcra, ';')[[1]][1]  # take first part before ;
    }
    if (grepl(";", tcrb)) {
      tcrb <- str_split(tcrb, ';')[[1]][1]  # take first part before ;
    }

    paste0(tcra, '_', tcrb)
  }, USE.NAMES = FALSE)
}

# Run funciton
s_conga@meta.data$CTaa = normalize_clonotype(s_conga@meta.data$CTaa)

# There are still some cells with clonotypes < 60 amino acids. 
# Because the model was trained on < 60 amino acids, we will need to remove aa seqs > 60.
s_conga_subset = subset(s_conga, cells = rownames(s_conga@meta.data)[nchar(s_conga@meta.data$CTaa) <= 60])
# s_conga_subset = subset(s_conga, cells = rownames(s_conga@meta.data)[nchar(s_conga@meta.data$CTaa) <= 60][1:900])

print("Starting: runTrex for 1000 cells.")
print(Sys.time())
# Run the Trex algorithm, which returns the encoded values
# DOWNSAMPLE 10000
CoNGA.seurat = runTrex(
  subset(s_conga_subset, downsample = 1000), 
  chains = "TRB",
  encoder.model = "VAE", 
  encoder.input = "KF",
  reduction.name = "Trex.KF")
print("Completed: runTrex for 1000 cells.")
print(Sys.time())

qs::qsave(CoNGA.seurat, paste0('snakemake/results/', project_name, '/trex_conga/objects/CoNGA_Seurat_downsampled_1000.qs'))
print("Saved: object of runTrex for 1000 cells.")
print(Sys.time())

print("Starting: runTrex for 10000 cells.")
print(Sys.time())
# Run the Trex algorithm, which returns the encoded values
# DOWNSAMPLE 10000
CoNGA.seurat = runTrex(
  subset(s_conga_subset, downsample = 10000), 
  chains = "TRB",
  encoder.model = "VAE", 
  encoder.input = "KF",
  reduction.name = "Trex.KF")
print("Completed: runTrex for 10000 cells.")
print(Sys.time())

qs::qsave(CoNGA.seurat, paste0('snakemake/results/', project_name, '/trex_conga/objects/CoNGA_Seurat_downsampled_10000.qs'))
print("Saved: object of runTrex for 10000 cells.")
print(Sys.time())

# Run the Trex algorithm, which returns the encoded values
# DOWNSAMPLE 50000
print("Starting: runTrex for 50000 cells.")
print(Sys.time())
CoNGA.seurat = runTrex(
  subset(s_conga_subset, downsample = 50000), 
  chains = "TRB",
  encoder.model = "VAE", 
  encoder.input = "KF",
  reduction.name = "Trex.KF")
print("Completed: runTrex for 50000 cells.")
print(Sys.time())

qs::qsave(CoNGA.seurat, paste0('snakemake/results/', project_name, '/trex_conga/objects/CoNGA_Seurat_downsampled_50000.qs'))
print("Saved: object of runTrex for 50000 cells.")
print(Sys.time())

# Run the Trex algorithm, which returns the encoded values
# ALL CELLS
print("Starting: runTrex for ALL cells.")
print(Sys.time())
CoNGA.seurat = runTrex(
  s_conga_subset, 
  chains = "TRB",
  encoder.model = "VAE", 
  encoder.input = "KF",
  reduction.name = "Trex.KF")
print("Completed: runTrex for ALL cells.")
print(Sys.time())

qs::qsave(CoNGA.seurat, paste0('snakemake/results/', project_name, '/trex_conga/objects/CoNGA_Seurat_all_cells.qs'))
print("Saved: object of runTrex for all cells.")
print(Sys.time())



CoNGA.seurat = qs::qread(paste0('snakemake/results/', project_name, '/trex_conga/objects/CoNGA_Seurat_downsampled_50000.qs'))

CoNGA.seurat = CoNGA.seurat %>%
  FindNeighbors(reduction = "Trex.KF") %>%
  FindClusters(algorithm = 3)

CoNGA.seurat = RunUMAP(
  CoNGA.seurat, 
  reduction = "Trex.KF", 
  dims = 1:20, 
  reduction.name = 'Trex.umap', 
  reduction.key = 'trexUMAP_')

DimPlot(CoNGA.seurat, reduction = "Trex.umap") #+ NoLegend()
dev.off()

CoNGA.seurat = annotateDB(
  CoNGA.seurat, 
  chains = "TRB"
)

s = annotateDB(
  s,
  chains = "TRB", 
  edit.distance = 2
)

pdf('Trex_UMAP_annotateDB.pdf', height = 10, width = 20)
DimPlot(
  CoNGA.seurat, 
  reduction = "Trex.umap", 
  group.by = "TRB_Epitope.species") + 
  theme(plot.title = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 4), ncol = 1))

DimPlot(
  s, 
  reduction = "rna.umap", 
  group.by = "TRB_Epitope.species") + 
  theme(plot.title = element_blank())
dev.off()




normalize_clonotype <- function(clono_vector) {
  sapply(clono_vector, function(clono) {
    parts <- str_split(clono, '_')[[1]]
    tcra <- parts[1]
    tcrb <- parts[2]

    if (grepl(";", tcra)) {
      tcra <- str_split(tcra, ';')[[1]][1]  # take first part before ;
    }
    if (grepl(";", tcrb)) {
      tcrb <- str_split(tcrb, ';')[[1]][1]  # take first part before ;
    }

    paste0(tcra, '_', tcrb)
  }, USE.NAMES = FALSE)
}

# Run funciton
s@meta.data$CTaa = normalize_clonotype(s@meta.data$CTaa)

# There are still some cells with clonotypes < 60 amino acids. 
# Because the model was trained on < 60 amino acids, we will need to remove aa seqs > 60.
s = subset(s, cells = rownames(s@meta.data)[nchar(s@meta.data$CTaa) <= 60])

# Running Trex (runTrex) without CoNGAfying first
Idents(s) = 'Full_Condition'
s_trex = runTrex(
  subset(s, downsample = 500), 
  chains = "TRB",
  encoder.model = "VAE", 
  encoder.input = "KF",
  reduction.name = "Trex.KF")

s_trex = annotateDB(
  s_trex,
  chains = "TRB", 
  edit.distance = 2)

pdf('Trex_UMAP_annotateDB.pdf', height = 10, width = 10)
DimPlot(
  s_trex, 
  reduction = "umap", 
  group.by = "TRB_Epitope.species") + 
  theme(plot.title = element_blank())
dev.off()

# Running Trex (runTrex) without CoNGAfying first
Idents(s) = 'Full_Condition'
s_trex = runTrex(
  subset(s, downsample = 10000), 
  chains = "TRB",
  encoder.model = "VAE", 
  encoder.input = "KF",
  reduction.name = "Trex.KF")

s_trex = annotateDB(
  s_trex,
  chains = "TRB", 
  edit.distance = 2)

pdf('Trex_UMAP_annotateDB_10k_cells_per_Full_Condition.pdf', height = 20, width = 40)
DimPlot(
  s_trex, 
  reduction = "umap",
  pt.size = 4,
  group.by = "TRB_Epitope.species") + 
  theme(plot.title = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 2))
dev.off()

pdf('Trex_UMAP_annotateDB_10k_cells_per_Full_Condition.pdf', height = 20, width = 50)
DimPlot(
  s_trex, 
  reduction = "umap",
  split.by = 'cloneSize',
  pt.size = 4,
  group.by = "TRB_Epitope.species") + 
  theme(plot.title = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 2))
dev.off()

pdf('Trex_UMAP_annotateDB_10k_cells_per_Full_Condition.pdf', height = 20, width = 50)
DimPlot(
  subset(s_trex, subset = Full_Condition == 'CH22'), 
  reduction = "umap",
  split.by = 'cloneSize',
  pt.size = 4,
  group.by = "TRB_Epitope.species") + 
  theme(plot.title = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 2))
DimPlot(
  subset(s_trex, subset = Full_Condition == 'CH22 + Psychosis'), 
  reduction = "umap",
  split.by = 'cloneSize',
  pt.size = 4,
  group.by = "TRB_Epitope.species") + 
  theme(plot.title = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 2))
dev.off()


