#' Installs
#' BiocManager::install(c('BiocGenerics', 'DelayedArray', 'DelayedMatrixStats', 'limma', 'lme4', 'S4Vectors', 'SingleCellExperiment', 'SummarizedExperiment', 'batchelor', 'HDF5Array', 'ggrastr'))
#' install.packages("devtools")
#' remotes::install_github("bnprks/BPCells/r")
#' devtools::install_github('cole-trapnell-lab/monocle3')
#' 
#' 
#' 
#' 

# Packages
# --------------------------------------------------------------------
# Functionality
library(qs2)
library(tidyverse)
library(stringr)
library(xfun)
library(ggplot2)

# Single cell
library(Seurat)
library(SeuratWrappers)
library(monocle3)
# --------------------------------------------------------------------


# Params
# --------------------------------------------------------------------
project              <- '22q__B_and_T_cells'
seurat_object        <- 'output/22q_5prime_V3.1/results/04_analysis/MAIN_ANALYSIS_ALL/objects/22q_5prime_V3.1__MAIN_ANALYSIS_ALL__Seurat.qs'
assignment_file      <- 'results/22q__B_and_T_cells/input/partition_assignments.txt'
normalization_method <- 'standard' 
integration_method   <- 'harmony'
umap_name            <- 'umap'
assay                <- ''
resolution           <- ''
partition_trajectory <- TRUE
final_storage        <- ''
lib_path             <- ''
provide              <- ''
annotate             <- ''
ident                <- 'Monaco_celltype_level_4'
# --------------------------------------------------------------------


# DIRECTORIES
# --------------------------------------------------------------------
base_directory = paste0('results/', project, '/analysis/trajectory_analysis')
cds_dir <- paste0(base_directory, '/cds/')
fig_dir <- paste0(base_directory, '/figures/')
dir.create(cds_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
# --------------------------------------------------------------------

# FUNCTIONS
######################################################################
# DEFINE PARTITIONS BASED ON CLUSTER ANNOTATION FILE
# --------------------------------------------------------------------
define_partitions <- function(
    seurat.object,
    partition.trajectory,
    cluster.scheme,
    assignment.file
) {
    print('Defining partitions.')

    # Need to define the paritions
    partitions <- ''
    
    # If there is a user-supplied partition file, use that info to define partitions
    if (partition.trajectory) {
        # read the table (cluster_annotation_file)
        partitions <- read.table(assignment.file, header = TRUE, sep = '\t') %>%
            mutate_if(is.character, as.factor) %>%
            mutate_if(is.integer, as.factor)

        # Check that there are no clusters ('celltypes') assigned to multiple partitions
        partitions <- partitions %>%
            select(!!sym(cluster.scheme), partition) %>%
            distinct()
        
        if (anyDuplicated(partitions[, cluster.scheme]) != 0) {
            stop(
                paste0(
                    "Each 'celltype' must only belong to ONE partition. \
                    Please fix '", assignment.file, "' file and re-run."
                )
            )
        } else {
            print(partitions)
        }
    }

    # If there is not a user-supplied partition file, assign everything to the same partition
    if (!partition.trajectory) {    
        # Using the levels of clusters in the chosen cluster scheme, make a table where all clusters are listed and have partition = 1
        partitions <- tibble(
            !!cluster.scheme := unique(as.character(seurat.object@meta.data[[cluster.scheme]])), partition = 1) %>%
                mutate_if(is.character, as.factor) %>%
                mutate_if(is.integer, as.factor)
    }

    # use the partition info to add a new metadata column of the partition designation
    meta.new <- seurat.object@meta.data %>%
        left_join(
            partitions %>% select(!!sym(cluster.scheme), partition),
            by = join_by(!!sym(cluster.scheme) == !!sym(cluster.scheme))
        )
    
    seurat.object <- AddMetaData(seurat.object, metadata = meta.new$partition, col.name = 'partition')

    return(seurat.object)
}
# --------------------------------------------------------------------

# CONSTRUCT A cell_data_set OBJECT FOR MONOCLE3 ANALYSIS
# --------------------------------------------------------------------
make_cds <- function(
    seurat.object,
    cluster.scheme,
    norm.method,
    int.method,
    redux.umap
) {
    # Make a new reduction named 'pca' from the specified reduction (monocle3 doesn't like custom reduction names)
    seurat.object@reductions$pca <- seurat.object@reductions[[paste0(norm.method, '.pca')]]

    # Make a new reduction named 'umap' from the specified reduction (monocle3 doesn't like custom reduction names)
    seurat.object@reductions$umap <- seurat.object@reductions[[redux.umap]]

    # Make cell_data_set
    cds <- as.cell_data_set(seurat.object)

    # Get partition info from the seurat object
    recreate.partitions <- seurat.object@meta.data$partition

    # Get cluster info from the seurat object
    list.cluster <- seurat.object@meta.data[[cluster.scheme]]

    # Set names and make factors
    #print(cds@colData@rownames)
    names(recreate.partitions) <- cds@colData@rownames
    recreate.partitions <- as.factor(recreate.partitions)

    # Assign the partititons and clusters to the UMAP
    cds@clusters@listData[["UMAP"]][["partitions"]] <- recreate.partitions
    cds@clusters@listData[["UMAP"]][["clusters"]] <- list.cluster

    # Add the cell embeddings from the seurat object to the cell_data_set
    cds@int_colData@listData[["reducedDims"]]@listData[["UMAP"]] <- seurat.object@reductions$umap@cell.embeddings

    return(cds)
}
# --------------------------------------------------------------------

# RUN MONOCLE TRAJECTORY ANALYSIS
# --------------------------------------------------------------------
trajectory_analysis <- function(
    cds,
    cluster.scheme,
    partition.trajectory
) {
    print('Running trajectory analysis.')
    
    if (partition.trajectory == 'y')
    {
        cds <- learn_graph(cds, use_partition = TRUE)
    }

    if (partition.trajectory == 'n')
    {
        cds <- learn_graph(cds, use_partition = FALSE)
    }

    png(
        filename = paste0(fig_dir, project, '_monocle3_clusters.png'),
        height = 2000,
        width = 2700,
        res = 300
    )
    # Generate plot
    print(
        plot_cells(cds,
            color_cells_by = cluster.scheme,
            label_groups_by_cluster = FALSE,
            label_branch_points = TRUE,
            label_roots = TRUE,
            label_leaves = TRUE,
            group_label_size = 6,
            graph_label_size = 4
        )
    )
    dev.off()

    png(
        filename = paste0(fig_dir, project, '_monocle3_partitions.png'),
        height = 2000,
        width = 2700,
        res = 300
    )
    # Generate plot
    print(
        plot_cells(cds,
            color_cells_by = 'partition',
            label_groups_by_cluster = FALSE,
            label_branch_points = TRUE,
            label_roots = TRUE,
            label_leaves = TRUE,
            group_label_size = 6,
            graph_label_size = 4
        )
    )
    dev.off()

    return(cds)
}
# --------------------------------------------------------------------

# SAVE THE cell_Data_set OBJECT AS qs2 AND/OR rds
# --------------------------------------------------------------------
save_cds <- function(
    cds,
    final.storage
) {
    core_name <- paste0(cds_dir, project, '_monocle3_cds')
    f_name = paste0(core_name, '.qs2')
    qs2::qs_save(cds, f_name)
}
# --------------------------------------------------------------------
######################################################################

# GET SEURAT OBJECT EXTENSION AND LOAD SEURAT OBJECT
# --------------------------------------------------------------------
print('Importing seurat object.')
s = qs::qread(seurat_object)
# --------------------------------------------------------------------

# DEFINE ARGUMENTS + VARIABLES
# --------------------------------------------------------------------
# Determine the assay to be used
if (normalization_method == 'sct') {
    assay = 'SCT'
}

if (normalization_method == 'standard') {
    assay = 'RNA'
}

# Set assay and idents
DefaultAssay(s) <- assay
Idents(object = s) <- ident
# --------------------------------------------------------------------


# MAIN FUNCTION CALLS
# --------------------------------------------------------------------
# Trajectory analysis - define partitions
s = define_partitions(
	s,
	partition_trajectory,
	ident,
	assignment_file
)

# Run Monocle3
cds_obj = make_cds(s, ident, normalization_method, integration_method, umap_name)
cds_obj = trajectory_analysis(cds_obj, ident, partition_trajectory)
save_cds(cds_obj, final_storage_method)
# --------------------------------------------------------------------
