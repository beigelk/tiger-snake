###############################################################################
# File:           utils_seurat.R
# Purpose:        Utility/helper functions for common Seurat-based tasks across Nextflow R scripts
#
# Description:
#   This file defines general-purpose functions used by multiple pipeline steps in Seurat,
#   such as filtering, dim reduction. differential expression, etc.
#
# Usage:
#   Include this file in R scripts via:
#       source(file.path(Sys.getenv("SCRIPT_DIR", "."), "utils_seurat.R"))
#
# Notes:
#   - Do not run this R file directly.
#   - Keep functions general and side-effect-free if possible.
#   - If adding new functions, document inline.
###############################################################################

# ------------------------------------------------------------------------------
# Dimensionality reduction
# ------------------------------------------------------------------------------

#' Estimate the number of principal components (PCs) to retain
#'
#' Determines an appropriate number of PCs for downstream analysis (e.g.
#' \code{FindNeighbors}) using a heuristic based on explained variance.
#' Combines two criteria:
#' \itemize{
#'   \item Cumulative variance > 90\% and individual PC contribution < 5\%.
#'   \item Elbow-like drop based on successive variance differences.
#' }
#'
#' @param seurat.obj Seurat object containing a computed PCA reduction.
#'
#' @return Integer. Estimated number of PCs to retain.
#'
#' @examples
#' \dontrun{
#' pcs <- get_pcs(seu)
#' }
get_pcs <- function(seurat.obj) {

    pct  <- seurat.obj[["pca"]]@stdev / sum(seurat.obj[["pca"]]@stdev) * 100
    cumu <- cumsum(pct)

    co1 <- which(cumu > 90 & pct < 5)[1]

    co2 <- sort(
        which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1),
        decreasing = TRUE
    )[1] + 1

    pcs <- min(co1, co2)

    return(pcs)
}

# ------------------------------------------------------------------------------
# Seurat preprocessing
# ------------------------------------------------------------------------------

#' Process and optionally filter a Seurat object
#'
#' Applies mitochondrial percentage calculation, optional filtering, and
#' standard preprocessing steps including normalization, feature selection,
#' scaling, PCA, clustering, and UMAP embedding.
#'
#' @param seurat.obj Seurat object.
#' @param nCount.RNA.val Numeric threshold for minimum counts.
#' @param nFeature.RNA.min Numeric minimum feature threshold.
#' @param nFeature.RNA.max Numeric maximum feature threshold.
#' @param percent.mt.val Numeric mitochondrial percentage threshold.
#'
#' @return Processed Seurat object.
process_seurat <- function(
    seurat.obj,
    nCount.RNA.val,
    nFeature.RNA.min,
    nFeature.RNA.max,
    percent.mt.val
) {

    seurat.obj$percent.mt <- PercentageFeatureSet(seurat.obj, pattern = "^MT-")

    if (missing(nCount.RNA.val) &&
        missing(nFeature.RNA.min) &&
        missing(percent.mt.val)) {

        log_message("Processing object without filtering", level = "INFO")

    } else {

        log_message(
            sprintf(
                "Filtering nCount_RNA > %s & nFeature_RNA > %s & nFeature_RNA < %s & percent.mt < %s",
                nCount.RNA.val, nFeature.RNA.min, nFeature.RNA.max, percent.mt.val
            ),
            level = "INFO"
        )

        seurat.obj <- subset(
            seurat.obj,
            subset =
                nCount_RNA > nCount.RNA.val &
                nFeature_RNA > nFeature.RNA.min &
                nFeature_RNA < nFeature.RNA.max &
                percent.mt < percent.mt.val
        )
    }

    seurat.obj <- seurat.obj %>%
        NormalizeData() %>%
        FindVariableFeatures() %>%
        ScaleData() %>%
        RunPCA()

    pcs <- get_pcs(seurat.obj)

    seurat.obj <- seurat.obj %>%
        FindNeighbors(dims = 1:pcs) %>%
        FindClusters() %>%
        RunUMAP(dims = 1:pcs, reduction = "pca")

    return(seurat.obj)
}

# ------------------------------------------------------------------------------
# QC plotting
# ------------------------------------------------------------------------------

#' Generate QC plots for a Seurat object
#'
#' Produces UMAP clustering and violin plots of key QC metrics and saves
#' them to a PDF file.
#'
#' @param seurat.obj Seurat object.
#' @param filename Character. Output PDF file path.
#'
#' @return NULL (file written to disk).
make_qc_plots <- function(seurat.obj, filename, plot.label = "No filtering") {

    sample <- seurat.obj@project.name

    DefaultAssay(seurat.obj) <- "RNA"

    umap.clust <- DimPlot(seurat.obj, group.by = "seurat_clusters") +
        labs(title = sample, subtitle = plot.label)

    vln.rna <- plot_grid(
        ggplot() +
            labs(title = sample, subtitle = plot.label) +
            theme(plot.title = element_text(size = 15, vjust = -0.5, face = "bold")),
        VlnPlot(seurat.obj, features = c("nCount_RNA", "nFeature_RNA", "percent.mt")),
        ncol = 1,
        rel_heights = c(0.05, 1)
    )

    pdf(file = filename, width = 10, height = 8)
    print(umap.clust)
    print(vln.rna)
    dev.off()
}

# ------------------------------------------------------------------------------
# Differential expression (cell-level)
# ------------------------------------------------------------------------------

#' Run differential expression analysis using Seurat
#'
#' Performs pairwise differential expression testing between conditions within
#' each cell type using \code{FindMarkers}. Optionally stratifies the analysis
#' by additional metadata columns.
#'
#' @param seu.obj Seurat object.
#' @param celltype.col Character. Column defining cell types.
#' @param meta.col Character. Column defining conditions.
#' @param meta_comparison Character vector or NULL. Subset of conditions to compare.
#' @param group_by Character vector or NULL. Columns to stratify analysis by.
#' @param outfile_base Character. Base path for output files.
#'
#' @return Character vector of output file paths.
differential_expression <- function(
    seu.obj,
    celltype.col,
    meta.col,
    meta_comparison = NULL,
    group_by = NULL,
    outfile_base
) {

    DefaultAssay(seu.obj) <- "RNA"

    if (is.null(group_by)) {

        return(run_findmarkers(
            seu.obj          = seu.obj,
            celltype.col     = celltype.col,
            meta.col         = meta.col,
            meta_comparison  = meta_comparison,
            outfile_base     = outfile_base
        ))
    }

    all_outfiles <- c()

    for (gcol in group_by) {

        unique_vals <- as.character(unique(seu.obj@meta.data[[gcol]]))

        log_message(
            sprintf(
                "Running DE grouped by `%s` with %d values: %s",
                gcol, length(unique_vals), paste(unique_vals, collapse = ", ")
            ),
            level = "INFO"
        )

        for (val in unique_vals) {

            log_message(sprintf("Subsetting %s == %s", gcol, val), level = "INFO")

            subset_obj <- subset(seu.obj, subset = !!sym(gcol) == val)

            outfiles <- run_findmarkers(
                seu.obj         = subset_obj,
                celltype.col    = celltype.col,
                meta.col        = meta.col,
                meta_comparison = meta_comparison,
                prefix          = paste0(gcol, "__", val),
                outfile_base    = outfile_base
            )

            all_outfiles <- c(all_outfiles, outfiles)
        }
    }

    return(all_outfiles)
}

#' Helper: run Seurat FindMarkers across cell types and conditions
#'
#' Internal helper for \code{differential_expression}. Iterates over all
#' cell types and condition pairs, performs differential expression, and
#' writes results to disk.
#'
#' @param seu.obj Seurat object.
#' @param celltype.col Character. Cell type column.
#' @param meta.col Character. Condition column.
#' @param meta_comparison Character vector or NULL.
#' @param prefix Character or NULL. Prefix for output files.
#' @param outfile_base Character. Output base path.
#'
#' @return Character vector of output file paths.
run_findmarkers <- function(
    seu.obj,
    celltype.col,
    meta.col,
    meta_comparison = NULL,
    prefix = NULL,
    outfile_base
) {

    dir.create(dirname(outfile_base), recursive = TRUE, showWarnings = FALSE)

    meta       <- seu.obj@meta.data
    celltypes  <- unique(meta[[celltype.col]])
    conditions <- unique(meta[[meta.col]])

    if (!is.null(meta_comparison)) {
        conditions <- intersect(meta_comparison, conditions)
    }

    combo_col <- paste0(celltype.col, "__", meta.col)
    seu.obj@meta.data[[combo_col]] <- paste0(meta[[celltype.col]], "__", meta[[meta.col]])
    Idents(seu.obj) <- seu.obj@meta.data[[combo_col]]

    outfile_list <- c()

    for (celltype in celltypes) {
        for (i in 1:(length(conditions) - 1)) {
        for (j in (i + 1):length(conditions)) {

            condition1 <- conditions[i]
            condition2 <- conditions[j]

            ident1 <- paste0(celltype, "__", condition1)
            ident2 <- paste0(celltype, "__", condition2)

            if (!(ident1 %in% Idents(seu.obj))) next
            if (!(ident2 %in% Idents(seu.obj))) next

            log_message(
                sprintf("DE: %s vs %s in celltype %s", condition1, condition2, celltype),
                level = "INFO"
            )

            de <- tryCatch(
                {
                    withCallingHandlers(
                        FindMarkers(
                            object = seu.obj,
                            ident.1 = ident1,
                            ident.2 = ident2,
                            logfc.threshold = 0,
                            min.pct = 0
                        ),
                        message = function(m)
                            log_message(conditionMessage(m), level = "MSG")
                    ) %>%
                        rownames_to_column("gene") %>%
                        dplyr::select(gene, pct.1, pct.2, avg_log2FC, p_val, p_val_adj)
                },
                error = function(e) {
                    log_message(
                        sprintf(
                            "Skipping `%s` vs `%s` in `%s`: %s",
                            condition1, condition2, celltype, e$message
                        ),
                        level = "WARN"
                    )
                    return(NULL)
                }
            )

            if (is.null(de)) next

            clean_celltype <- gsub(" ", "_", gsub("/", "-", celltype))
            prefix_str     <- if (!is.null(prefix)) paste0(prefix, "__") else ""

            outfile <- paste0(
                outfile_base, "__",
                prefix_str,
                meta.col, "__", condition1, "_v_", condition2, "__",
                celltype.col, "__", clean_celltype, ".tsv"
            )

            outfile <- gsub(" ", "_", outfile)

            write.table(de, outfile, sep = "\t", quote = FALSE, row.names = FALSE)

            outfile_list <- c(outfile_list, outfile)
        }}
    }

    return(outfile_list)
}

# ------------------------------------------------------------------------------
# Differential expression (pseudobulk / DESeq2)
# ------------------------------------------------------------------------------

#' Run pseudobulk differential expression using DESeq2
#'
#' Aggregates counts per sample and performs differential expression using
#' \code{DESeq2}. Supports optional grouping across metadata variables.
#'
#' @param seu.obj Seurat object.
#' @param sample.col Character. Sample identifier column.
#' @param celltype.col Character. Cell type column.
#' @param meta.col Character. Condition column.
#' @param meta_comparison Character vector or NULL.
#' @param group_by Character vector or NULL.
#' @param min.cells Integer. Minimum cells per sample.
#' @param outfile_base Character. Output base path.
#'
#' @return Character vector of output file paths.
pseudobulk_differential_expression <- function(
    seu.obj,
    sample.col,
    celltype.col,
    meta.col,
    meta_comparison = NULL,
    group_by = NULL,
    min.cells = 10,
    outfile_base
) {

    DefaultAssay(seu.obj) <- "RNA"

    if (is.null(group_by)) {
        return(run_deseq(
            seu.obj         = seu.obj,
            sample.col      = sample.col,
            celltype.col    = celltype.col,
            meta.col        = meta.col,
            meta_comparison = meta_comparison,
            min.cells       = min.cells,
            outfile_base    = outfile_base
        ))
    }

    all_outfiles <- c()

    for (gcol in group_by) {

        unique_vals <- as.character(unique(seu.obj@meta.data[[gcol]]))

        log_message(
            sprintf(
                "Running pseudobulk DE grouped by `%s` (%d values)",
                gcol, length(unique_vals)
            ),
            level = "INFO"
        )

        for (val in unique_vals) {

            subset_obj <- subset(seu.obj, subset = !!sym(gcol) == val)

            outfiles <- run_deseq(
                seu.obj         = subset_obj,
                sample.col      = sample.col,
                celltype.col    = celltype.col,
                meta.col        = meta.col,
                meta_comparison = meta_comparison,
                min.cells       = min.cells,
                prefix          = paste0(gcol, "__", val),
                outfile_base    = outfile_base
            )

            all_outfiles <- c(all_outfiles, outfiles)
        }
    }

    return(all_outfiles)
}

# ------------------------------------------------------------------------------
# Project naming
# ------------------------------------------------------------------------------

#' Construct a standardized project name
#'
#' Builds a project identifier string from two Seurat objects and their
#' associated filtering criteria, along with a version tag.
#'
#' @param seu.name.1 Character. Name of first dataset.
#' @param seu.obj.1.criteria List. Criteria applied to first dataset.
#' @param seu.name.2 Character. Name of second dataset.
#' @param seu.obj.2.criteria List. Criteria applied to second dataset.
#' @param project.version Character. Version string.
#'
#' @return Character. Constructed project name.
make_project_name <- function(
    seu.name.1,
    seu.obj.1.criteria,
    seu.name.2,
    seu.obj.2.criteria,
    project.version
) {

    project.name <- paste0(
        seu.name.1,
        stringr::str_remove(
            paste0("_", paste(unname(unlist(seu.obj.1.criteria)), collapse = "_")),
            "_+$"
        ),
        "__and__",
        seu.name.2,
        stringr::str_remove(
            paste0("_", paste(unname(unlist(seu.obj.2.criteria)), collapse = "_")),
            "_+$"
        ),
        "__",
        project.version
    )

    return(project.name)
}

