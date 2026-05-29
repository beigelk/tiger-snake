# GET NUMBER OF PCs TO USE (for FindNeighbors())
# ------------------------------------------------------------------------------
# More quantitative way of determining PCs (vs looking at elbow plot)
# https://github.com/hbctraining/scRNA-seq_online/blob/master/lessons/elbow_plot_metric.md
get_pcs = function(
  seurat.obj
) {
  
  # Determine percent of variation associated with each PC
  pct = seurat.obj[["pca"]]@stdev / sum(seurat.obj[["pca"]]@stdev) * 100
  
  # Calculate cumulative percents for each PC
  cumu = cumsum(pct)
  
  # Determine which PC exhibits cumulative percent
  # greater than 90% and % variation associated with the PC as less than 5
  co1 = which(cumu > 90 & pct < 5)[1]
  
  # Determine the difference between variation of PC and subsequent PC
  co2 = sort(
    which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1),
    decreasing = TRUE
  )[1] + 1
  
  # Minimum of the two calculation
  pcs = min(co1, co2)
  
  return(pcs)
  
}
# ------------------------------------------------------------------------------


#' Filter metadata for IDs matching criteria
#'
#' This function filters a metadata data frame to extract unique IDs based on a
#' specified column and criteria. Supports single or multiple criteria, NA values,
#' and optional inversion (to exclude matches).
#'
#' @param meta Data frame containing metadata (e.g., Seurat metadata or external table).
#' @param col Character. The column name to filter on.
#' @param criteria Vector. The value(s) to filter by. Can include NA.
#' @param invert Logical. If TRUE, rows matching criteria are excluded. Default FALSE.
#'
#' @return Character vector of unique IDs from \code{id.col} that match the criteria.
#'
#' @examples
#' \dontrun{
#' # Keep cells with "T_cell" or "B_cell" in metadata
#' ids <- filter_meta(seu@meta.data, col = "cell_type", criteria = c("T_cell", "B_cell"))
#'
#' # Exclude cells with NA
#' ids <- filter_meta(seu@meta.data, col = "cell_type", criteria = NA, invert = TRUE)
#' }
filter_meta <- function(
    meta,
    col,
    criteria,
    invert = FALSE
) {
    # safety checks
    if (!col %in% colnames(meta)) stop(sprintf("Column %s not found in metadata!", col))

    # Separate NA and non-NA values
    has_na <- any(is.na(criteria))
    non_na <- as.vector(criteria[!is.na(criteria)])

    # colvals <- as.character(meta[[col]])

    ids.to.keep <- meta %>%
        dplyr::filter(
            if (invert) {
                expr <- rep(TRUE, nrow(meta))
                if (length(non_na) > 0) expr <- expr & !(.data[[col]] %in% non_na)
                if (has_na) expr <- expr & !is.na(.data[[col]])
                expr
            } else {
                expr <- rep(FALSE, nrow(meta))
                if (length(non_na) > 0) expr <- expr | (.data[[col]] %in% non_na)
                if (has_na) expr <- expr | is.na(.data[[col]])
                expr
            }
        ) %>%
        dplyr::pull(.data[[col]]) %>%
        unique() %>%
        as.character()

    return(ids.to.keep)
}


#' Filter IDs from an external table for subsetting Seurat
#'
#' This function filters an external table to get a vector of IDs for subsetting a Seurat object.
#' It ensures that only IDs present in the Seurat object are returned.
#'
#' @param tbl Data frame. External table with metadata.
#' @param subset.col Character. Column in the table to filter on.
#' @param subset.criteria Vector. Value(s) to filter by. Can include NA.
#' @param table.id Character. Column in the table containing IDs.
#' @param seu.obj Seurat object. Used to intersect IDs with Seurat metadata.
#' @param seurat.id Character. Column in Seurat metadata for IDs.
#' @param invert Logical. If TRUE, matching rows are excluded. Default FALSE.
#'
#' @return Character vector of unique IDs present in both table and Seurat object.
#'
#' @examples
#' \dontrun{
#' tbl <- read.csv("metadata.csv")
#' ids <- filter_table_ids(tbl, subset.col = "cell_type", subset.criteria = c("T_cell", "B_cell"),
#'                         table.id = "cell_id", seu.obj = seu, seurat.id = "cell_id")
#' }
filter_table_ids <- function(
    tbl,
    subset.col,
    subset.criteria,
    table.id,
    seu.obj,
    seurat.id,
    invert = FALSE
) {
    # trim column names
    colnames(tbl) <- trimws(colnames(tbl))
    
    # safety checks
    if (!subset.col %in% colnames(tbl)) stop(sprintf("Column %s not found in table!", subset.col))
    if (!table.id %in% colnames(tbl)) stop(sprintf("Column %s not found in table!", table.id))
    
    # filter out NA in table.id
    tbl <- tbl %>% dplyr::filter(!is.na(.data[[table.id]]))

    # dynamic filtering
    ids.to.keep <- filter_meta(
        meta = tbl,
        col = subset.col,
        criteria = subset.criteria,
        invert = invert
    )

    # only keep IDs that exist in Seurat metadata
    tbl = tbl %>% dplyr::filter(.data[[subset.col]] %in% c(ids.to.keep))
    ids.to.keep <- intersect(tbl[, table.id], unique(seu.obj@meta.data[, seurat.id]))

    return(ids.to.keep)
}

#' Subset a Seurat object using metadata or an external table
#'
#' This function subsets a Seurat object based on criteria provided either directly
#' from Seurat metadata or from an external table. Supports single or multiple criteria,
#' NA values, and optional inversion to exclude matching cells.
#'
#' @param seu.obj Seurat object to subset.
#' @param seurat.id Character. Column in Seurat metadata to use for identifying cells.
#' @param subset.col Character. Column to filter on (either in Seurat metadata or external table).
#' @param subset.criteria Vector. Value(s) to filter by. Can include NA.
#' @param invert Logical. If TRUE, matching cells are excluded. Default FALSE.
#' @param subset.tbl.file Character or NULL. Path to external table (CSV/TSV). Default NULL.
#' @param table.id Character. Column in external table containing IDs. Required if subset.tbl.file is provided.
#'
#' @return Subsetted Seurat object.
#'
#' @examples
#' \dontrun{
#' # Subset Seurat metadata directly
#' seu.sub <- subset_seurat(seu, seurat.id = "cell_id",
#'                          subset.col = "cell_type",
#'                          subset.criteria = c("T_cell", "B_cell"))
#'
#' # Subset using external table
#' seu.sub <- subset_seurat(seu, seurat.id = "cell_id",
#'                          subset.col = "cell_type",
#'                          subset.criteria = c("T_cell", "B_cell"),
#'                          subset.tbl.file = "metadata.csv",
#'                          table.id = "cell_id")
#'
#' # Invert subset (exclude criteria)
#' seu.sub <- subset_seurat(seu, seurat.id = "cell_id",
#'                          subset.col = "cell_type",
#'                          subset.criteria = "T_cell",
#'                          invert = TRUE)
#' }
subset_seurat <- function(
    seu.obj,
    seurat.id,
    subset.col,
    subset.criteria,
    invert = FALSE,
    subset.tbl.file = NULL,
    table.id = NULL,
    leveling = FALSE
) {
    print(subset.criteria)
    # determine subset list
    if (!is.null(subset.tbl.file) && !is.null(table.id)) {
        # load table
        tbl <- load_table(subset.tbl.file)
        ids.to.keep <- filter_table_ids(
            tbl = tbl,
            subset.col = subset.col,
            subset.criteria = subset.criteria,
            table.id = table.id,
            seu.obj = seu.obj,
            seurat.id = seurat.id,
            invert = invert
        )

        ids.to.keep <- as.character(ids.to.keep)

        ids.to.remove = setdiff(unique(seu.obj@meta.data[, seurat.id]), ids.to.keep)
        seurat.col = seurat.id

    } else {

        # filter from Seurat metadata directly
        if (!subset.col %in% colnames(seu.obj@meta.data)) {
            log_msg(message = sprintf('Column %s not found in Seurat metadata.', subset.col), level = 'INFO')
            stop()
        }

        print(subset.criteria)

        ids.to.keep = filter_meta(
            meta = seu.obj@meta.data,
            col = subset.col,
            criteria = subset.criteria,
            invert = invert
        )

        log_msg(
            message = sprintf(
                'Seurat object has %s total identities in the col to be subset (`%s`):\n\t%s\n',
                length(unique(seu.obj@meta.data[, subset.col])),
                subset.col,
                paste0(sort(unique(seu.obj@meta.data[, subset.col]), na.last = TRUE), collapse = ', ')
            ),
            level = 'INFO'
        )

        ids.to.keep <- as.character(ids.to.keep)

        # Ensure the column values are character, including NA
        seurat.col.values <- as.character(unique(seu.obj@meta.data[, subset.col]))

        # ids.to.remove: everything in the column that is not in ids.to.keep
        ids.to.remove <- seurat.col.values[!(seurat.col.values %in% ids.to.keep)]

        seurat.col = subset.col
    }
    print(seurat.col)

    log_msg(
        message = sprintf(
            'Preparing to subset Seurat object:\n\tColumn for subsetting: %s\n\tCriteria for subsetting: %s\n\tInvert: %s\n',
            subset.col,
            paste0(subset.criteria, collapse = ", "),
            invert
        ),
        level = 'INFO'
    )

    if (length(ids.to.keep) == 0) {
        log_msg(
            message = 'No identities matching the entered information were found. Returning original object.',
            level = 'WARN'
        )
        return(seu.obj)
    }

    print(ids.to.remove)
    log_msg(
        message = sprintf(
            'The following %s identities will be REMOVED:\n\t%s\n',
            length(ids.to.remove),
            paste0(sort(ids.to.remove, na.last = TRUE), collapse = ', ')
        ),
        level = 'INFO'
    )

    log_msg(
        message = sprintf(
            'Seurat total number of cells before subsetting: %s\n',
            ncol(seu.obj)
        ),
        level = 'INFO'
    )
    
    # Subset Seurat
    # ===================
    seu.obj = subset(seu.obj, subset = !!sym(seurat.col) %in% c(ids.to.keep))
    # ===================

    # === Refactor / "Leveling" after subsetting ===
    print(leveling)
    if (!is.null(leveling)) {

        if (identical(leveling, FALSE)) {
            # Skip leveling entirely
            log_msg(sprintf('Skipping leveling for column %s', seurat.col), level = 'INFO')

        } else if (length(leveling) == 1 && leveling == "rev()") {
            # Reverse current levels after subsetting
            print('Relevling')
            current_levels <- levels(seu.obj@meta.data[[seurat.col]])
            print(current_levels)
            kept_levels <- intersect(current_levels, unique(seu.obj@meta.data[[seurat.col]]))
            print(kept_levels)
            new_levels <- rev(kept_levels)

            seu.obj@meta.data[[seurat.col]] <- factor(seu.obj@meta.data[[seurat.col]], levels = new_levels)

        } else if (is.character(leveling)) {
            # Use user-specified order, drop missing items
            new_levels <- leveling[leveling %in% unique(seu.obj@meta.data[[seurat.col]])]
            seu.obj@meta.data[[seurat.col]] <- factor(seu.obj@meta.data[[seurat.col]], levels = new_levels)

        } else {
            # Fallback: keep previous order minus dropped items
            current_levels <- levels(seu.obj@meta.data[[seurat.col]])
            kept_levels <- intersect(current_levels, unique(seu.obj@meta.data[[seurat.col]]))
            seu.obj@meta.data[[seurat.col]] <- factor(seu.obj@meta.data[[seurat.col]], levels = kept_levels)
        }

    } else if (is.null(leveling) && is.null(levels(seu.obj@meta.data[, seurat.col]))) {

        message('No leveling.')

    } else if (is.null(leveling) && !is.null(levels(seu.obj@meta.data[, seurat.col]))) {
        # Default behavior if leveling is NULL
        current_levels <- levels(seu.obj@meta.data[[seurat.col]])
        kept_levels <- intersect(current_levels, unique(seu.obj@meta.data[[seurat.col]]))
        seu.obj@meta.data[[seurat.col]] <- factor(seu.obj@meta.data[[seurat.col]], levels = kept_levels)
    }

    log_msg(
        message = sprintf(
            'Seurat object subset at column %s.\n\tKept the following %s identities:\n\t\t%s',
            seurat.col,
            length(sort(unique(seu.obj@meta.data[, seurat.col]))),
            paste0(sort(unique(seu.obj@meta.data[, seurat.col]), na.last = TRUE), collapse = ', ')
        ),
        level = 'INFO'
    )
    log_msg(
        message = sprintf(
            'Remaining number of cells: %s\n\n\n',
            ncol(seu.obj)
        ),
        level = 'INFO'
    )

    return(seu.obj)
}



# run_diff_exp = function(
#   seu.obj,
#   celltype.col,
#   meta.col,
#   meta_comparison = NULL,
#   group_by = NULL
# ) {
#   DefaultAssay(seu.obj) = "RNA"
  
#   meta = seu.obj@meta.data
  
#   # Optionally subset by group_by columns
#   if (!is.null(group_by)) {
#     # Keep only rows where all group_by columns are non-NA
#     for (gcol in group_by) {
#       seu.obj <- subset(seu.obj, subset = !is.na(get(gcol)))
#     }
#   }
  
#   celltypes  = unique(meta[[celltype.col]])
#   conditions = unique(meta[[meta.col]])
  
#   # If meta_comparison is provided, subset conditions
#   if (!is.null(meta_comparison)) {
#     conditions <- intersect(conditions, meta_comparison)
#   }
  
#   log_msg(
#     message = sprintf(
#       'Identities present in the Seurat object: \n\tCelltypes from column `%s`:\n\t\t%s \n\tConditions from column `%s`:\n\t\t%s',
#       celltype.col,
#       paste0(celltypes, collapse = ", "),
#       meta.col,
#       paste0(conditions, collapse = ", ")
#     ),
#     level = 'INFO'
#   )
  
#   # Combine celltype + meta_col to define identities
#   combo_col = paste0(celltype.col, "__", meta.col)
#   seu.obj@meta.data[[combo_col]] = paste0(meta[[celltype.col]], "__", meta[[meta.col]])
#   Idents(seu.obj) = seu.obj@meta.data[[combo_col]]
  
#   outfile_list = c()
  
#   for (celltype in celltypes) {
#     # Subset to current celltype
#     for (i in 1:(length(conditions) - 1)) {
#       for (j in (i + 1):length(conditions)) {
#         condition1 = conditions[i]
#         condition2 = conditions[j]
        
#         ident1 = paste0(celltype, "__", condition1)
#         ident2 = paste0(celltype, "__", condition2)
        
#         if (!(ident1 %in% Idents(seu.obj))) next
#         if (!(ident2 %in% Idents(seu.obj))) next
        
#         log_msg(
#           message = sprintf(
#             "Running differential expression for `%s` vs `%s` in celltype `%s`",
#             condition1, condition2, celltype
#           ),
#           level = "INFO"
#         )
        
#         de = withCallingHandlers(
#           FindMarkers(
#             object = seu.obj,
#             ident.1 = ident1,
#             ident.2 = ident2,
#             logfc.threshold = 0,
#             min.pct = 0
#           ),
#           message = function(m) log_msg(message = conditionMessage(m), level = "INFO")
#         ) %>%
#           rownames_to_column("gene") %>%
#           dplyr::select("gene", "pct.1", "pct.2", "avg_log2FC", "p_val", "p_val_adj")
        
#         # Construct outfile name
#         clean_celltype = gsub(" ", "_", gsub("/", "-", celltype))
#         outfile_raw = paste0(
#           meta.col, "__", condition1, "_v_", condition2, "__",
#           celltype.col, "__", clean_celltype, ".csv"
#         )
        
#         write.csv(de, outfile_raw, sep = "\t", quote = FALSE, row.names = FALSE)
#         outfile_list = c(outfile_list, outfile_raw)
#       }
#     }
#   }
  
#   return(outfile_list)
# }



differential_expression <- function(
    seu.obj,
    celltype.col,
    meta.col,
    meta_comparison = NULL,
    group_by = NULL,
    outfile_base
) {

  DefaultAssay(seu.obj) <- "RNA"

  # If no group_by, just run DE on the full object
  if (is.null(group_by)) {

    res = run_findmarkers(
        seu.obj = seu.obj,
        celltype.col = celltype.col,
        meta.col = meta.col,
        meta_comparison = meta_comparison,
        outfile_base = outfile_base
    )

    return(res)

  } else if (!is.null(group_by)) {

    # Otherwise, loop over group_by columns
    all_outfiles <- c()
    for (gcol in group_by) {
        unique_vals <- as.character(unique(seu.obj@meta.data[[gcol]]))
        log_msg(
            message = sprintf("Running DE grouped by `%s` with %d unique values: %s",
                gcol,
                length(unique_vals),
                paste0(unique_vals, collapse = ', ')
            ),
        level = "INFO"
        )

        for (val in unique_vals) {
            log_msg(message = sprintf("Subsetting %s == %s", gcol, val), level = "INFO")
            subset_obj = subset(seu.obj, subset = !!sym(gcol) == val)

            outfiles = run_findmarkers(
                subset_obj,
                celltype.col,
                meta.col,
                meta_comparison,
                prefix = paste0(gcol, "__", val),
                outfile_base
            )

            all_outfiles <- c(all_outfiles, outfiles)
        }
    }
  }
  return(all_outfiles)
}

# Helper function: run DE on a given Seurat object subset
run_findmarkers <- function(
    seu.obj,
    celltype.col,
    meta.col,
    meta_comparison = NULL,
    prefix = NULL,
    outfile_base
) {

    dir.create(dirname(outfile_base), showWarnings = FALSE, recursive = TRUE)

    meta <- seu.obj@meta.data
    celltypes <- unique(meta[[celltype.col]])
    conditions <- unique(meta[[meta.col]])

    if (!is.null(meta_comparison)) {
        conditions <- intersect(meta_comparison, conditions)
    }

    combo_col <- paste0(celltype.col, "__", meta.col)
    seu.obj@meta.data[[combo_col]] <- paste0(meta[[celltype.col]], "__", meta[[meta.col]])
    Idents(seu.obj) <- seu.obj@meta.data[[combo_col]]

    outfile_list <- c()

    for (celltype in celltypes) {
        for (i in 1:(length(conditions)-1)) {
        for (j in (i+1):length(conditions)) {
            condition1 <- conditions[i]
            condition2 <- conditions[j]

            ident1 <- paste0(celltype, "__", condition1)
            ident2 <- paste0(celltype, "__", condition2)

            if (!(ident1 %in% Idents(seu.obj))) next
            if (!(ident2 %in% Idents(seu.obj))) next

            log_msg(sprintf("DE: %s vs %s in celltype %s", condition1, condition2, celltype), level="INFO")

            # Try-catch to handle errors gracefully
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
                        message = function(m) log_msg(message = conditionMessage(m), level = "INFO")
                    ) %>%
                    rownames_to_column("gene") %>%
                    dplyr::select("gene", "pct.1", "pct.2", "avg_log2FC", "p_val", "p_val_adj")
                },
                error = function(e) {
                log_msg(
                    message = sprintf(
                    "Skipping DE for `%s` vs `%s` in celltype `%s`: %s",
                    condition1, condition2, celltype, e$message
                    ),
                    level = "INFO"
                )
                return(NULL)
                }
            )

        if (is.null(de)) next  # skip to next comparison
            clean_celltype <- gsub(" ", "_", gsub("/", "-", celltype))
            prefix_str <- if (!is.null(prefix)) paste0(prefix, "__") else ""

            outfile_raw <- paste0(
                outfile_base, '__',
                prefix_str,
                meta.col, "__", condition1, "_v_", condition2, "__",
                celltype.col, "__", clean_celltype, ".tsv")

            outfile_raw = gsub(' ', '_', outfile_raw)

            write.table(de, outfile_raw, sep = "\t", quote = FALSE, row.names = FALSE)
            outfile_list <- c(outfile_list, outfile_raw)
        }
        }
    }

    return(outfile_list)
}
