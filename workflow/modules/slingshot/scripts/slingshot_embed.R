###############################################################################
# Rule:     slingshot_embed
# Purpose:  Cells of one lineage group and one comparison, their embedding,
#           the clusters Slingshot uses and the start cluster
#
# Description:
#   Sections 1 ("Cells and embedding") of slingshot-pipeline's
#   trajectory_analysis.Rmd. The config check of 00_inspect_object.R comes
#   first: a missing column, cell type, condition level or sample column
#   stops the job with the values the object has. The group's cells of the
#   two compared conditions are kept; with reembed they get their own
#   variable genes, PCA (optionally Harmony on the sample column) and UMAP.
#   Slingshot clusters are cluster_col, else the cell types when the group
#   has at least three, else Louvain clusters of the group (FindClusters);
#   clusters below min_cluster_cells are dropped. The start cluster is
#   start_cluster, else the one with the highest mean z-scored expression of
#   naive_markers. The condiments imbalance score shows where the two
#   conditions do not mix.
#
# Methods:
#   Cells of the lineage group from the two compared conditions were taken
#   from the analysis object. Their counts were log-normalized, the most
#   variable genes were selected, scaled and summarised by PCA, and a UMAP was
#   computed on the PCA (or on Harmony-corrected PCA, correcting for sample,
#   when integration was harmony). Slingshot clusters were the annotated cell
#   types when the group had at least three, otherwise Louvain clusters of
#   the group's cells; small clusters were removed. The start cluster was the
#   one set in the configuration, or the cluster with the highest mean
#   z-scored expression of naive-cell markers. Local imbalance between the two
#   conditions was scored with condiments imbalance_score on the UMAP.
#
# Inputs:   seurat_obj (analysis object, qs2)
# Params:   unit (group, condition_col, control_level, disease_level,
#           settings), figure_prefix
# Outputs:  sce (SingleCellExperiment, qs2), naive_scores, cells_per_cluster
#           (TSV), figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(condiments)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))

ss <- slingshot_unit(smk)
s <- ss$s
assay <- s$assay

# ---- Config check (was 00_inspect_object.R) ----------------------------------
seu_all <- qs2::qs_read(smk@input$seurat_obj)
meta <- seu_all@meta.data
show <- function(v, n = 40) paste(utils::head(sort(unique(as.character(v))), n), collapse = ", ")
for (col in c(s$celltype_col, ss$condition_col, s$sample_col)) {
  if (!col %in% colnames(meta)) {
    stop(sprintf("Column '%s' is not in the analysis object. Columns: %s", col, paste(colnames(meta), collapse = ", ")))
  }
}
if (!assay %in% SeuratObject::Assays(seu_all)) stop(sprintf("Assay '%s' is not in the object. Assays: %s", assay, paste(SeuratObject::Assays(seu_all), collapse = ", ")))
missing_ct <- setdiff(s$celltypes, meta[[s$celltype_col]])
if (length(missing_ct) == length(s$celltypes)) {
  stop(sprintf("None of the celltypes of lineage group '%s' are in '%s'. Labels there: %s",
               ss$group, s$celltype_col, show(meta[[s$celltype_col]])))
}
if (length(missing_ct)) log_message(sprintf("Cell types not in the object (skipped): %s", paste(missing_ct, collapse = ", ")), "WARN")
lv <- c(ss$control, ss$disease)
missing_lv <- setdiff(lv, as.character(meta[[ss$condition_col]]))
if (length(missing_lv)) {
  stop(sprintf("Level(s) %s are not in '%s'. Levels there: %s", paste(missing_lv, collapse = ", "),
               ss$condition_col, show(meta[[ss$condition_col]])))
}

# ---- Load and subset ---------------------------------------------------------
DefaultAssay(seu_all) <- assay
keep <- meta[[s$celltype_col]] %in% s$celltypes & as.character(meta[[ss$condition_col]]) %in% lv
log_message(sprintf("%s: %d cells of %s in %s", ss$label, sum(keep), paste(s$celltypes, collapse = ", "), ss$condition_col), "INFO")
if (sum(keep) < s$min_cells) {
  stop(sprintf("Only %d cells of lineage group '%s' in %s (min_cells = %d)", sum(keep), ss$group,
               paste(lv, collapse = " and "), s$min_cells))
}
seu <- subset(seu_all, cells = colnames(seu_all)[keep])
rm(seu_all, meta)
invisible(gc())
seu$condition <- factor(as.character(seu@meta.data[[ss$condition_col]]), levels = lv)
seu$sample <- as.character(seu@meta.data[[s$sample_col]])

# ---- Embedding -----------------------------------------------------------------
if (isTRUE(s$reembed)) {
  seu <- NormalizeData(seu, verbose = FALSE)
  seu <- FindVariableFeatures(seu, nfeatures = s$n_hvg, verbose = FALSE)
  seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
  n_pcs <- min(s$n_pcs, ncol(seu) - 1, length(VariableFeatures(seu)) - 1)
  seu <- RunPCA(seu, npcs = n_pcs, verbose = FALSE)
  pca_name <- "pca"
  if (identical(s$integration, "harmony")) {
    seu <- harmony::RunHarmony(seu, group.by.vars = "sample", verbose = FALSE)
    pca_name <- "harmony"
  }
  seu <- RunUMAP(seu, reduction = pca_name, dims = 1:n_pcs, verbose = FALSE)
  umap_name <- "umap"
} else {
  rn <- Reductions(seu)
  pca_name <- rn[tolower(rn) %in% c("harmony", "integrated.cca", "pca")][1]
  umap_name <- rn[grepl("umap", tolower(rn))][1]
  if (is.na(pca_name) || is.na(umap_name)) {
    stop("reembed is false but the object has no PCA/Harmony and UMAP reductions. Reductions: ", paste(rn, collapse = ", "))
  }
  n_pcs <- min(s$n_pcs, ncol(Embeddings(seu, pca_name)))
  if (length(VariableFeatures(seu)) == 0) seu <- FindVariableFeatures(seu, nfeatures = s$n_hvg, verbose = FALSE)
}
log_message(sprintf("Reductions: %s (%d dims), %s", pca_name, n_pcs, umap_name), "INFO")

# ---- Clusters for Slingshot ----------------------------------------------------
cluster_col <- s$cluster_col
if (is.null(cluster_col)) {
  if (length(unique(seu@meta.data[[s$celltype_col]])) >= 3) {
    cluster_col <- s$celltype_col
  } else {
    seu <- FindNeighbors(seu, reduction = pca_name, dims = 1:n_pcs, verbose = FALSE)
    seu <- FindClusters(seu, resolution = s$recluster_resolution, verbose = FALSE)
    seu$recluster <- paste0("c", seu$seurat_clusters)
    cluster_col <- "recluster"
  }
} else if (!cluster_col %in% colnames(seu@meta.data)) {
  stop(sprintf("cluster_col '%s' is not in the analysis object", cluster_col))
}
seu$traj_cluster <- as.character(seu@meta.data[[cluster_col]])
small <- names(which(table(seu$traj_cluster) < s$min_cluster_cells))
if (length(small)) seu <- seu[, !seu$traj_cluster %in% small]
log_message(sprintf("Clusters from '%s'; dropped (< %d cells): %s", cluster_col, s$min_cluster_cells,
                    if (length(small)) paste(small, collapse = ", ") else "none"), "INFO")
if (length(unique(seu$traj_cluster)) < 2) stop("Fewer than two clusters left for Slingshot")

counts_tab <- as.data.frame.matrix(table(cluster = seu$traj_cluster, condition = seu$condition))
counts_tab <- cbind(cluster = rownames(counts_tab), counts_tab)
ss$tab(counts_tab, smk@output$cells_per_cluster,
       sprintf("Cells per Slingshot cluster (from %s) and condition, %s.", cluster_col, ss$label))

# ---- Start cluster -------------------------------------------------------------
logc <- get_layer(seu, assay, "data")
nm <- match_genes(s$naive_markers, rownames(logc))
if (length(nm)) {
  z <- t(scale(t(as.matrix(logc[nm, , drop = FALSE]))))
  z[is.na(z)] <- 0
  score <- colMeans(z)
} else {
  score <- rep(0, ncol(seu))
}
naive_scores <- data.frame(score = score, cluster = seu$traj_cluster) |>
  group_by(cluster) |> summarise(naive_score = mean(score), n_cells = n()) |>
  arrange(desc(naive_score))
ss$tab(naive_scores, smk@output$naive_scores,
       sprintf("Mean z-scored expression of the naive markers (%s) per cluster, highest first; the top cluster is the start when start_cluster is not set.",
               if (length(nm)) paste(nm, collapse = ", ") else "none found"))

panel <- unique(c(nm, match_genes(s$marker_panel, rownames(logc))))
if (length(panel)) {
  p <- DotPlot(seu, features = panel, group.by = "traj_cluster") + RotatedAxis() +
    labs(title = paste(ss$label, ": marker genes per cluster"), x = NULL, y = NULL)
  ss$fig(p, "start_cluster_markers", max(8, 0.32 * length(panel)), 5,
         "Marker genes per Slingshot cluster (dot size: share of cells expressing; colour: scaled mean expression). The start cluster should be the least differentiated one, high in the naive markers.")
}

start_auto <- is.null(s$start_cluster)
start_used <- if (start_auto) as.character(naive_scores$cluster[1]) else as.character(s$start_cluster)
if (!start_used %in% seu$traj_cluster) {
  stop(sprintf("start_cluster '%s' is not one of the clusters: %s", start_used, paste(sort(unique(seu$traj_cluster)), collapse = ", ")))
}
end_clusters <- s$end_clusters
bad_end <- setdiff(end_clusters, seu$traj_cluster)
if (length(bad_end)) stop(sprintf("end_clusters not among the clusters: %s", paste(bad_end, collapse = ", ")))
log_message(sprintf("Start cluster: %s%s", start_used, if (start_auto) " (highest naive score; set start_cluster to fix it)" else ""), "INFO")
if (start_auto) {
  record_note(sprintf("The start cluster (%s) was chosen automatically as the cluster with the highest naive-marker score. Check the marker dot plot and set start_cluster to fix it.", start_used))
}

# ---- SingleCellExperiment and condition mixing --------------------------------
cells <- colnames(seu)
sce <- SingleCellExperiment(
  assays = list(counts = get_layer(seu, assay, "counts")[, cells], logcounts = logc[, cells]),
  colData = S4Vectors::DataFrame(seu@meta.data[cells, ]),
  reducedDims = list(PCA = Embeddings(seu, pca_name)[cells, seq_len(n_pcs)],
                     UMAP = Embeddings(seu, umap_name)[cells, 1:2]))
umap <- reducedDim(sce, "UMAP")
imb <- imbalance_score(Object = umap, conditions = as.character(sce$condition),
                       k = s$imbalance_k, smooth = s$imbalance_smooth)
sce$imbalance <- imb$scaled_scores
S4Vectors::metadata(sce) <- list(
  group = ss$group, label = ss$label, control = ss$control, disease = ss$disease,
  condition_col = ss$condition_col, hvg = VariableFeatures(seu), cluster_col = cluster_col,
  dropped_clusters = small, start_cluster = start_used, start_auto = start_auto,
  end_clusters = end_clusters, naive_markers_used = nm, pca = pca_name, n_pcs = n_pcs)
qs2::qs_save(sce, smk@output$sce)
rm(seu, logc)
invisible(gc())

df <- cells_df(sce)
df$imbalance <- sce$imbalance
df <- df[sample(nrow(df)), ]  # random draw order so neither condition hides the other
centres <- cluster_centres(df)
pts <- pt_size_for(nrow(df))
legend3 <- guides(colour = guide_legend(override.aes = list(size = 3)))

p <- ggplot(df, aes(UMAP_1, UMAP_2, colour = cluster)) + geom_point(size = pts) +
  ggrepel::geom_label_repel(data = centres, aes(label = cluster), colour = "black", size = 3) +
  legend3 + theme_umap() + labs(title = paste(ss$label, ": clusters"))
ss$fig(p, "umap_clusters", 7, 5.5, sprintf("UMAP of the group's cells coloured by Slingshot cluster (%s).", cluster_col))

p <- ggplot(df, aes(UMAP_1, UMAP_2, colour = condition)) + geom_point(size = pts) +
  scale_colour_manual(values = ss$colors) + legend3 + theme_umap() + labs(title = paste(ss$label, ": condition"))
ss$fig(p, "umap_condition", 7, 5.5, "UMAP coloured by condition, cells drawn in random order. Areas of one colour hold cells of one condition only.")

p <- ggplot(df, aes(UMAP_1, UMAP_2)) +
  geom_point(data = transform(df, condition = NULL), colour = "grey88", size = pts) +
  geom_point(aes(colour = cluster), size = pts) + facet_wrap(~condition) + legend3 + theme_umap() +
  labs(title = paste(ss$label, ": split by condition"))
ss$fig(p, "umap_split_condition", 11, 5, "UMAP split by condition (grey: all cells), coloured by cluster.")

p <- ggplot(df, aes(UMAP_1, UMAP_2, colour = sample)) + geom_point(size = pts) + facet_wrap(~condition) + theme_umap() +
  guides(colour = guide_legend(override.aes = list(size = 3), ncol = 2)) +
  labs(title = paste(ss$label, ": samples"),
       subtitle = "Samples sitting apart from each other suggest batch effects (try integration: harmony)")
ss$fig(p, "umap_samples", 12, 5.5, "UMAP coloured by sample, split by condition. Samples that sit apart from the others point to batch effects; integration: harmony corrects for sample.")

p <- ggplot(df, aes(UMAP_1, UMAP_2, colour = imbalance)) + geom_point(size = pts) +
  viridis::scale_colour_viridis(option = "magma") + theme_umap() +
  labs(title = paste(ss$label, ": condition imbalance score"),
       subtitle = "Bright = dominated by one condition. Entirely bright = conditions barely overlap")
ss$fig(p, "umap_imbalance", 7, 5.5, sprintf("condiments imbalance score (k = %d, smooth = %d): bright areas are dominated by one condition. If most cells are bright, the conditions barely overlap and a shared trajectory is questionable.", s$imbalance_k, s$imbalance_smooth))

comp <- as.data.frame(table(sample = sce$sample, cluster = sce$traj_cluster)) |>
  group_by(sample) |> mutate(frac = Freq / sum(Freq)) |> ungroup() |> filter(Freq > 0 | frac > 0)
comp$condition <- sce$condition[match(comp$sample, sce$sample)]
comp <- comp[!is.na(comp$condition), ]
p <- ggplot(comp, aes(sample, frac, fill = cluster)) + geom_col() +
  facet_grid(~condition, scales = "free_x", space = "free_x") + theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(title = paste(ss$label, ": cluster composition per sample"), x = NULL, y = "Fraction of cells")
ss$fig(p, "composition_per_sample", 10, 5, "Share of each sample's cells in each cluster, by condition. Shifts between conditions that every sample shows are more convincing than ones driven by a single sample.")

log_message("Done", "DONE")
