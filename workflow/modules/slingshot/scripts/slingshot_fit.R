###############################################################################
# Rule:     slingshot_fit
# Purpose:  Slingshot lineages and pseudotime of one lineage group and
#           comparison, and curves refitted per condition
#
# Description:
#   Section 2 ("Trajectory") of slingshot-pipeline's trajectory_analysis.Rmd.
#   Slingshot runs on the clusters and start (and end) clusters chosen by
#   slingshot_embed, on the UMAP or PCA (trajectory_reduction; PCA curves
#   are projected onto the UMAP for the figures). The per-cell table holds
#   pseudotime and curve weight per lineage (long format) plus the weight
#   normalised over lineages. condiments slingshot_conditions refits the
#   curves on each condition's cells for the overlay figure (skipped with a
#   warning when it fails, as before).
#
# Methods:
#   Lineages were inferred with Slingshot (getLineages and getCurves through
#   slingshot()) on the clusters and the start cluster above, using the
#   trajectory reduction in the settings. Each cell received a pseudotime and
#   a weight for every lineage. To compare the curves between conditions,
#   they were refitted on each condition's cells with condiments
#   slingshot_conditions.
#
# Inputs:   sce (from slingshot_embed)
# Params:   unit (settings), figure_prefix
# Outputs:  sce (with Slingshot results, qs2), lineages, pseudotime (TSV),
#           figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(slingshot)
  library(condiments)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))

ss <- slingshot_unit(smk)
s <- ss$s
sce <- qs2::qs_read(smk@input$sce)
md <- S4Vectors::metadata(sce)
red <- s$trajectory_reduction

sce <- slingshot(sce, clusterLabels = "traj_cluster", reducedDim = red,
                 start.clus = md$start_cluster, end.clus = md$end_clusters)
sds <- SlingshotDataSet(sce)
lineages <- slingLineages(sds)
n_lin <- length(lineages)
lin_tab <- data.frame(Lineage = names(lineages), start = md$start_cluster,
                      clusters = vapply(lineages, paste, character(1), collapse = " -> "),
                      n_clusters = lengths(lineages))
ss$tab(lin_tab, smk@output$lineages,
       sprintf("Slingshot lineages (cluster order) from start cluster %s, fitted on the %s.", md$start_cluster, red))
log_message(paste(lin_tab$Lineage, lin_tab$clusters, sep = ": ", collapse = "; "), "INFO")

# Per-cell pseudotime and lineage weights, long format
pt <- slingPseudotime(sds, na = TRUE)
w <- slingCurveWeights(sds)
ptl <- do.call(rbind, lapply(colnames(pt), function(l) data.frame(
  cell = rownames(pt), Lineage = l, pseudotime = pt[, l], weight = w[, l],
  weight_norm = w[, l] / pmax(rowSums(w), 1e-12))))
ptl$condition <- as.character(sce$condition[match(ptl$cell, colnames(sce))])
ptl$sample <- sce$sample[match(ptl$cell, colnames(sce))]
ptl$cluster <- sce$traj_cluster[match(ptl$cell, colnames(sce))]
ss$tab(ptl, smk@output$pseudotime,
       "Per-cell pseudotime and curve weight for each lineage (NA pseudotime: the cell is not on that lineage); weight_norm is the weight divided by the cell's total over lineages.")

# ---- Figures ---------------------------------------------------------------------
umap <- reducedDim(sce, "UMAP")
df <- cells_df(sce)
centres <- cluster_centres(df)
pts <- pt_size_for(nrow(df))
cdf <- curves_df(sds, umap, red)
skel <- do.call(rbind, lapply(names(lineages), function(l) {
  d <- centres[match(lineages[[l]], centres$cluster), ]
  d$Lineage <- l
  d
}))

p <- ggplot(df, aes(UMAP_1, UMAP_2)) +
  geom_point(aes(colour = cluster), size = pts, alpha = 0.6) +
  geom_path(data = cdf, aes(group = Lineage), colour = "black", linewidth = 1) +
  ggrepel::geom_label_repel(data = centres, aes(label = cluster), size = 3) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) + theme_umap() +
  labs(title = paste(ss$label, ": Slingshot trajectories"), subtitle = paste("Start:", md$start_cluster, "|", n_lin, "lineage(s)"))
ss$fig(p, "trajectory_curves", 7.5, 6, sprintf("Slingshot principal curves (black) on the UMAP, cells coloured by cluster. Start cluster %s; %d lineage(s).", md$start_cluster, n_lin))

p <- ggplot(df, aes(UMAP_1, UMAP_2)) + geom_point(colour = "grey85", size = pts) +
  geom_path(data = skel, aes(colour = Lineage, group = Lineage), linewidth = 1.2) +
  geom_point(data = skel, size = 3) +
  ggrepel::geom_text_repel(data = distinct(skel, cluster, .keep_all = TRUE), aes(label = cluster), size = 3.2) +
  theme_umap() + labs(title = paste(ss$label, ": lineage structure (cluster order)"))
ss$fig(p, "trajectory_lineages", 7.5, 6, "Lineage structure: the order of clusters along each lineage, drawn between cluster centres.")

ptu <- merge(ptl, df[, c("cell", "UMAP_1", "UMAP_2")], by = "cell")
ptu$condition <- factor(ptu$condition, levels = c(ss$control, ss$disease))
p <- ggplot(ptu[order(!is.na(ptu$pseudotime)), ], aes(UMAP_1, UMAP_2, colour = pseudotime)) +
  geom_point(size = pts) + viridis::scale_colour_viridis(na.value = "grey90") +
  facet_grid(Lineage ~ condition) + theme_umap() + labs(title = paste(ss$label, ": pseudotime per lineage and condition"))
ss$fig(p, "umap_pseudotime", 9, 3.5 * n_lin + 1, "Pseudotime on the UMAP, one row per lineage and one column per condition (grey: not on the lineage).")

cond_curves <- tryCatch({
  sdss <- slingshot_conditions(sds, as.character(sce$condition), approx_points = FALSE, verbose = FALSE)
  do.call(rbind, lapply(names(sdss), function(cn) transform(curves_df(sdss[[cn]], umap, red), condition = cn)))
}, error = function(e) {
  log_message(paste("Per-condition curves skipped:", conditionMessage(e)), "WARN")
  NULL
})
if (!is.null(cond_curves)) {
  cond_curves$condition <- factor(cond_curves$condition, levels = c(ss$control, ss$disease))
  p <- ggplot(df, aes(UMAP_1, UMAP_2)) +
    geom_point(aes(colour = condition), size = pts, alpha = 0.35) +
    geom_path(data = cond_curves, aes(colour = condition, group = interaction(Lineage, condition)), linewidth = 1.3) +
    scale_colour_manual(values = ss$colors) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) + theme_umap() +
    labs(title = paste(ss$label, ": trajectories fitted per condition"))
  ss$fig(p, "trajectory_by_condition", 7.5, 6, "Curves refitted on each condition's cells (condiments slingshot_conditions). Curves that run apart suggest the conditions follow different paths; see the topology test.")
}

qs2::qs_save(sce, smk@output$sce)
log_message("Done", "DONE")
