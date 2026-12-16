###############################################################################
# Rule:     tradeseq_plots
# Purpose:  Figures of the top genes that differ between the conditions
#           along the lineages
#
# Description:
#   The "tradeseq-plots" chunk of trajectory_analysis.Rmd: fitted
#   smoothers (predictSmooth) of the top n_top_genes_plot genes of
#   conditionTest, a heatmap of their z-scored smoothers ordered by peak
#   time in the control on the first lineage, and the first
#   n_top_genes_umap genes on the UMAP by condition.
#
# Methods:
#   For the genes with the largest conditionTest statistics, the fitted
#   tradeSeq smoothers were predicted along pseudotime for each lineage and
#   condition and shown as curves and as a heatmap of z-scored values.
#
# Inputs:   gam (from tradeseq_fit), condition (conditionTest TSV), sce
#           (from slingshot_fit)
# Params:   unit (settings), figure_prefix
# Outputs:  figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(tradeSeq)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))

ss <- slingshot_unit(smk)
s <- ss$s
gam <- qs2::qs_read(smk@input$gam)
sce <- qs2::qs_read(smk@input$sce)
cond_res <- utils::read.delim(smk@input$condition, check.names = FALSE, stringsAsFactors = FALSE)
top <- utils::head(cond_res$gene[!is.na(cond_res$pvalue)], s$n_top_genes_plot)
dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
if (length(top) == 0) {
  record_note("No gene had a conditionTest result, so there is nothing to plot.")
  log_message("No genes to plot", "WARN")
  quit(save = "no", status = 0)
}

sm <- predictSmooth(gam, gene = top, nPoints = 100, tidy = TRUE)
sm$condition <- factor(as.character(sm$condition), levels = c(ss$control, ss$disease))
sm$lineage <- paste0("Lineage", sm$lineage)
sm$gene <- factor(sm$gene, levels = top)
n_lin <- length(unique(sm$lineage))

p <- ggplot(sm, aes(time, log1p(yhat), colour = condition, linetype = lineage)) +
  geom_line(linewidth = 0.8) + facet_wrap(~gene, scales = "free_y", ncol = 5) +
  scale_colour_manual(values = ss$colors) + theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold.italic")) +
  labs(title = paste(ss$label, ": top genes differing between conditions"), x = "Pseudotime", y = "log(1 + fitted counts)")
ss$fig(p, "tradeseq_top_genes_smoothers", 13, 2.3 * ceiling(length(top) / 5) + 1,
       sprintf("Fitted tradeSeq smoothers of the %d genes with the largest conditionTest statistic, per condition (colour) and lineage (line type), along pseudotime.", length(top)))

hm <- sm |> group_by(gene) |> mutate(z = as.numeric(scale(log1p(yhat)))) |> ungroup()
hm$z[is.na(hm$z)] <- 0
first_lin <- sort(unique(hm$lineage))[1]
peak <- hm |> filter(condition == ss$control, lineage == first_lin) |>
  group_by(gene) |> summarise(peak = time[which.max(z)]) |> arrange(peak)
hm$gene <- factor(as.character(hm$gene), levels = rev(unique(c(as.character(peak$gene), top))))
p <- ggplot(hm, aes(time, gene, fill = z)) + geom_tile() +
  facet_grid(~ lineage + condition, scales = "free_x") +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#D1495B", name = "z-score") +
  theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), axis.text.y = element_text(face = "italic")) +
  labs(title = paste(ss$label, ": top condition genes along pseudotime"),
       subtitle = paste0("Ordered by peak time in ", ss$control, ", ", first_lin), x = "Pseudotime", y = NULL)
ss$fig(p, "tradeseq_top_genes_heatmap", 4 + 2.5 * n_lin, 2 + 0.18 * length(top),
       sprintf("Heatmap of the z-scored smoothers of the top condition genes, per lineage and condition, ordered by their peak time in %s on %s.", ss$control, first_lin))

show <- utils::head(top, s$n_top_genes_umap)
umap <- reducedDim(sce, "UMAP")
show <- intersect(show, rownames(sce))
if (length(show)) {
  fx <- do.call(rbind, lapply(show, function(gn) data.frame(
    UMAP_1 = umap[, 1], UMAP_2 = umap[, 2], condition = sce$condition,
    gene = gn, expr = as.numeric(logcounts(sce)[gn, ]))))
  fx$gene <- factor(fx$gene, levels = show)
  p <- ggplot(fx[order(fx$expr), ], aes(UMAP_1, UMAP_2, colour = expr)) + geom_point(size = 0.2) +
    viridis::scale_colour_viridis(option = "inferno", name = "log expr") +
    facet_grid(condition ~ gene) + theme_umap() + labs(title = paste(ss$label, ": top condition genes on the UMAP"))
  ss$fig(p, "tradeseq_top_genes_umap", 2.6 * length(show) + 1.5, 5.5,
         "Log-normalised expression of the top condition genes on the group's UMAP, one row per condition.")
}
log_message("Done", "DONE")
