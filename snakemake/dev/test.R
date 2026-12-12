## ============================================================
## MWE: Lollipop plot (pathway NES) + faceted volcano plots
## highlighting leading-edge genes, side by side.
##
## Simulates a DE analysis + fgsea-style pathway result so the
## plotting idea can be tested without real data.
## ============================================================

library(tidyverse)
library(patchwork)

set.seed(42)

## ------------------------------------------------------------
## 1. Simulate DE results (e.g. as if from DESeq2/limma)
## ------------------------------------------------------------
n_genes <- 2000

de_res <- tibble(
  gene    = paste0("Gene", seq_len(n_genes)),
  log2FC  = rnorm(n_genes, mean = 0, sd = 1),
  pvalue  = rbeta(n_genes, 0.6, 3)          # right-skewed, some very sig
) %>%
  mutate(padj = p.adjust(pvalue, method = "BH"))

## ------------------------------------------------------------
## 2. Simulate pathway (fgsea-style) results
##    fgsea::fgsea() returns a data.frame/tibble with columns
##    pathway, pval, padj, NES, ..., leadingEdge (a list-column
##    of character vectors). We fake that structure here.
## ------------------------------------------------------------
pathway_names <- paste0("Pathway_", LETTERS[1:6])

leading_edge_list <- map(pathway_names, ~ sample(de_res$gene, sample(8:25, 1)))
names(leading_edge_list) <- pathway_names

pathway_res <- tibble(
  pathway = pathway_names,
  NES     = rnorm(length(pathway_names), 0, 1.5),
  pval    = runif(length(pathway_names), 0, 0.05)
) %>%
  mutate(
    padj        = p.adjust(pval, method = "BH"),
    leadingEdge = leading_edge_list[pathway]   # list-column, like real fgsea output
  ) %>%
  arrange(NES) %>%
  mutate(pathway = factor(pathway, levels = pathway))   # order facets by NES

## ------------------------------------------------------------
## 3. Lollipop plot: one "row" (facet) per pathway
## ------------------------------------------------------------
p_lollipop <- ggplot(pathway_res, aes(x = NES, y = 0)) +
  geom_segment(aes(x = 0, xend = NES, y = 0, yend = 0),
               linewidth = 1.1, color = "grey40") +
  geom_point(aes(size = -log10(padj), color = NES > 0)) +
  facet_grid(pathway ~ ., switch = "y") +
  scale_color_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
                      guide = "none") +
  scale_size_continuous(range = c(2, 6)) +
  labs(x = "NES", y = NULL, size = expression(-log[10](padj)),
       title = "Pathway enrichment") +
  theme_minimal(base_size = 12) +
  theme(
    strip.text.y.left   = element_text(angle = 0, hjust = 1, face = "bold"),
    strip.placement     = "outside",
    strip.background    = element_blank(),
    axis.text.y         = element_blank(),
    axis.ticks.y        = element_blank(),
    panel.grid.major.y  = element_blank(),
    panel.grid.minor    = element_blank(),
    legend.position      = "bottom"
  )

## ------------------------------------------------------------
## 4. Build a long data frame: every gene x every pathway facet,
##    flagged as leading-edge or not for that pathway's panel.
## ------------------------------------------------------------
volcano_df <- crossing(pathway = pathway_res$pathway, de_res) %>%
  left_join(
    pathway_res %>% select(pathway, leadingEdge),
    by = "pathway"
  ) %>%
  rowwise() %>%
  mutate(is_leading = gene %in% leadingEdge) %>%
  ungroup() %>%
  select(-leadingEdge)

## ------------------------------------------------------------
## 5. Volcano plot, faceted the same way (same order, same
##    levels) so rows line up with the lollipop plot.
## ------------------------------------------------------------
p_volcano <- ggplot(volcano_df, aes(x = log2FC, y = -log10(pvalue))) +
  geom_point(data = filter(volcano_df, !is_leading),
             color = "grey85", size = 0.7, alpha = 0.6) +
  geom_point(data = filter(volcano_df, is_leading),
             aes(color = log2FC > 0), size = 1.8) +
  facet_grid(pathway ~ .) +
  scale_color_manual(values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
                      guide = "none") +
  labs(x = expression(log[2]~"FC"), y = expression(-log[10](p)),
       title = "Leading-edge genes highlighted") +
  theme_minimal(base_size = 12) +
  theme(
    strip.text.y      = element_blank(),   # already labeled on the left plot
    strip.background  = element_blank(),
    panel.grid.minor  = element_blank()
  )

## ------------------------------------------------------------
## 6. Combine: lollipop (narrow) | volcano (wide), rows aligned
## ------------------------------------------------------------
combined <- p_lollipop + p_volcano +
  plot_layout(widths = c(1, 2.5))

print(combined)

ggsave("lollipop_volcano_mwe.png", combined, width = 11, height = 8, dpi = 150)
