# visualization

Figures from the analysis module's objects and results. Which figures are
drawn follows the `analyses` block (see the analysis README); sizes, label
counts and the UMAP list are under `visualization:`.

| Rule | Drawn for | From |
|---|---|---|
| `umaps` | every analysis object x `visualization.umaps` entry `{group_by, split_by, split_levels, colors}` | `make_umaps.R` (Seurat DimPlot instead of scplotter) |
| `proportion_plots` | every `composition_info` unit; FDR labels from `composition_propeller` | `make_proportion_plots.R` |
| `genelist_dotplot` | every `diff_exp_info` unit with `examine_genes` (`{name, gene_list, celltypes}`) | `make_cytokine_heatmaps.R` |
| `de_heatmap` | every DE job, one heatmap per comparison | `de_gene_heatmap.R` (the part that ran) |
| `volcano_plots` | every DE job | `LoadAndPlotVolcano()` |
| `fgsea_plots` | every fgsea job | `LoadAndPlotFgsea()` |
| `pathway_volcano_combo` | every fgsea job | `PlotPathwayVolcanoCombo()` |
| `de_chords` | clone-size DE, and single-cell DE with `group_by` | `de_chord.R` (supersedes `deg_chords.R`, `sketch.R`) |

DE figures use a `{view}` wildcard, `<kind>__<unit>` (`sc__Condition__Monaco_celltype_level_1`).
The analysis rules no longer draw volcanos and lollipops themselves; set
`analysis.de.volcano` or `analysis.fgsea.plots` to `true` to get them there too.

## Software

`env_r.yaml` (R 4.5: Seurat, scCustomize, pheatmap, ggpubr, circlize,
fgsea, msigdbr >= 26). `env_r.post.R` downloads the MSigDB gene sets into
`analysis.fgsea.msigdbr_cache` (default `resources/msigdbr/`), only needed
when the fgsea collections are msigdbr categories rather than GMT files.

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `umaps` | rule | UMAPs of an analysis object for each visualization.umaps entry (label colours, one panel per group). |
| `proportion_plots` | rule | Cells and percent of cells per cell type and sample, boxplots by group with the propeller FDR (composition_info). |
| `genelist_dotplot` | rule | Dot plot and stacked violin plot of each examine_genes list by condition x cell type (diff_exp_info). |
| `de_heatmap` | rule | Heatmap of the top up genes per cell type for each comparison of a DE result. |
| `volcano_plots` | rule | Volcano plot of every comparison and cell type of a DE result. |
| `fgsea_plots` | rule | Lollipop plots (all significant and top n pathways) of every fgsea result. |
| `pathway_volcano_combo` | rule | Lollipop of the top pathways beside a volcano of their leading-edge genes, per comparison and cell type. |
| `de_chords` | rule | Chord diagrams linking each condition to its top DE genes (clone-size DE, or single-cell DE with group_by). |
<!-- RULES:END -->
