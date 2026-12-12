# workflow/lib/R

R code shared by several rules. Scripts source a file with

```r
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "de.R"))
```

after `snake_init()`, which loads snake-core's `log_message()`,
`write_table()` and `plot_pdf_and_png()`. Each file loads the packages it
uses (tidyverse, ggrepel, ...).

| File | What it holds | Was |
|---|---|---|
| `seurat_helpers.R` | `process_seurat()`, `get_pcs()`, QC plots | `utils/utils_seurat.R` |
| `mappings.R` | mapping specs (cell-type levels, derived metadata) | `apply_json_mappings()` in two scripts |
| `de.R` | `RunPairwiseDE()` (FindMarkers), volcano plots, `list_de_results()` | `utils/de_and_fgsea.R` |
| `fgsea.R` | `get_msigdb_pathways()`, `RunFgseaDE()`, lollipop plots | `utils/de_and_fgsea.R` |
| `pathway_volcano_combo.R` | `PlotPathwayVolcanoCombo()` | `utils/de_and_fgsea.R` |
| `pseudobulk.R` | `RunPairwisePseudobulkDE()` (edgeR/DESeq2, covariates) | `utils/pseudobulk.R`, `dev/tcell_pseudobulk.R` |
| `pseudobulk_clone.R` | `RunPairwiseCloneSizePseudobulkDE()` | `utils/pseudobulk_clone.R` |
| `chord.R` | `CompileDEResults()`, `RunChordDE()`, chord diagrams | `utils/de_chord.R` |
| `subset.R` | `subset_seurat()` and its filters (analysis subset_info) | `utils_seurat.R` (dev-kb) |
| `composition.R` | `composition_test()` (PERMANOVA, sccomp), `run_propeller()` | `analysis/cell_type_compositon.R`, `make_proportion_plots.R` |
| `clusterprofiler.R` | `RunClusterProfilerORA()`, `RunClusterProfilerGSEA()` | `dev/bcells_clusters_profiler.R` |
| `repertoire.R` | TCR cell selection, clone-size bars, Trex database filter, epitope tables, overlap and shared-sequence helpers | `tcr_plots.R`, `trex_analysis.R`, `annotate_epitopes.R`, `get_*_overlap.R`, `get_epitope_tables.R`, `more_figures.R` |
| `coupling.R` | `celltype_coupling()` | `dev/celltype_correlation.R` (`tfh_bcell_coupling()`) |

The old copies of these functions in `dev/bcells*.R` and the `CFG` list
wrappers (`RunDE()`, `RunFgsea()`, `RunPseudobulkDE()`,
`RunCloneSizePseudobulkDE()`, `RunChord()`, the clusterProfiler `CFG$cp_*`
fields) are gone: the rules pass the
config values as arguments. The DE, pseudobulk and clone-size functions all
write `<prefix>/<comparison>/<cell_type>/<comparison>__<cell_type>__results_{raw,filtered}`,
so the fgsea, volcano and chord functions read any of them.
