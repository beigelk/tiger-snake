# workflow/lib/R

R code shared by several rules. Scripts source a file with

```r
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "de.R"))
```

after `snake_init()`, which loads snake-core's `log_message()`,
`write_table()` and `plot_pdf_and_png()`.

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

The old copies of these functions in `dev/bcells*.R` and the `CFG` list
wrappers (`RunDE()`, `RunFgsea()`, `RunPseudobulkDE()`,
`RunCloneSizePseudobulkDE()`, `RunChord()`) are gone: the rules pass the
config values as arguments. The DE, pseudobulk and clone-size functions all
write `<prefix>/<comparison>/<cell_type>/<comparison>__<cell_type>__results_{raw,filtered}`,
so the fgsea, volcano and chord functions read any of them.
