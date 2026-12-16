# analysis

Makes one object per analysis and runs the jobs listed for it in the
`analyses` config block. The block keeps the format of the earlier ANALYSES
block (keys now lower case):

```yaml
analyses:
  MAIN_ANALYSIS:              # analysis name
    ALL:                      # starts from the annotated object
      subset_info: [...]
      diff_exp_info: [...]
      pseudobulk_info: [...]
    TCR:                      # any other type starts from MAIN_ANALYSIS_ALL
      subset_info: [...]
      clone_size_info: [...]
```

Each object is `{analysis}` = `<name>_<type>` in paths and job names
(`MAIN_ANALYSIS_TCR`). Each job is a unit named after its columns
(`Condition__Monaco_celltype_level_1`). Settings shared by every analysis are
under `analysis:` (DE thresholds, gene-set collections, clusterProfiler
OrgDb, ...). The code shared with other modules is in `workflow/lib/R`.

## What each list makes

| List | Rule | One job per | Keys |
|---|---|---|---|
| `subset_info` | `subset_object` | analysis | `col`, `criteria` (`'NA'` = missing), `invert`, `leveling` (or `"rev()"`), `table` + `table_id` + `seurat_id` (IDs from a CSV/TSV) |
| `diff_exp_info` | `de_sc` | `meta_col` x `celltype_col` (x `group_by`) | `meta_comparison` (two levels, reference first) or `condition_levels` (full order), `group_by` (run within each value; the value prefixes the comparison), `test_use`, `min_cells`, `latent_vars`, `examine_genes` (visualization) |
| `pseudobulk_info` | `de_pseudobulk` | `group_by` x `celltype_col` | `sample_col`, `meta_col` (covariates), `condition_levels`, `method` (edgeR/DESeq2), `min_cells`, `min_samples` |
| `clone_size_info` | `de_clone_size` | `celltype_col` | `clone_col` (default `Clone_size`), `clone_levels`, `condition_col`, `conditions`, `sample_col`, `method`, `min_cells`, `min_donors` |
| `fgsea_info` | `fgsea` | DE job x collection | `collections` (names under `analysis.fgsea.collections`), `on` (`sc`, `pseudobulk`, `clone_size`; default all) |
| `enrichment_info` | `enrichment_ora`, `enrichment_gsea` | DE job | `methods` (`ora`, `gsea`), `ont` (BP, MF, CC), `on` |
| `composition_info` | `composition_sccomp`, `composition_propeller` | `celltype_col` | `group_by`, `sample_col`, `method`, `remove_outliers`, `group_col_orig` + `group_relevel` (recode first), `group_levels` (plot order), `colors` |
| `coupling_info` | `celltype_coupling` | entry | `name`, `group_col`, `cell_type_col`, `sample_col`, `control_level`, `disease_level`, `predictor_labels`, `predictor_denominator`, `outcome_labels`, `outcome_denominator`, `covariates`, ... (see `workflow/lib/R/coupling.R`) |
| `trajectory_info` | `trajectory` | entry | `name`, `celltype_col`, `partition_file`, `root_celltypes`, `reduction`, `use_partition` |

Comparisons are named `<higher>_vs_<lower>` (first level = reference), so
positive log2FC is higher in the first group. Every DE job writes
`results/<comparison>/<cell_type>/<comparison>__<cell_type>__results_{raw,filtered}.tsv`
and a volcano plot, plus `tables/de_results_combined.tsv`.

## Where the code came from

| Rule | From |
|---|---|
| `subset_object` | `prepare_analysis.R` (dev-kb) |
| `de_sc` | `diff_exp.R` (dev-kb), `RunDE()` |
| `de_pseudobulk` | `diff_exp_pseudobulk.smk`, `pseudobulk.R`, `dev/tcell_pseudobulk.R` |
| `de_clone_size` | `pseudobulk_clone.R` |
| `fgsea` | `RunFgsea()`, `dev/bcells_pathways.R` |
| `enrichment_ora`, `enrichment_gsea` | `dev/bcells_clusters_profiler.R` |
| `composition_sccomp` | `cell_type_compositon.R` |
| `composition_propeller` | `run_propeller()` in `make_proportion_plots.R` |
| `celltype_coupling` | `dev/celltype_correlation.R` (`tfh_bcell_coupling()`) |
| `trajectory` | `dev/trajectory.R` (fixed: learn_graph never ran, PCA name, output paths) |

## Software

`env_r.yaml` (R 4.5: Seurat, edgeR, limma, DESeq2, fgsea, msigdbr,
clusterProfiler, sccomp + CmdStan, speckle, vegan, emmeans). `env_r.post.R`
adds cmdstanr >= 0.9 (sccomp) from r-universe and downloads the MSigDB gene
sets msigdbr >= 26 reads into `analysis.fgsea.msigdbr_cache` (default
`resources/msigdbr/`, so jobs need no internet); with no internet at all,
give the fgsea collections as GMT files.
sccomp keeps its compiled models in the pipeline's cache folder, not in
`$HOME`. `env_trajectory.yaml` (monocle3 >= 1.4) is only for `trajectory`.

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `subset_object` | rule | Make an analysis object: the annotated object (ALL) or the analysis' ALL object (TCR, ...), subset by its subset_info rules. |
| `de_sc` | rule | Single-cell DE (FindMarkers) between every pair of levels of a column, per cell type (diff_exp_info). |
| `de_pseudobulk` | rule | Pseudobulk DE (edgeR QL or DESeq2) with sample covariates, per cell type (pseudobulk_info). |
| `de_clone_size` | rule | Paired pseudobulk DE between clone-size groups within each condition and cell type (clone_size_info). |
| `fgsea` | rule | fgsea of every comparison and cell type of a DE result against one gene-set collection (fgsea_info). |
| `enrichment_ora` | rule | clusterProfiler GO over-representation of the up and down genes of a DE result (enrichment_info). |
| `enrichment_gsea` | rule | clusterProfiler GO GSEA of a DE result, ranked by log2FC (enrichment_info). |
| `composition_sccomp` | rule | PERMANOVA and sccomp contrasts of cell-type composition between groups (composition_info). |
| `composition_propeller` | rule | speckle propeller test of cell-type proportions between groups (composition_info). |
| `celltype_coupling` | rule | Per-sample coupling of two cell populations, compared between two groups (coupling_info). |
| `trajectory` | rule | Monocle3 trajectory and pseudotime on the analysis UMAP (trajectory_info; off unless listed). |
<!-- RULES:END -->
