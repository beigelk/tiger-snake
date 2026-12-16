# slingshot

Trajectories of lineage groups compared between two conditions: Slingshot
lineages and pseudotime, condiments tests, per-sample tests and tradeSeq
genes. This is the slingshot-pipeline (config.R, trajectory_analysis.Rmd,
final_report.Rmd) split into one rule per step. Its settings now come from
the tiger-snake config, and the standalone `reproduce/` scripts and per-rule
reports replace the generated Rmd files and the combined report.

Add `slingshot` to `modules` (it needs `analysis`). Each job runs on an
analysis object, so it starts from whatever object the analysis uses: the
annotated object, a subset, or the epitope object.

## Config

The `slingshot` block holds the lineage groups and the shared settings. The
jobs are listed per analysis in `slingshot_info`, like `diff_exp_info`:

```yaml
slingshot:
  celltype_col: Monaco_labels      # the groups' celltypes are labels here
  sample_col: sample.name
  lineage_groups:
    B_cells:
      celltypes: [Naive B cells, Switched memory B cells, Plasmablasts]
      cluster_col: null            # null: the cell types (>= 3), else re-cluster
      start_cluster: null          # null: highest naive-marker score
      end_clusters: null
      naive_markers: [TCL1A, IGHD, FCER2, IL4R, BACH2, YBX3]
      n_pcs: 15                    # any setting below, for this group only
    T_cells: {...}
  reembed: true
  tradeseq_nknots: 6
  threads: 4
  # ... every setting is described in config/config.schema.yaml

analyses:
  MAIN_ANALYSIS:
    ALL:
      slingshot_info:
        - condition_col: Full_Condition
          levels: [Control, CH22, CH22 + Psychosis]
          all_pairs: true                 # every pair; the earlier level is the control
        - condition_col: Sex
          comparisons: [[F, M]]           # [control, disease] pairs
          groups: [T_cells]
          integration: harmony            # any setting, for these jobs only
          name: by_sex                    # added to the job names
```

Each entry gives a `condition_col` and its comparisons, in any of these
forms (they can be combined):

| Keys | Comparisons |
|---|---|
| `control_level` + `disease_level` (one value or a list) | control vs each disease level |
| `comparisons: [[control, disease], ...]` | each pair as given |
| `levels` + `all_pairs: true` | every pair, the earlier level as control |

`groups` picks lineage groups (default: all). Any other key is a setting of
the `slingshot` block and overrides it for this entry's jobs. Settings are
merged in this order: the `slingshot` block, then the lineage group, then
the entry, with later values winning. So a different `start_cluster`,
`celltype_col`, `sample_col` or `tradeseq_nknots` can be set for one group or
one comparison. Unknown keys stop the run at start-up with the allowed
names.

Each job is `{analysis}/{group}__{disease}_vs_{control}`, for example
`MAIN_ANALYSIS_ALL/B_cells__CH22_vs_Control`.

## Rules

| Rule | Step | Main outputs |
|---|---|---|
| `slingshot_embed` | Config check (the old 00_inspect_object.R: stops with the labels, levels and samples the object has), cells of the group and the two conditions, re-embedding (optional Harmony on the sample), Slingshot clusters, start-cluster scores and marker dot plot, condition-mixing UMAPs, imbalance score, composition per sample | `objects/sce.qs2`, naive scores, cells per cluster, figures |
| `slingshot_fit` | Slingshot lineages, per-cell pseudotime and weights, curve and lineage figures, curves refitted per condition, pseudotime UMAP | `objects/slingshot_sce.qs2`, `lineages.tsv`, `pseudotime_per_cell.tsv`, figures |
| `slingshot_condiments` | topologyTest, progressionTest, fateSelectionTest (cell level) | `condiments_tests.tsv` |
| `slingshot_sample_tests` | Per-sample mean pseudotime and lineage usage, Wilcoxon tests with BH FDR, pseudotime densities | `per_sample_summary.tsv`, `sample_level_tests.tsv`, figures |
| `tradeseq_evaluatek` | Only when `tradeseq_nknots` is null: evaluateK AIC per number of knots | `evaluateK_aic.tsv`, figure |
| `tradeseq_fit` | fitGAM on the balanced subsample, `threads` cores (Slurm `cpus_per_task`) | `objects/tradeseq_gam.qs2`, fit summary |
| `tradeseq_tests` | conditionTest and associationTest with FDR columns | both tables |
| `tradeseq_plots` | Smoothers, heatmap and UMAPs of the top condition genes | figures |

Outputs are under `results/slingshot/<rule>/<analysis>/<job>/`. When a
job's `tradeseq_nknots` is null, the run stops at `tradeseq_evaluatek` for
that job and says so at start-up. Set the knots where the AIC levels off and
run again. Since the fit is its own rule, changing a plot setting re-runs
only the plots; this replaces `reuse_saved_fit`.

### Choosing the start cluster

On a first run, leave `start_cluster` null. The cluster with the highest
naive-marker score is used, and the rule report says so. Check the marker
dot plot and the naive-score table from `slingshot_embed`, then set
`start_cluster` (and `end_clusters` if you know the terminal states) and run
again.

## Reading the results

The condiments tests treat cells as independent, so with many cells even
small shifts become significant. The per-sample tests (one value per donor)
are the ones to trust for disease vs control. They need at least
`min_samples_per_condition` samples (default 3) per condition with at least
`min_cells_per_sample` cells. Each rule's report (`reports/rules/slingshot/`)
has the methods text and the figure legends, taken from the old
final_report.Rmd.

## Software

`env_r.yaml` (`tiger-slingshot-r`, R 4.5): Seurat, harmony, Bioconductor
slingshot, condiments, tradeSeq, SingleCellExperiment and BiocParallel, all
from conda-forge and bioconda (no post-install step).

## Not carried over

`make_analysis_files.R`, `run_all.R` and the generated per-group Rmd/R files
(replaced by `reproduce/slingshot/<job>.R`), the legacy `qs` reader (pipeline
objects are qs2), `install_packages.R` (replaced by the conda env),
`reuse_saved_fit` (see above) and the combined final report (the per-rule
reports replace it).

## Rules (generated)

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `slingshot_embed` | rule | Cells of one lineage group and comparison: config check, re-embedding, Slingshot clusters, start cluster, condition-mixing figures. |
| `slingshot_fit` | rule | Slingshot lineages and per-cell pseudotime, trajectory figures and curves refitted per condition. |
| `slingshot_condiments` | rule | condiments topology, progression and fate-selection tests between the conditions (cell level). |
| `slingshot_sample_tests` | rule | Per-sample mean pseudotime and lineage usage, Wilcoxon tests between the conditions, pseudotime densities. |
| `tradeseq_evaluatek` | rule | evaluateK: AIC per number of knots, to choose tradeseq_nknots (only when it is null). |
| `tradeseq_fit` | rule | tradeSeq fitGAM along the lineages with a smoother per condition, multi-threaded. |
| `tradeseq_tests` | rule | tradeSeq conditionTest and associationTest with BH FDR. |
| `tradeseq_plots` | rule | Smoothers, heatmap and UMAPs of the top genes that differ between the conditions. |
<!-- RULES:END -->
