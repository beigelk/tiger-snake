# Moving from the dev layout

What changed when tiger-snake was restructured onto snake-core (branch
`restructure`, from `dev-kb`; its first commit is the newer local working
copy as it was). The analysis is the same; file locations, config keys and
some output names changed, the bespoke and dev scripts became rules, and
bugs found on the way were fixed (listed at the end).

## Running

| Before | Now |
|---|---|
| `bash tiger-snake.sh -c config.yaml -r run` | same, plus `-e local|slurm`, `-s` (use the active env), `-r jobs` and `-- <snakemake args>` |
| `envs/conda.sh`, the 277-line `environment.yml`, `gcc_setup.sh`, `renv_setup.sh`, `conda_env.sh`, `env_vars.sh`, `requirements.txt`, `renv.lock` | `envs/conda_setup.sh` (Snakemake env) and `envs/create_module_envs.sh` (one env per module env file); images for `software.mode: container` |
| only setup, make_seurat, filter_and_process, merge and Harmony ran; the rest by hand | every step is a rule; `modules` picks which run |
| outputs copied to `~/temp` | outputs, temp files and caches stay in the pipeline / output folder (`project.output_root`) |
| `.qs` objects | `.qs2` objects |

## Files

| Before | Now |
|---|---|
| `snakemake/Snakefile`, `snakemake/config/base.yaml` | `workflow/Snakefile` (module list: `modules` in the config) |
| `config/config.yaml` | `config/config.yaml` (+ `config/config.schema.yaml`) |
| `snakemake/profiles/` | `profiles/` |
| `snakemake/workflow/rules/<step>/*.smk` | `workflow/modules/<module>/<module>.smk` |
| `snakemake/workflow/setup/prepare_metadata.R`, `rules/setup/*.smk` | setup module (`workflow/lib/tiger_snake/samples.py`) |
| `scripts/preprocessing/{make_seurat,filter_and_process}.R` | `preprocess/scripts/` |
| `scripts/integration/{merge_seurat,harmonize_seurat}.R` | `integrate/scripts/` |
| `03_annotation/run_singler.R` | `annotate/scripts/singler.R` |
| `03_annotation/celltype_releveling.R` | `annotate/scripts/relevel_celltypes.R` |
| `03_annotation/get_new_metadata.R`, `annotation/build_new_metadata.R` | `annotate/scripts/derive_metadata.R` |
| `03_annotation/add_tcr.R` | `annotate/scripts/tcr_clones.R` (combineTCR) and `annotate_object.R` (combineExpression) |
| `03_annotation/annotate_seurat.R` | `annotate/scripts/annotate_object.R` |
| `04_analysis/prepare_analysis.R` | `analysis/scripts/subset_object.R` |
| `04_analysis/diff_exp.R`, `rules/analysis/diff_exp_sc.smk` | `analysis/scripts/de_sc.R` |
| `utils/pseudobulk.R`, `dev/tcell_pseudobulk.R` | `analysis/scripts/de_pseudobulk.R`, `de_clone_size.R`; Group / Clone_size recodes in `annotate.metadata_to_add` |
| `utils/de_and_fgsea.R`, `de_chord.R`, `pseudobulk*.R`, the copies in `dev/bcells*.R` | `workflow/lib/R/{de,fgsea,pathway_volcano_combo,pseudobulk,pseudobulk_clone,chord}.R` (one copy) |
| `dev/bcells_clusters_profiler.R` | `analysis` rules `enrichment_ora`, `enrichment_gsea` |
| `analysis/cell_type_compositon.R` | `analysis` rules `composition_sccomp`, `composition_propeller` |
| `dev/celltype_correlation.R` | `analysis` rule `celltype_coupling` |
| `dev/trajectory.R` | `analysis` rule `trajectory` (own env, monocle3 >= 1.4) |
| `04_analysis/annotate_epitopes.R` | `repertoire` rule `epitope_annotate` |
| `04_analysis/get_epitope_tables.R` | `repertoire` rule `epitope_tables` |
| `04_analysis/get_clonotype_overlap.R`, `get_epitope_overlap.R` | `repertoire` rules `clonotype_overlap`, `epitope_overlap` (`scripts/overlap.R`) |
| `04_analysis/trex_analysis.R` | `repertoire` rule `trex_embedding` |
| `visualization/tcr_plots.R` | `repertoire` rule `clone_size_plots` |
| `visualization/more_figures.R` | epitope part: `repertoire` rule `epitope_figures`; metadata UMAPs: `visualization.umaps` or `custom/examples/metadata_umaps.R` |
| `visualization/make_umaps.R` | `visualization` rule `umaps` |
| `visualization/make_proportion_plots.R` | `visualization` rule `proportion_plots` |
| `visualization/make_cytokine_heatmaps.R` | `visualization` rule `genelist_dotplot` |
| `visualization/de_gene_heatmap.R` | `visualization` rule `de_heatmap` |
| `visualization/deg_chords.R`, `bespoke/sketch.R` | `visualization` rule `de_chords` |
| `bespoke/additional_manuscript_materials.R` | config: the `EPITOPE_ANALYSIS` example (Self-Ag vs CMV in Large + Hyperexpanded clones), `genelist_dotplot`, `proportion_plots`, `clone_size_plots`, `epitope_figures`; anything else through `custom` |
| `dev/test.R` | (mock-up of the combo plot; the real one is `pathway_volcano_combo`) |
| `utils/utils.R`, `utils_seurat.R` | `core/R/` (logging, `plot_pdf_and_png`, `write_table`) and `workflow/lib/R/{seurat_helpers,subset}.R` |
| `rules/analysis/chi_square.smk` | dropped |
| slingshot-pipeline (`config.R`, `templates/trajectory_analysis.Rmd`) | `slingshot` module: `slingshot` config block + `slingshot_info` per analysis; rules `slingshot_embed`, `slingshot_fit`, `slingshot_condiments`, `slingshot_sample_tests`, `tradeseq_evaluatek`, `tradeseq_fit`, `tradeseq_tests`, `tradeseq_plots` |
| slingshot-pipeline `00_inspect_object.R` | the config check at the start of `slingshot_embed` |
| slingshot-pipeline `make_analysis_files.R`, `run_all.R`, `templates/final_report.Rmd`, `install_packages.R` | `reproduce/slingshot/<job>.R`, Snakemake, the per-rule reports and `workflow/modules/slingshot/env_r.yaml` |

## Config keys

| Before | Now |
|---|---|
| `PROJECT: {NAME, VERSION}` | `project: {name, version, output_root}` |
| `SAMPLES.DATA_DIR` | `datasets.<d>.gex_dir` (+ `h5_suffix`, `sample_regex`, `sample_id_remove`) |
| `ANNOTATION.TCR_ANNO_DATA_DIR` | `datasets.<d>.tcr_dir` (+ `tcr_suffix`) |
| `METADATA: {MAIN, SUPP, RENAME}` | `datasets.<d>.metadata: {main, supplementary, rename, filter}`; the ID rules of `prepare_metadata.R` are options there |
| `METADATA.ADDITIONAL` | `annotate.metadata_to_add` (the same JSON, or YAML) |
| `ANNOTATION: {LABEL_PREFIX, ADD_CELLTYPES, SAMPLE_ID}` | `annotate.singler.label_prefix`, `annotate.celltype_levels`; the sample column is always `Sample_ID` |
| `TCR.TCR_SUBSET_INFO` | `repertoire.cell_filter` (rules in the `subset_info` format) |
| `ANALYSES.<name>.<type>.{SUBSET_INFO, DIFF_EXP_INFO, PSEUDOBULK_INFO, ...}` | `analyses.<name>.<type>.{subset_info, diff_exp_info, pseudobulk_info, ...}`: same layout, lower-case keys; new lists `clone_size_info`, `fgsea_info`, `enrichment_info`, `composition_info`, `coupling_info`, `trajectory_info` |
| `SEURAT_OBJ: seurat_main` | not needed (ALL starts from the annotated object, other types from ALL); `seurat_obj: epitope_editdist<N>` starts an analysis from the epitope object |
| `CFG` lists inside the dev scripts | `analysis.{de, fgsea, enrichment, composition, coupling}` and `visualization.*` |
| hard-coded `Full_Condition`, `Full_ID`, `cloneSize` in the TCR scripts | `repertoire.{condition_col, sample_col, clone_size_col}` |
| — | `seed`, `debug`, `modules`, `software`, `r_options`, `setup.stage`, `preprocess.filter`, `integrate.*`, `repertoire.*`, `custom`, `report` |

## Outputs

Everything is under `{output_root}/{name}_{version}/`: `results/{module}/{rule}/...`
(`objects/`, `tables/`, `figures/`), `logs/`, `benchmarks/`, `reports/`, `debug/`,
plus `reproduce/` (a standalone R script per job), `records/` (what each job did) and
`reports/rules/` (a methods-style report per rule); see "Sharing what was run" in the README.
DE results keep the old layout under each job's folder:
`<comparison>/<cell_type>/<comparison>__<cell_type>__results_{raw,filtered}`,
plus one combined table per job (`tables/de_results_combined.tsv`).

## Fixes

- `get_clonotype_overlap.R` and `get_epitope_overlap.R` always passed
  `method = "raw"` to clonalOverlap, so the overlap, Morisita, Jaccard and
  cosine files all showed raw counts. The method is used now.
- `get_epitope_overlap.R` subset an undefined object `s` before its loop.
- `trex_analysis.R` and `annotate_epitopes.R` read and wrote fixed
  `snakemake/results/...` paths and saved four downsampled Trex objects by hand.
- `dev/trajectory.R` used variables before defining them; monocle3 1.3 fails
  with igraph 2 in `cluster_cells`, so the env needs monocle3 >= 1.4.
- Comparisons now follow `condition_levels` / `meta_comparison` order instead
  of the alphabetical order (e.g. `CH22_vs_Control`, not `Control_vs_CH22`).
- sccomp's compiled Stan model went to a path inside the conda build; it is
  cached in the pipeline's cache folder now.
- The chord diagrams for single-cell DE with `group_by` failed (no
  `condition` column); comparisons are passed explicitly.
- The isilon `.libPaths()`, `BiocManager::install()` calls and inline
  recodes are gone from the scripts.
