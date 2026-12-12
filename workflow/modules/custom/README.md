# custom

Runs your own R scripts on a pipeline object, with the pipeline's logging,
output folders and software, instead of running them by hand. Use it for
one-off figures and tables (the leftovers of
`additional_manuscript_materials.R`, the metadata UMAPs of
`more_figures.R`, ...). Add `custom` to `modules` and list the scripts:

```yaml
custom:
  env_module: visualization        # whose env_r.yaml (or image) the scripts run in
  scripts:
    - name: metadata_umaps         # job name and output folder
      script: workflow/modules/custom/examples/metadata_umaps.R
      analysis: null               # null = annotated object; or an analysis id, e.g. MAIN_ANALYSIS_ALL
      params: {columns: [Sex, Race, Ethnicity], celltype_col: Monaco_labels_grouped}
```

The script runs in its own environment holding `seu` (the object),
`out_dir` (`results/custom/<name>/output`), `params` (the entry's
`params`), `lib_dir` (`workflow/lib/R`, to `source()` the pipeline's
functions) and snake-core's `log_message()`, `plot_pdf_and_png()` and
`write_table()`. Seurat, ggplot2, dplyr and qs2 are loaded. Editing the script reruns the
job (it is an input). `examples/metadata_umaps.R` is a working example.

## Software

No env of its own: `custom.env_module` picks a module env (default
`visualization`; `analysis` for DE and gene sets, `repertoire` for
scRepertoire and Trex). That module's env must exist, so build it even if
the module itself is not in `modules`.

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `custom_script` | rule | Run one custom.scripts entry: the script gets `seu`, `out_dir`, `params` and the core helpers. |
<!-- RULES:END -->
