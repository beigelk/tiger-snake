# annotate

Labels cells, adds sample-level columns and TCR clonotypes, and writes the
one annotated object that every later module starts from
(`results/annotate/annotate_object/objects/annotated_seurat.qs2`).

- `singler`: SingleR on the integrated object against
  `annotate.singler.reference`. That is a celldex dataset name
  (`MonacoImmuneData`, default; downloaded the first time, so the node needs
  internet) or a file: a SummarizedExperiment (`.rds`/`.qs2`) or a CSV of
  genes x labels. `label_column` picks the celldex label set (`label.fine`).
  Was `run_singler.R`.
- `relevel_celltypes`: maps every SingleR label to coarser levels
  (`celltype_level_1`, ...) and sets their order, from
  `annotate.celltype_levels` (the old `add_annotation_levels.json`). Was
  `celltype_releveling.R`.
- `derive_metadata`: makes new sample-level columns from sample-table
  columns (e.g. `Group` from `Full_Condition`), from
  `annotate.metadata_to_add` (the old `metadata_to_add.json`). Was
  `get_new_metadata.R`.
- `tcr_clones`: scRepertoire `combineTCR` on every sample's
  `filtered_contig_annotations.csv`, named by `Sample_ID`. Skipped when no
  sample has contigs. Was part of `add_tcr.R`.
- `annotate_object`: adds `<label_prefix>_labels`,
  `<label_prefix>_pruned_labels`, the levels (with the prefix), the derived
  columns and, with TCR data, `combineExpression` (`annotate.tcr.clone_call`,
  `clone_size` bins) plus a short `Clone_size` factor. Writes the cell and
  sample metadata tables and one UMAP (Harmony `umap`) per
  `annotate.umap_columns`. Was `annotate_seurat.R` and the rest of
  `add_tcr.R`.

## Mapping specs

`celltype_levels` and `metadata_to_add` take a JSON or YAML file, or the
mapping written in the config. Every entry makes one column:

```yaml
celltype_levels:
  celltype:                     # the SingleR labels themselves
    original_column: labels     # or pruned.labels
    levels: [Naive CD4 T cells, ...]
  celltype_level_1:
    source_column: celltype
    rules: {Naive CD4 T cells: CD4 T cells, ...}
    levels: [CD4 T cells, CD8 T cells, ...]
metadata_to_add:
  Psychosis:
    source_column: Full_Condition   # or source_columns: [a, b], keys "a,b"
    rules: {Control: "No", CH22: "No", CH22 + Psychosis: "Yes"}
    levels: ["No", "Yes"]
```

A value with no rule stops the job and the log lists it, as before. The
shared code is `workflow/lib/R/mappings.R`.

## Software

`env_r.yaml` (R 4.4: Seurat 5, SingleR, celldex, scRepertoire 2.2, qs2).

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `singler` | rule | Label every cell with SingleR against annotate.singler.reference (celldex MonacoImmuneData by default). |
| `relevel_celltypes` | rule | Map each SingleR label to the coarser levels in annotate.celltype_levels (celltype_level_1, ...), in order. |
| `derive_metadata` | rule | Make new sample-level columns (e.g. Group from Full_Condition) from annotate.metadata_to_add. |
| `tcr_clones` | rule | Combine every sample's TCR contigs with scRepertoire combineTCR (samples named by Sample_ID). |
| `annotate_object` | rule | Add the SingleR labels, cell-type levels, derived metadata and clonotypes (combineExpression, Clone_size) to the integrated object. |
<!-- RULES:END -->
