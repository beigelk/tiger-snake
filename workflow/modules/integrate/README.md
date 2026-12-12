# integrate

Merges every sample's object and integrates them with Harmony.

- `merge_seurat`: one object; cell names become `{Sample_ID}_{barcode}`,
  which is how scRepertoire names cells too.
- `harmonize_seurat`: join layers, normalise, PCA, clusters and UMAP before
  integration (`umap_unintegrated`), Harmony by `integrate.batch_column`
  (default `Full_ID`, one batch per sample), then UMAP, neighbours and
  clusters on `integrate.dims` Harmony dimensions. One UMAP per column in
  `integrate.umap_groups`. Output:
  `results/integrate/harmonize_seurat/objects/harmonized_seurat.qs2`.

## Software

`env_r.yaml` (R 4.4: Seurat 5, harmony, qs2).

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `merge_seurat` | rule | Merge every sample's processed Seurat object; cell names become {Sample_ID}_{barcode}. |
| `harmonize_seurat` | rule | Normalise, PCA, Harmony by integrate.batch_column, then clusters and UMAPs on the Harmony dimensions. |
<!-- RULES:END -->
