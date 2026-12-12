# preprocess

One Seurat object per sample, then QC and filtering.

- `make_seurat`: reads the sample's h5 file (the Gene Expression matrix when
  it has more than one feature type) and adds the sample's row of
  `sample_metadata.tsv` to every cell. The object's project name and
  `Full_ID` are the `Sample_ID`.
- `filter_and_process`: QC plots before filtering, then keeps cells with
  `nCount_RNA > nCount_RNA_min`, `nFeature_RNA_min < nFeature_RNA <
  nFeature_RNA_max` and `percent.mt < percent_mt_max` (`preprocess.filter`),
  and normalises, scales, runs PCA (PCs from `get_pcs()`), clusters and UMAP.
  QC plots after filtering.
- `qc_summary`: cells before and after filtering for every sample in
  `results/preprocess/preprocess_summary.tsv`.

Outputs are in `results/preprocess/{rule}/{dataset}/` (`objects/`,
`tables/`, `figures/`).

## Software

`env_r.yaml` (R 4.4: Seurat 5, qs2, hdf5r).

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `make_seurat` | rule | Build one sample's Seurat object from its h5 file, with its row of the sample table on every cell. |
| `filter_and_process` | rule | QC plots before and after filtering, filter cells (preprocess.filter), then normalise, cluster and run UMAP. |
| `qc_summary` | rule | Join every sample's cell counts before and after filtering into one table. |
<!-- RULES:END -->
