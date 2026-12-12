# repertoire

TCR repertoire and epitope rules on the annotated object. Every rule uses
the cells that have a clonotype (`CTaa` from `annotate_object`), then the
optional `repertoire.cell_filter` rules (e.g. T cells only). Conditions and
samples come from `repertoire.condition_col` and `repertoire.sample_col`;
the old scripts had `Full_Condition` and `Full_ID` hard-coded. The module
adds no jobs when no sample has TCR contigs.

| Rule | Output | From |
|---|---|---|
| `clone_size_plots` | clone-size bars (count, proportion) per condition and per sample; clonalHomeostasis per sample | `visualization/tcr_plots.R` |
| `trex_embedding` | Trex embedding (CoNGAfy + runTrex), clusters, UMAP, epitope colours | `trex_analysis.R` (dev-kb) |
| `epitope_annotate` | epitope calls (Trex annotateDB) per `{edit_dist}`; cells per species x condition; UMAPs | `annotate_epitopes.R` (dev-kb) |
| `epitope_tables` | species x condition, x clone size per condition, x sample per condition and clone size | `get_epitope_tables.R` (dev-kb) |
| `clonotype_overlap` | clonalOverlap between the samples of each condition, every clone call x method | `get_clonotype_overlap.R` (dev-kb) |
| `epitope_overlap` | the same on the epitope-annotated cells, plus shared epitope sequences between samples | `get_epitope_overlap.R` |
| `epitope_figures` | epitope species fractions per condition and clone size, and their PCA | epitope part of `visualization/more_figures.R` |

`{edit_dist}` takes each value of `repertoire.epitope.edit_dist` (default 0, 1, 2).

Changes from the old scripts:

- The overlap scripts passed `method = "raw"` whatever the method in the
  loop was, so every file showed raw counts; the method is used now, and the
  overlap values are also written as tables.
- `get_epitope_overlap.R` subset an undefined `s`, and its debug code at the
  end is gone; its shared-sequence count matrix is now an output.
- `trex_analysis.R` saved four downsampled runs by hand; `trex.downsample`
  sets one cap (cells per condition, `null` = all).
- `annotate_epitopes.R` dropped multi-species database entries by editing a
  global `Trex.database`; `epitope.single_species_only` does the same
  (`use_trex_database()` in `workflow/lib/R/repertoire.R`).
- The rest of `more_figures.R` (UMAPs by Sex/Race/Ethnicity, scplotter
  `CellStatPlot` and SCpubr bars) is covered by `visualization.umaps` and
  `proportion_plots`; one-off figures go to `custom_script`.

## Software

`env_r.yaml` (R 4.4, scRepertoire 2.2, R keras 2 with TensorFlow 2.16-2.18 and tf-keras for runTrex).
Trex is not on conda or Bioconductor in this form: `env_r.post.R` installs
it from GitHub (BorchLab/Trex, pinned commit; set `TREX_REF` to change).
`trex_embedding` uses the env's python for TensorFlow, or `trex.python`.
`trex.enabled` is off by default in the schema and on in `config/config.yaml`.

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `clone_size_plots` | rule | Clone-size bins per condition and per sample (counts and proportions) and clonalHomeostasis per sample (tcr_plots.R). |
| `trex_embedding` | rule | Trex embedding of the CDR3 sequences (CoNGAfy, runTrex), clusters and UMAP on it, epitope colours (trex_analysis.R). |
| `epitope_annotate` | rule | Epitope calls from the Trex database (annotateDB on one chain) at one edit distance, cells per species and condition, UMAPs (annotate_epitopes.R). |
| `epitope_tables` | rule | Cells per epitope species by condition, by clone size within each condition, and by sample within each condition and clone size (get_epitope_tables.R). |
| `clonotype_overlap` | rule | clonalOverlap between the samples of each condition for every clone call and method in repertoire.overlap (get_clonotype_overlap.R). |
| `epitope_overlap` | rule | clonalOverlap of the epitope-annotated cells per condition, and the number of epitope sequences each pair of samples shares (get_epitope_overlap.R). |
| `epitope_figures` | rule | Epitope species fractions per condition and clone size (bars) and their PCA (epitope part of more_figures.R). |
<!-- RULES:END -->
