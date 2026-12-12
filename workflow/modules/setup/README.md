# setup

Records what a run used and stages the inputs.

- `copy_config`: the config after defaults are filled in, in `config/`.
- `samplesheet`: `sample_metadata.tsv` (every sample that runs, with its
  metadata columns) and `sample_status.tsv` (every h5 file and metadata row,
  with `run` or `excluded` and why). The table is built by
  `workflow/lib/tiger_snake/samples.py` from `datasets.<dataset>`: h5 files
  in `gex_dir`, sample names from `sample_regex`, IDs after
  `sample_id_remove`, the main sheet's IDs after `id_remove` and
  `id_digit_prefix`, then the rename table, the supplementary table and
  `metadata.filter`. This replaces `setup/prepare_metadata.R`, which ran
  while the Snakefile was parsed; the 22q choices are now in the config.
- `stage_inputs`: a link to (or copy of, `setup.stage: copy`) each h5 file
  under `results/setup/stage_inputs/`. The old `copy_and_symlink` copied the
  files into `~/temp`; nothing is written to the home folder now.

## Rules

<!-- RULES:START -->
| Rule | Kind | What it does |
|---|---|---|
| `copy_config` | rule | Copy the run's config (after defaults are filled in) into the output folder. |
| `samplesheet` | rule | Write the sample metadata table (h5 files joined to the metadata sheets) and every sample's status. |
| `stage_inputs` | rule | Link (or copy, setup.stage: copy) one sample's h5 file into the output folder. |
<!-- RULES:END -->
