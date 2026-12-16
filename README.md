# tiger-snake

**T**CR-seq, **i**mmune cell annotation, **g**ene expression, **e**pitope
annotation and **r**epertoires of clones: a Snakemake pipeline for 10x
Genomics 5' single-cell RNA + TCR data, from Cell Ranger filtered matrices
and contigs to annotated cells, clonotypes and epitopes, differential
expression, gene sets, composition, figures and a report.

It is built on [snake-core](../snake-core) (in `core/`), the shared base of
the serpentarium pipelines (rat-snake and sunbeam-snake use the same core):
the controller, logging, output paths, software modes, R script set-up and
the report builder.

## Modules

They run in this order; each needs the ones before it (see `MODULE_NEEDS`
in `workflow/Snakefile`).

| Module | What it does |
|---|---|
| [setup](workflow/modules/setup/README.md) | Copies the config, matches h5 files and TCR contigs to the sample tables, gives every sample a status, stages the inputs |
| [preprocess](workflow/modules/preprocess/README.md) | Seurat object per sample, QC filtering, normalisation and clustering |
| [integrate](workflow/modules/integrate/README.md) | Merge, Harmony, clusters and UMAP |
| [annotate](workflow/modules/annotate/README.md) | SingleR labels, cell-type levels, sample metadata, scRepertoire clonotypes and clone sizes |
| [repertoire](workflow/modules/repertoire/README.md) | Clone-size plots, clonal overlap, Trex embedding, epitope calls, tables and figures |
| [analysis](workflow/modules/analysis/README.md) | Per `analyses` entry: subsets, single-cell / pseudobulk / clone-size DE, fgsea, clusterProfiler, composition (sccomp, propeller), coupling, trajectory |
| [slingshot](workflow/modules/slingshot/README.md) | Per lineage group and comparison (`slingshot_info`): Slingshot lineages and pseudotime, condiments and per-sample tests, tradeSeq genes |
| [visualization](workflow/modules/visualization/README.md) | UMAPs, proportions, gene-list dot plots, DE heatmaps, volcanos, fgsea lollipops, pathway + volcano panels, chord diagrams |
| [custom](workflow/modules/custom/README.md) | Your own R scripts on a pipeline object, with logging and an env (optional) |
| [report](workflow/modules/report/README.md) | One report of figures and tables as HTML, Word and Notion-ready Word, plus one methods-style report per rule |

`modules` in the config turns modules on and off (e.g. stop after
`annotate`). The analyses (subsets and the jobs run on each) are described
in the `analyses` block, in the format of the earlier `ANALYSES` config; see
the [analysis README](workflow/modules/analysis/README.md). An analysis can
also start from the repertoire module's epitope object
(`seurat_obj: epitope_editdist2`), e.g. to compare Self-Ag and CMV cells.

## Getting the code

The pipeline needs its `core/` submodule.

### From GitHub

```bash
git clone --recurse-submodules -b restructure https://github.com/beigelk/tiger-snake.git
```

### From the git bundles

`tiger-snake.bundle` and `snake-core.bundle` are git repositories in one
file each, history included (`dev-kb` and `restructure`). In your existing
tiger-snake clone:

```bash
git fetch /path/to/tiger-snake.bundle restructure:restructure
git checkout restructure
git config submodule.core.url /path/to/snake-core.bundle
git -c protocol.file.allow=always submodule update --init   # git blocks local submodules otherwise
```

To push: `git push -u origin restructure`. `.gitmodules` uses the relative
URL `../snake-core.git`, so on GitHub the submodule resolves to the
`snake-core` repo next to `tiger-snake`; then
`git config --unset submodule.core.url`.

## Set up (once)

```bash
bash envs/create_module_envs.sh       # one conda env per module env file (tiger-annotate-r, ...)
```

The env that runs Snakemake itself is created by the controller the first
time it runs (`envs/conda_setup.sh`). Some R packages are not on conda and
are installed after the env is built by the module's `env_r.post.R`: Trex
(repertoire, from GitHub) and cmdstanr (analysis, from r-universe). The
analysis and visualization `env_r.post.R` also download the MSigDB gene sets
that msigdbr (>= 26) reads into `resources/msigdbr/` in the pipeline folder
(`analysis.fgsea.msigdbr_cache`), so fgsea jobs on compute nodes without
internet find them there. Those steps need internet once; on a server that
blocks downloads, use GMT files for the gene sets and install Trex from a
copy of its repository (`R CMD INSTALL Trex/` with the env's R).

## Run

```bash
cp config/config.yaml config/my_project.yaml       # then edit it
bash tiger-snake.sh -c config/my_project.yaml               # dry run (default)
bash tiger-snake.sh -c config/my_project.yaml -r run        # run here
bash tiger-snake.sh -c config/my_project.yaml -r run -e slurm
bash tiger-snake.sh -c config/my_project.yaml -r run -- --until annotate_object   # anything after -- goes to snakemake
bash tiger-snake.sh -c config/my_project.yaml -r jobs       # this project's Slurm jobs
```

With `-e slurm` each job is named `<rule>.<wildcards>.tiger-snake_<project>`
(e.g. `make_seurat.22q.C101.tiger-snake_22q_5prime_V4`); memory and time per
rule are in `profiles/slurm/config.yaml`. Each job's Slurm log is under
`.snakemake/slurm_logs/`.

Every option is in `config/config.yaml` (the 22q 5' project's values) and
described, with its default, in `config/config.schema.yaml`; the config is
checked against the schema at start-up.

Outputs go to `{output_root}/{name}_{version}/`:

```
config/                  the config with defaults filled in
results/{module}/...     every table, object (qs2) and figure
reports/                 report.html, report.docx, report_notion.docx
logs/{module}/           one log per job
benchmarks/{module}/     time and memory per job
debug/{module}/          saved Snakemake objects (debug: true)
```

## Disk space

Nothing the pipeline writes goes to your home folder: results, logs and
Snakemake's state are in the output folder and `.snakemake/`, temporary
files in `tmp/`, caches (Snakemake's source cache, the sccomp Stan models,
the Apptainer image cache) in `.snakemake/cache/`. Keep the pipeline folder
on a project or scratch file system, or set `project.output_root` to one
(on our cluster `/scr1/users/<username>/...`, 20 TB; write the path out,
`$USER` is not expanded in the config).

Conda decides where envs and packages go (often `~/.conda`). The module
envs take several GB (the repertoire env carries TensorFlow), so point
conda elsewhere before `envs/create_module_envs.sh`, in `~/.condarc`:

```yaml
envs_dirs: [/scr1/users/<username>/conda/envs]
pkgs_dirs: [/scr1/users/<username>/conda/pkgs]
```

## Debugging

With `debug: true`, every R job saves its Snakemake object to
`debug/{module}/{job}.rds`. In R, from the repo root:

```r
Sys.setenv(SNAKE_CORE = "core")
snakemake <- readRDS("output/22q_5prime_V4/debug/repertoire/epitope_annotate__editdist2.rds")
source("workflow/modules/repertoire/scripts/epitope_annotate.R")   # or step through it
```

## Software environments

`software.mode` picks where each rule's software comes from:

| Mode | Software |
|---|---|
| `conda` (default) | Named envs from `envs/create_module_envs.sh`, e.g. `tiger-annotate-r` |
| `conda_yaml` | Snakemake builds each env from its env file |
| `container` | Singularity/Apptainer images `{registry}/tiger-{module}-r:{image_tag}`, built by GitHub Actions (`.github/workflows/images.yml`) |
| `none` | Whatever is on PATH |

R versions differ by module because of what conda-forge and bioconda
build: annotate and repertoire use R 4.4 (scRepertoire 2.2), analysis and
visualization R 4.5 (sccomp 2.x, speckle), slingshot R 4.5 (slingshot,
condiments, tradeSeq), and the trajectory step has its own R 4.4 env
(monocle3). By default R uses only the env's packages
(`software.r_library: null`); a library there goes first on every script's
library path and must be built for that env's R.

## Tests

```bash
bash tests/run_tests.sh       # unit tests, rule docs check, dry run (no R needed)
bash tests/run_synthetic.sh   # every module on a small synthetic project (conda envs)
```

The synthetic project (`tests/make_synthetic.py`) has six samples in three
conditions, five cell types with a condition effect in T cells, TCR contigs
with expanded clones and public CDR3s that match the Trex epitope database,
22q-style metadata sheets and a GMT gene-set file.
`tests/test_synthetic_outputs.py` checks the results.

## Sharing what was run

Every R job also leaves, in the output folder:

- `reproduce/<module>/<job>.R`: a standalone R script for that job. Every
  input, output, parameter and config value is written out at the top, then
  the rule's script follows unchanged. Change a value or the plot code and run
  `Rscript reproduce/<module>/<job>.R` (in the module's env); it writes to
  `rerun/` so the pipeline's results are kept. Zip `reproduce/` to share it:
  it holds copies of the scripts and helpers it needs. `OUT` at the top of
  each file points at the output folder; change it if the results moved.
- `reports/rules/<module>/<rule>/<rule>.html`, `.docx` and `_notion.docx`:
  one report per rule, written like a methods section (what the step does,
  its settings, software versions), then per job its inputs and its figures
  and tables with numbered legends. `reports/rules/index.html` lists them.
  The `_notion.docx` keeps to headings, plain text, simple tables and images,
  so it imports cleanly into Notion.

`export:` in the config turns these off (`r_scripts`, `reports`) and sets
how many rows, figures and tables a report shows.

## Layout

```
tiger-snake.sh               controller (core/shell/controller.sh)
config/config.yaml           example config; config.schema.yaml documents every option
profiles/{local,slurm}/      Snakemake profiles (resources per rule)
envs/                        Snakemake env and module env set-up
workflow/Snakefile           reads the config and includes the modules
workflow/lib/tiger_snake/    samples, analyses and their paths (Python)
workflow/lib/R/              R functions shared by scripts (DE, fgsea, repertoire, ...)
workflow/modules/{module}/   {module}.smk, targets.py, scripts/, env files, README.md
core/                        snake-core (submodule)
tests/                       synthetic data, unit tests, test scripts
```

## Documentation

Each module's README describes its outputs and options and ends with a rule
table generated from the rule docstrings
(`python core/bin/update_rule_docs.py workflow/modules`). Every script starts
with a header saying what it does and which old script it came from, and
every function is documented. [MIGRATION.md](MIGRATION.md) maps the old
layout, scripts and config keys to the new ones.
