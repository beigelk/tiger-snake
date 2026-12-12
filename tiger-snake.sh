#!/usr/bin/env bash

# Snakemake pipeline for 10x 5' single-cell RNA + TCR data
# TCR-seq (t), immune cell annotation (i), gene expression (g), epitope
# annotation (e) and repertoires of clones (r): per-sample Seurat objects,
# Harmony integration, SingleR annotation, scRepertoire clonotypes, Trex
# epitopes, differential expression, pathways, composition, plots and a report.

##################################################
################# USAGE EXAMPLE ##################
# bash tiger-snake.sh \
#   -c config/config.yaml \
#   -r run \
#   -e slurm
#
# Anything after -- goes straight to snakemake:
# bash tiger-snake.sh -c config/config.yaml -r run -- --until harmonize_seurat
##################################################

PIPELINE_NAME="tiger-snake"
SNAKEFILE="workflow/Snakefile"
PROFILES_DIR="profiles"

cd "$(dirname "${BASH_SOURCE[0]}")"

if [[ ! -f core/shell/controller.sh ]]; then
    echo "core/ is empty. Run: git submodule update --init" >&2
    exit 1
fi

source core/shell/controller.sh
snake_main "$@"
