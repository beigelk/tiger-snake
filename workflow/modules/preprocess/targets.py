"""Final outputs of the preprocess module for rule all."""

from tiger_snake.context import context


def targets(config, paths):
    """Return each sample's processed Seurat object and the QC summary table.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    ctx = context(config, paths)
    objs = [paths.result("preprocess", "filter_and_process", d, "objects", f"{s}_Seurat_processed.qs2") for d, s in ctx.usable]
    return [objs, paths.result("preprocess", "preprocess_summary.tsv")]
