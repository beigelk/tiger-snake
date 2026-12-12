"""Final outputs of the annotate module for rule all."""

from tiger_snake.context import context


def targets(config, paths):
    """Return the annotated object and its cell and sample metadata tables.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    ctx = context(config, paths)
    return [
        ctx.annotated_object,
        paths.result("annotate", "annotate_object", "tables", "sample_metadata.tsv"),
    ]
