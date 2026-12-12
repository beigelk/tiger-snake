"""Final outputs of the custom module for rule all."""


def targets(config, paths):
    """Return the done table of every custom.scripts entry.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    return [paths.result("custom", e["name"], "done.tsv") for e in config["custom"]["scripts"]]
