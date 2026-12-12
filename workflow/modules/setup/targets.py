"""Final outputs of the setup module for rule all."""


def targets(config, paths):
    """Return the copied config, the sample table and the sample status table.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    return [
        paths.config_copy(),
        paths.result("setup", "samplesheet", "sample_metadata.tsv"),
        paths.result("setup", "samplesheet", "sample_status.tsv"),
    ]
