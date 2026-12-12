"""Final outputs of the repertoire module for rule all."""

from tiger_snake.context import context


def targets(config, paths):
    """Return the main table of every repertoire rule (none without TCR data).

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    if not context(config, paths).tcr_samples():
        return []
    cfg = config["repertoire"]
    r = lambda *p: paths.result("repertoire", *p)
    out = [r("clone_size_plots", "tables", "clone_size_counts.tsv"),
           r("clonotype_overlap", "overlap_index.tsv")]
    if cfg["trex"]["enabled"]:
        out.append(r("trex_embedding", "tables", "trex_clusters.tsv"))
    for ed in cfg["epitope"]["edit_dist"]:
        d = f"editdist{ed}"
        out += [r("epitope_annotate", d, "tables", "cells_per_species__condition.tsv"),
                r("epitope_tables", d, "epitope_tables.tsv"),
                r("epitope_overlap", d, "overlap_index.tsv"),
                r("epitope_figures", d, "tables", "epitope_fractions.tsv")]
    return out
