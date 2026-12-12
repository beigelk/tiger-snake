"""Final outputs of the visualization module for rule all."""

from tiger_snake.context import context


def targets(config, paths):
    """Return the figure folders of every analysis object and result.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    an = context(config, paths).analyses
    v = lambda *p: paths.result("visualization", *p)
    out = []
    if config["visualization"]["umaps"]:
        out += [v("umaps", a, "tables", "umaps.tsv") for a in an.ids()]
    out += [v("proportion_plots", a, u["id"], "tables", "cells_per_sample.tsv") for a, u in an.each("composition")]
    out += [v("genelist_dotplot", a, uid, "tables", "genes_plotted.tsv") for a, uid in an.genelist_views()]
    for a, view in an.de_views():
        out += [v("volcano_plots", a, view, "figures"), v("de_heatmap", a, view, "figures")]
    out += [v("de_chords", a, view, "figures") for a, view in an.chord_views()]
    for a, u in an.each("fgsea"):
        out += [v("fgsea_plots", a, u["id"], "figures"), v("pathway_volcano_combo", a, u["id"], "figures")]
    return out
