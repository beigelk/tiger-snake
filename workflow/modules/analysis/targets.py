"""Final outputs of the analysis module for rule all."""

from tiger_snake.context import context

# unit kind -> (rule, output under tables/) ; composition and enrichment are per method
_TABLES = {
    "sc": [("de_sc", "de_results_combined.tsv")],
    "pseudobulk": [("de_pseudobulk", "de_results_combined.tsv")],
    "clone_size": [("de_clone_size", "de_results_combined.tsv")],
    "fgsea": [("fgsea", "fgsea_results_combined.tsv")],
    "coupling": [("celltype_coupling", "slopes.tsv")],
    "trajectory": [("trajectory", "pseudotime.tsv")],
}
_METHOD_TABLES = {
    "enrichment": {"ora": ("enrichment_ora", "ora_tables.tsv"), "gsea": ("enrichment_gsea", "gsea_tables.tsv")},
    "composition": {"sccomp": ("composition_sccomp", "sccomp_results.tsv"),
                    "propeller": ("composition_propeller", "propeller_results.tsv")},
}


def targets(config, paths):
    """Return every analysis object and the main table of every job in ``analyses``.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    an = context(config, paths).analyses
    out = [an.object_path(a) for a in an.ids()]
    for kind, rules in _TABLES.items():
        for aid, u in an.each(kind):
            out += [paths.result("analysis", rule, aid, u["id"], "tables", f) for rule, f in rules]
    for kind, methods in _METHOD_TABLES.items():
        for aid, u in an.each(kind):
            for m in u["methods"]:
                rule, f = methods[m]
                out.append(paths.result("analysis", rule, aid, u["id"], "tables", f))
    return out
