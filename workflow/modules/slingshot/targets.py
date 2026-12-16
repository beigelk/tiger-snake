"""Final outputs of the slingshot module for rule all."""

from snake_core.logging import log_message

from tiger_snake.context import context

# rule -> outputs under the unit folder that rule all asks for
_ALWAYS = [
    ("slingshot_condiments", "tables", "condiments_tests.tsv"),
    ("slingshot_sample_tests", "tables", "sample_level_tests.tsv"),
]
_TRADESEQ = [
    ("tradeseq_tests", "tables", "tradeseq_conditionTest.tsv"),
    ("tradeseq_plots", "figures"),
]


def targets(config, paths):
    """Return the tests, tradeSeq results and figures of every slingshot_info unit.

    A unit with tradeseq_nknots null stops at tradeseq_evaluatek (its AIC
    table and figure); set the knots and re-run for the tradeSeq rules.

    Args:
        config: Snakemake config dict.
        paths: snake_core.paths.ProjectPaths for this run.
    """
    an = context(config, paths).analyses
    out = []
    for aid, u in an.each("slingshot"):
        res = lambda *p: paths.result("slingshot", p[0], aid, u["id"], *p[1:])
        out += [res(*t) for t in _ALWAYS]
        if u["settings"].get("tradeseq_nknots") is None:
            log_message(f"slingshot {aid}/{u['id']}: tradeseq_nknots is null, so this run stops at "
                        "tradeseq_evaluatek; set the knots where its AIC levels off and run again", level="WARN")
            out.append(res("tradeseq_evaluatek", "tables", "evaluateK_aic.tsv"))
        else:
            out += [res(*t) for t in _TRADESEQ]
    if not out:
        log_message("The slingshot module is on but no analysis has slingshot_info", level="WARN")
    return out
