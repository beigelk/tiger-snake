# ==============================================================================
# MODULE: slingshot
# Slingshot trajectories per lineage group, compared between two conditions:
# condiments tests, per-sample tests and tradeSeq (Taylor's slingshot-pipeline,
# one rule per step). Jobs are the slingshot_info units of each analysis
# (tiger_snake.analyses): {analysis} is the analysis object, {unit} is
# <group>__<disease>_vs_<control>. Settings: the `slingshot` config block,
# overridden by the lineage group and then by the slingshot_info entry.
# ==============================================================================

SL_SCRIPTS = os.path.join(MODULES_DIR, "slingshot", "scripts")
SL_ENV = r_env("slingshot")
SL_THREADS = config["slingshot"]["threads"]


def sl(rule_name, *parts):
    """Path under results/slingshot/{rule_name}/{analysis}/{unit}/."""
    return P.result("slingshot", rule_name, "{analysis}", "{unit}", *parts)


def sl_unit(wc):
    """The slingshot unit of the {analysis} and {unit} wildcards."""
    return AN.unit("slingshot", wc.analysis, wc.unit)


def sl_knots_set(wc):
    """Input of tradeseq_fit; fails with a clear message when tradeseq_nknots is null."""
    if sl_unit(wc)["settings"].get("tradeseq_nknots") is None:
        raise WorkflowError(f"{wc.analysis}/{wc.unit}: slingshot tradeseq_nknots is null; "
                            "run tradeseq_evaluatek, then set it")
    return sl("slingshot_fit", "objects", "slingshot_sce.qs2").format(analysis=wc.analysis, unit=wc.unit)


rule slingshot_embed:
    """Cells of one lineage group and comparison: config check, re-embedding, Slingshot clusters, start cluster, condition-mixing figures."""
    input:
        seurat_obj=an_object,
    output:
        sce=sl("slingshot_embed", "objects", "sce.qs2"),
        naive_scores=sl("slingshot_embed", "tables", "start_cluster_naive_scores.tsv"),
        cells_per_cluster=sl("slingshot_embed", "tables", "cells_per_cluster.tsv"),
        figures=directory(sl("slingshot_embed", "figures")),
    params:
        unit=sl_unit,
        figure_prefix=PROJECT,
    log:
        P.log("slingshot", "slingshot_embed", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("slingshot", "slingshot_embed", "{analysis}__{unit}")
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "slingshot_embed.R")


rule slingshot_fit:
    """Slingshot lineages and per-cell pseudotime, trajectory figures and curves refitted per condition."""
    input:
        sce=rules.slingshot_embed.output.sce,
    output:
        sce=sl("slingshot_fit", "objects", "slingshot_sce.qs2"),
        lineages=sl("slingshot_fit", "tables", "lineages.tsv"),
        pseudotime=sl("slingshot_fit", "tables", "pseudotime_per_cell.tsv"),
        figures=directory(sl("slingshot_fit", "figures")),
    params:
        unit=sl_unit,
        figure_prefix=PROJECT,
    log:
        P.log("slingshot", "slingshot_fit", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("slingshot", "slingshot_fit", "{analysis}__{unit}")
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "slingshot_fit.R")


rule slingshot_condiments:
    """condiments topology, progression and fate-selection tests between the conditions (cell level)."""
    input:
        sce=rules.slingshot_fit.output.sce,
    output:
        tests=sl("slingshot_condiments", "tables", "condiments_tests.tsv"),
    params:
        unit=sl_unit,
    log:
        P.log("slingshot", "slingshot_condiments", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("slingshot", "slingshot_condiments", "{analysis}__{unit}")
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "slingshot_condiments.R")


rule slingshot_sample_tests:
    """Per-sample mean pseudotime and lineage usage, Wilcoxon tests between the conditions, pseudotime densities."""
    input:
        pseudotime=rules.slingshot_fit.output.pseudotime,
    output:
        per_sample=sl("slingshot_sample_tests", "tables", "per_sample_summary.tsv"),
        tests=sl("slingshot_sample_tests", "tables", "sample_level_tests.tsv"),
        figures=directory(sl("slingshot_sample_tests", "figures")),
    params:
        unit=sl_unit,
        figure_prefix=PROJECT,
    log:
        P.log("slingshot", "slingshot_sample_tests", "{analysis}__{unit}"),
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "slingshot_sample_tests.R")


rule tradeseq_evaluatek:
    """evaluateK: AIC per number of knots, to choose tradeseq_nknots (only when it is null)."""
    input:
        sce=rules.slingshot_fit.output.sce,
    output:
        aic=sl("tradeseq_evaluatek", "tables", "evaluateK_aic.tsv"),
        figures=directory(sl("tradeseq_evaluatek", "figures")),
    threads: SL_THREADS
    resources:
        cpus_per_task=SL_THREADS,
    params:
        unit=sl_unit,
        figure_prefix=PROJECT,
    log:
        P.log("slingshot", "tradeseq_evaluatek", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("slingshot", "tradeseq_evaluatek", "{analysis}__{unit}")
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "tradeseq_evaluatek.R")


rule tradeseq_fit:
    """tradeSeq fitGAM along the lineages with a smoother per condition, multi-threaded."""
    input:
        sce=sl_knots_set,
    output:
        gam=sl("tradeseq_fit", "objects", "tradeseq_gam.qs2"),
        summary=sl("tradeseq_fit", "tables", "tradeseq_fit_summary.tsv"),
    threads: SL_THREADS
    resources:
        cpus_per_task=SL_THREADS,
    params:
        unit=sl_unit,
    log:
        P.log("slingshot", "tradeseq_fit", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("slingshot", "tradeseq_fit", "{analysis}__{unit}")
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "tradeseq_fit.R")


rule tradeseq_tests:
    """tradeSeq conditionTest and associationTest with BH FDR."""
    input:
        gam=rules.tradeseq_fit.output.gam,
    output:
        condition=sl("tradeseq_tests", "tables", "tradeseq_conditionTest.tsv"),
        association=sl("tradeseq_tests", "tables", "tradeseq_associationTest.tsv"),
    params:
        unit=sl_unit,
    log:
        P.log("slingshot", "tradeseq_tests", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("slingshot", "tradeseq_tests", "{analysis}__{unit}")
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "tradeseq_tests.R")


rule tradeseq_plots:
    """Smoothers, heatmap and UMAPs of the top genes that differ between the conditions."""
    input:
        gam=rules.tradeseq_fit.output.gam,
        condition=rules.tradeseq_tests.output.condition,
        sce=rules.slingshot_fit.output.sce,
    output:
        figures=directory(sl("tradeseq_plots", "figures")),
    params:
        unit=sl_unit,
        figure_prefix=PROJECT,
    log:
        P.log("slingshot", "tradeseq_plots", "{analysis}__{unit}"),
    conda:
        SL_ENV.conda
    container:
        SL_ENV.container
    script:
        os.path.join(SL_SCRIPTS, "tradeseq_plots.R")
