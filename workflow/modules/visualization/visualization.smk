# ==============================================================================
# MODULE: visualization
# Figures from the analysis objects and results: UMAPs, proportions, gene-list
# dot plots, DE heatmaps, volcanos, fgsea lollipops, pathway + volcano panels
# and chord diagrams. Uses the analysis module's units ({analysis}, {unit});
# DE figures take a {view} = <kind>__<unit> (sc, pseudobulk, clone_size).
# ==============================================================================

VIZ_SCRIPTS = os.path.join(MODULES_DIR, "visualization", "scripts")
VIZ_CFG = config["visualization"]
VIZ_ENV = r_env("visualization")

wildcard_constraints:
    view="(sc|pseudobulk|clone_size)__[^/]+",


def viz(rule_name, *parts):
    """Path under results/visualization/{rule_name}/."""
    return P.result("visualization", rule_name, *parts)


def view_results(wc):
    """The results folder of the DE unit behind a {view}."""
    kind, u = AN.de_view(wc.analysis, wc.view)
    return AN.de_dir(kind, wc.analysis, u["id"])


def fgsea_collection(wc):
    """Name and spec of the gene-set collection of a fgsea {unit}."""
    name = AN.unit("fgsea", wc.analysis, wc.unit)["collection"]
    return {"name": name, "spec": AN_CFG["fgsea"]["collections"][name]}


rule umaps:
    """UMAPs of an analysis object for each visualization.umaps entry (label colours, one panel per group)."""
    input:
        seurat_obj=an_object,
    output:
        figures=directory(viz("umaps", "{analysis}", "figures")),
        done=viz("umaps", "{analysis}", "tables", "umaps.tsv"),
    params:
        umaps=VIZ_CFG["umaps"],
        figure_prefix=lambda wc: f"{PROJECT}__{wc.analysis}",
    log:
        P.log("visualization", "umaps", "{analysis}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "umaps.R")


rule proportion_plots:
    """Cells and percent of cells per cell type and sample, boxplots by group with the propeller FDR (composition_info)."""
    input:
        seurat_obj=an_object,
        propeller=lambda wc: (
            [an("composition_propeller", wc.analysis, wc.unit, "tables", "propeller_results.tsv")]
            if "propeller" in AN.unit("composition", wc.analysis, wc.unit)["methods"] else []
        ),
    output:
        figures=directory(viz("proportion_plots", "{analysis}", "{unit}", "figures")),
        table=viz("proportion_plots", "{analysis}", "{unit}", "tables", "cells_per_sample.tsv"),
    params:
        unit=an_unit("composition"),
        size=VIZ_CFG["proportion"],
        figure_prefix=lambda wc: f"{PROJECT}__{wc.analysis}",
    log:
        P.log("visualization", "proportion_plots", "{analysis}__{unit}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "proportion_plots.R")


rule genelist_dotplot:
    """Dot plot and stacked violin plot of each examine_genes list by condition x cell type (diff_exp_info)."""
    input:
        seurat_obj=an_object,
        gene_lists=lambda wc: [g["gene_list"] for g in AN.unit("sc", wc.analysis, wc.unit)["examine_genes"]],
    output:
        figures=directory(viz("genelist_dotplot", "{analysis}", "{unit}", "figures")),
        done=viz("genelist_dotplot", "{analysis}", "{unit}", "tables", "genes_plotted.tsv"),
    params:
        unit=an_unit("sc"),
        size=VIZ_CFG["genelist"],
        figure_prefix=lambda wc: f"{PROJECT}__{wc.analysis}",
    log:
        P.log("visualization", "genelist_dotplot", "{analysis}__{unit}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "genelist_dotplot.R")


rule de_heatmap:
    """Heatmap of the top up genes per cell type for each comparison of a DE result."""
    input:
        seurat_obj=an_object,
        de=lambda wc: AN.de_combined(AN.de_view(wc.analysis, wc.view)[0], wc.analysis,
                                     AN.de_view(wc.analysis, wc.view)[1]["id"]),
    output:
        figures=directory(viz("de_heatmap", "{analysis}", "{view}", "figures")),
    params:
        kind=lambda wc: AN.de_view(wc.analysis, wc.view)[0],
        unit=lambda wc: AN.de_view(wc.analysis, wc.view)[1],
        heatmap=VIZ_CFG["heatmap"],
        figure_prefix=lambda wc: f"{PROJECT}__{wc.analysis}",
    log:
        P.log("visualization", "de_heatmap", "{analysis}__{view}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "de_heatmap.R")


rule volcano_plots:
    """Volcano plot of every comparison and cell type of a DE result."""
    input:
        results=view_results,
    output:
        figures=directory(viz("volcano_plots", "{analysis}", "{view}", "figures")),
    params:
        volcano=VIZ_CFG["volcano"],
        de=AN_CFG["de"],
    log:
        P.log("visualization", "volcano_plots", "{analysis}__{view}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "volcano_plots.R")


rule fgsea_plots:
    """Lollipop plots (all significant and top n pathways) of every fgsea result."""
    input:
        results=lambda wc: an("fgsea", wc.analysis, wc.unit, "results"),
    output:
        figures=directory(viz("fgsea_plots", "{analysis}", "{unit}", "figures")),
    params:
        collection=lambda wc: fgsea_collection(wc)["name"],
        fgsea=VIZ_CFG["fgsea"],
    log:
        P.log("visualization", "fgsea_plots", "{analysis}__{unit}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "fgsea_plots.R")


rule pathway_volcano_combo:
    """Lollipop of the top pathways beside a volcano of their leading-edge genes, per comparison and cell type."""
    input:
        de_results=lambda wc: AN.de_dir(AN.unit("fgsea", wc.analysis, wc.unit)["de_kind"], wc.analysis,
                                        AN.unit("fgsea", wc.analysis, wc.unit)["de_id"]),
        fgsea_results=lambda wc: an("fgsea", wc.analysis, wc.unit, "results"),
    output:
        figures=directory(viz("pathway_volcano_combo", "{analysis}", "{unit}", "figures")),
    params:
        collection=fgsea_collection,
        species=AN_CFG["fgsea"]["species"],
        msigdbr_cache=MSIGDBR_CACHE,
        combo=VIZ_CFG["combo"],
    log:
        P.log("visualization", "pathway_volcano_combo", "{analysis}__{unit}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "pathway_volcano_combo.R")


rule de_chords:
    """Chord diagrams linking each condition to its top DE genes (clone-size DE, or single-cell DE with group_by)."""
    input:
        results=view_results,
        combined=lambda wc: AN.de_combined(AN.de_view(wc.analysis, wc.view)[0], wc.analysis,
                                           AN.de_view(wc.analysis, wc.view)[1]["id"]),
    output:
        figures=directory(viz("de_chords", "{analysis}", "{view}", "figures")),
    params:
        chords=VIZ_CFG["chords"],
        de=AN_CFG["de"],
    log:
        P.log("visualization", "de_chords", "{analysis}__{view}"),
    conda:
        VIZ_ENV.conda
    container:
        VIZ_ENV.container
    script:
        os.path.join(VIZ_SCRIPTS, "de_chords.R")
