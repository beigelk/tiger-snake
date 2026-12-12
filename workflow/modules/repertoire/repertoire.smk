# ==============================================================================
# MODULE: repertoire
# TCR repertoire of the annotated object: clone-size plots, the Trex
# embedding, epitope annotation from the Trex database at each edit distance
# ({edit_dist}), epitope tables and figures, and clonal overlap between
# samples within each condition. Every rule works on the cells that have a
# clonotype, after repertoire.cell_filter.
# ==============================================================================

REP_SCRIPTS = os.path.join(MODULES_DIR, "repertoire", "scripts")
REP_CFG = config["repertoire"]
REP_ENV = r_env("repertoire")

wildcard_constraints:
    edit_dist=r"\d+",


def rep(rule_name, *parts):
    """Path under results/repertoire/{rule_name}/."""
    return P.result("repertoire", rule_name, *parts)


def epitope_object(wc):
    """The epitope-annotated object of an {edit_dist}."""
    return rep("epitope_annotate", f"editdist{wc.edit_dist}", "objects", "epitope_seurat.qs2")


rule clone_size_plots:
    """Clone-size bins per condition and per sample (counts and proportions) and clonalHomeostasis per sample (tcr_plots.R)."""
    input:
        seurat_obj=CTX.annotated_object,
    output:
        figures=directory(rep("clone_size_plots", "figures")),
        table=rep("clone_size_plots", "tables", "clone_size_counts.tsv"),
    params:
        cfg=REP_CFG,
        figure_prefix=PROJECT,
    log:
        P.log("repertoire", "clone_size_plots"),
    benchmark:
        P.benchmark("repertoire", "clone_size_plots")
    conda:
        REP_ENV.conda
    container:
        REP_ENV.container
    script:
        os.path.join(REP_SCRIPTS, "clone_size_plots.R")


rule trex_embedding:
    """Trex embedding of the CDR3 sequences (CoNGAfy, runTrex), clusters and UMAP on it, epitope colours (trex_analysis.R)."""
    input:
        seurat_obj=CTX.annotated_object,
    output:
        seurat_obj=rep("trex_embedding", "objects", "trex_seurat.qs2"),
        clusters=rep("trex_embedding", "tables", "trex_clusters.tsv"),
        figures=directory(rep("trex_embedding", "figures")),
    params:
        cfg=REP_CFG,
        figure_prefix=PROJECT,
    threads: 4
    log:
        P.log("repertoire", "trex_embedding"),
    benchmark:
        P.benchmark("repertoire", "trex_embedding")
    conda:
        REP_ENV.conda
    container:
        REP_ENV.container
    script:
        os.path.join(REP_SCRIPTS, "trex_embedding.R")


rule epitope_annotate:
    """Epitope calls from the Trex database (annotateDB on one chain) at one edit distance, cells per species and condition, UMAPs (annotate_epitopes.R)."""
    input:
        seurat_obj=CTX.annotated_object,
    output:
        seurat_obj=rep("epitope_annotate", "editdist{edit_dist}", "objects", "epitope_seurat.qs2"),
        table=rep("epitope_annotate", "editdist{edit_dist}", "tables", "cells_per_species__condition.tsv"),
        figures=directory(rep("epitope_annotate", "editdist{edit_dist}", "figures")),
    params:
        cfg=REP_CFG,
        figure_prefix=lambda wc: f"{PROJECT}__editdist{wc.edit_dist}",
    log:
        P.log("repertoire", "epitope_annotate", "editdist{edit_dist}"),
    benchmark:
        P.benchmark("repertoire", "epitope_annotate", "editdist{edit_dist}")
    conda:
        REP_ENV.conda
    container:
        REP_ENV.container
    script:
        os.path.join(REP_SCRIPTS, "epitope_annotate.R")


rule epitope_tables:
    """Cells per epitope species by condition, by clone size within each condition, and by sample within each condition and clone size (get_epitope_tables.R)."""
    input:
        seurat_obj=epitope_object,
    output:
        tables=directory(rep("epitope_tables", "editdist{edit_dist}", "tables")),
        index=rep("epitope_tables", "editdist{edit_dist}", "epitope_tables.tsv"),
    params:
        cfg=REP_CFG,
        file_prefix=lambda wc: f"{PROJECT}__editdist{wc.edit_dist}",
    log:
        P.log("repertoire", "epitope_tables", "editdist{edit_dist}"),
    conda:
        REP_ENV.conda
    container:
        REP_ENV.container
    script:
        os.path.join(REP_SCRIPTS, "epitope_tables.R")


rule clonotype_overlap:
    """clonalOverlap between the samples of each condition for every clone call and method in repertoire.overlap (get_clonotype_overlap.R)."""
    input:
        seurat_obj=CTX.annotated_object,
    output:
        figures=directory(rep("clonotype_overlap", "figures")),
        tables=directory(rep("clonotype_overlap", "tables")),
        index=rep("clonotype_overlap", "overlap_index.tsv"),
    params:
        cfg=REP_CFG,
        figure_prefix=PROJECT,
        epitopes_only=False,
    log:
        P.log("repertoire", "clonotype_overlap"),
    benchmark:
        P.benchmark("repertoire", "clonotype_overlap")
    conda:
        REP_ENV.conda
    container:
        REP_ENV.container
    script:
        os.path.join(REP_SCRIPTS, "overlap.R")


rule epitope_overlap:
    """clonalOverlap of the epitope-annotated cells per condition, and the number of epitope sequences each pair of samples shares (get_epitope_overlap.R)."""
    input:
        seurat_obj=epitope_object,
    output:
        figures=directory(rep("epitope_overlap", "editdist{edit_dist}", "figures")),
        tables=directory(rep("epitope_overlap", "editdist{edit_dist}", "tables")),
        index=rep("epitope_overlap", "editdist{edit_dist}", "overlap_index.tsv"),
    params:
        cfg=REP_CFG,
        figure_prefix=lambda wc: f"{PROJECT}__editdist{wc.edit_dist}",
        epitopes_only=True,
    log:
        P.log("repertoire", "epitope_overlap", "editdist{edit_dist}"),
    conda:
        REP_ENV.conda
    container:
        REP_ENV.container
    script:
        os.path.join(REP_SCRIPTS, "overlap.R")


rule epitope_figures:
    """Epitope species fractions per condition and clone size (bars) and their PCA (epitope part of more_figures.R)."""
    input:
        seurat_obj=epitope_object,
    output:
        figures=directory(rep("epitope_figures", "editdist{edit_dist}", "figures")),
        table=rep("epitope_figures", "editdist{edit_dist}", "tables", "epitope_fractions.tsv"),
    params:
        cfg=REP_CFG,
        figure_prefix=lambda wc: f"{PROJECT}__editdist{wc.edit_dist}",
    log:
        P.log("repertoire", "epitope_figures", "editdist{edit_dist}"),
    conda:
        REP_ENV.conda
    container:
        REP_ENV.container
    script:
        os.path.join(REP_SCRIPTS, "epitope_figures.R")
