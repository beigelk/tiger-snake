# ==============================================================================
# MODULE: analysis
# One object per analysis (analyses.<name>.<type>), then the DE, gene-set,
# composition, coupling and trajectory jobs listed in its config. Every job
# is one unit of tiger_snake.analyses: {analysis} is <name>_<type>
# (MAIN_ANALYSIS_ALL) and {unit} names the columns it uses.
# ==============================================================================

AN_SCRIPTS = os.path.join(MODULES_DIR, "analysis", "scripts")
AN_CFG = config["analysis"]
AN_ENV = r_env("analysis")
AN = CTX.analyses
# msigdbr's gene-set cache (filled by envs/create_module_envs.sh); absolute,
# so every job and every reproduce/ script finds the same folder
MSIGDBR_CACHE = AN_CFG["fgsea"].get("msigdbr_cache")
if MSIGDBR_CACHE and not os.path.isabs(MSIGDBR_CACHE):
    MSIGDBR_CACHE = os.path.join(REPO_DIR, MSIGDBR_CACHE)


def an(rule_name, *parts):
    """Path under results/analysis/{rule_name}/."""
    return P.result("analysis", rule_name, *parts)


def an_object(wc):
    """The subset object of the {analysis} wildcard."""
    return AN.object_path(wc.analysis)


def an_unit(kind):
    """Params function: the {unit} of a kind in the {analysis}."""
    return lambda wc: AN.unit(kind, wc.analysis, wc.unit)


def de_input(kind):
    """Input function: the combined DE table a fgsea/enrichment unit reads."""
    def f(wc):
        u = AN.unit(kind, wc.analysis, wc.unit)
        return AN.de_combined(u["de_kind"], wc.analysis, u["de_id"])
    return f


if AN.ids():
    wildcard_constraints:
        analysis="|".join(re.escape(a) for a in sorted(AN.ids(), key=len, reverse=True)),
        unit="[^/]+",


rule subset_object:
    """Make an analysis object: the annotated object (ALL) or the analysis' ALL object (TCR, ...), subset by its subset_info rules."""
    input:
        seurat_obj=lambda wc: AN.source_object(wc.analysis, CTX.annotated_object),
    output:
        seurat_obj=an("subset_object", "{analysis}", "objects", "{analysis}__Seurat.qs2"),
        cell_counts=an("subset_object", "{analysis}", "tables", "{analysis}__subset_cell_counts.tsv"),
    params:
        subset_info=lambda wc: AN.objects[wc.analysis]["subset_info"],
    log:
        P.log("analysis", "subset_object", "{analysis}"),
    benchmark:
        P.benchmark("analysis", "subset_object", "{analysis}")
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "subset_object.R")


rule de_sc:
    """Single-cell DE (FindMarkers) between every pair of levels of a column, per cell type (diff_exp_info)."""
    input:
        seurat_obj=an_object,
    output:
        results=directory(an("de_sc", "{analysis}", "{unit}", "results")),
        combined=an("de_sc", "{analysis}", "{unit}", "tables", "de_results_combined.tsv"),
    params:
        unit=an_unit("sc"),
        de=AN_CFG["de"],
    log:
        P.log("analysis", "de_sc", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("analysis", "de_sc", "{analysis}__{unit}")
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "de_sc.R")


rule de_pseudobulk:
    """Pseudobulk DE (edgeR QL or DESeq2) with sample covariates, per cell type (pseudobulk_info)."""
    input:
        seurat_obj=an_object,
    output:
        results=directory(an("de_pseudobulk", "{analysis}", "{unit}", "results")),
        combined=an("de_pseudobulk", "{analysis}", "{unit}", "tables", "de_results_combined.tsv"),
    params:
        unit=an_unit("pseudobulk"),
        de=AN_CFG["de"],
    log:
        P.log("analysis", "de_pseudobulk", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("analysis", "de_pseudobulk", "{analysis}__{unit}")
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "de_pseudobulk.R")


rule de_clone_size:
    """Paired pseudobulk DE between clone-size groups within each condition and cell type (clone_size_info)."""
    input:
        seurat_obj=an_object,
    output:
        results=directory(an("de_clone_size", "{analysis}", "{unit}", "results")),
        combined=an("de_clone_size", "{analysis}", "{unit}", "tables", "de_results_combined.tsv"),
    params:
        unit=an_unit("clone_size"),
        de=AN_CFG["de"],
    log:
        P.log("analysis", "de_clone_size", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("analysis", "de_clone_size", "{analysis}__{unit}")
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "de_clone_size.R")


rule fgsea:
    """fgsea of every comparison and cell type of a DE result against one gene-set collection (fgsea_info)."""
    input:
        de=de_input("fgsea"),
    output:
        results=directory(an("fgsea", "{analysis}", "{unit}", "results")),
        combined=an("fgsea", "{analysis}", "{unit}", "tables", "fgsea_results_combined.tsv"),
    params:
        unit=an_unit("fgsea"),
        collection=lambda wc: {
            "name": AN.unit("fgsea", wc.analysis, wc.unit)["collection"],
            "spec": AN_CFG["fgsea"]["collections"][AN.unit("fgsea", wc.analysis, wc.unit)["collection"]],
        },
        fgsea=AN_CFG["fgsea"],
        msigdbr_cache=MSIGDBR_CACHE,
    log:
        P.log("analysis", "fgsea", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("analysis", "fgsea", "{analysis}__{unit}")
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "fgsea.R")


rule enrichment_ora:
    """clusterProfiler GO over-representation of the up and down genes of a DE result (enrichment_info)."""
    input:
        de=de_input("enrichment"),
    output:
        results=directory(an("enrichment_ora", "{analysis}", "{unit}", "results")),
        done=an("enrichment_ora", "{analysis}", "{unit}", "tables", "ora_tables.tsv"),
    params:
        method="ora",
        unit=an_unit("enrichment"),
        enrichment=AN_CFG["enrichment"],
        de=AN_CFG["de"],
    log:
        P.log("analysis", "enrichment_ora", "{analysis}__{unit}"),
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "enrichment.R")


rule enrichment_gsea:
    """clusterProfiler GO GSEA of a DE result, ranked by log2FC (enrichment_info)."""
    input:
        de=de_input("enrichment"),
    output:
        results=directory(an("enrichment_gsea", "{analysis}", "{unit}", "results")),
        done=an("enrichment_gsea", "{analysis}", "{unit}", "tables", "gsea_tables.tsv"),
    params:
        method="gsea",
        unit=an_unit("enrichment"),
        enrichment=AN_CFG["enrichment"],
        de=AN_CFG["de"],
    log:
        P.log("analysis", "enrichment_gsea", "{analysis}__{unit}"),
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "enrichment.R")


rule composition_sccomp:
    """PERMANOVA and sccomp contrasts of cell-type composition between groups (composition_info)."""
    input:
        seurat_obj=an_object,
    output:
        results=directory(an("composition_sccomp", "{analysis}", "{unit}", "results")),
        table=an("composition_sccomp", "{analysis}", "{unit}", "tables", "sccomp_results.tsv"),
    threads: AN_CFG["composition"]["sccomp_cores"]
    resources:
        cpus_per_task=AN_CFG["composition"]["sccomp_cores"],
    params:
        method="sccomp",
        unit=an_unit("composition"),
        composition=AN_CFG["composition"],
    log:
        P.log("analysis", "composition_sccomp", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("analysis", "composition_sccomp", "{analysis}__{unit}")
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "composition.R")


rule composition_propeller:
    """speckle propeller test of cell-type proportions between groups (composition_info)."""
    input:
        seurat_obj=an_object,
    output:
        results=directory(an("composition_propeller", "{analysis}", "{unit}", "results")),
        table=an("composition_propeller", "{analysis}", "{unit}", "tables", "propeller_results.tsv"),
    params:
        method="propeller",
        unit=an_unit("composition"),
        composition=AN_CFG["composition"],
    log:
        P.log("analysis", "composition_propeller", "{analysis}__{unit}"),
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "composition.R")


rule celltype_coupling:
    """Per-sample coupling of two cell populations, compared between two groups (coupling_info)."""
    input:
        seurat_obj=an_object,
    output:
        results=directory(an("celltype_coupling", "{analysis}", "{unit}", "results")),
        slopes=an("celltype_coupling", "{analysis}", "{unit}", "tables", "slopes.tsv"),
    params:
        unit=an_unit("coupling"),
        coupling=AN_CFG["coupling"],
    log:
        P.log("analysis", "celltype_coupling", "{analysis}__{unit}"),
    conda:
        AN_ENV.conda
    container:
        AN_ENV.container
    script:
        os.path.join(AN_SCRIPTS, "celltype_coupling.R")


rule trajectory:
    """Monocle3 trajectory and pseudotime on the analysis UMAP (trajectory_info; off unless listed)."""
    input:
        seurat_obj=an_object,
    output:
        cds=an("trajectory", "{analysis}", "{unit}", "objects", "monocle3_cds.qs2"),
        pseudotime=an("trajectory", "{analysis}", "{unit}", "tables", "pseudotime.tsv"),
        figures=directory(an("trajectory", "{analysis}", "{unit}", "figures")),
    params:
        unit=an_unit("trajectory"),
        figure_prefix=PROJECT,
    log:
        P.log("analysis", "trajectory", "{analysis}__{unit}"),
    benchmark:
        P.benchmark("analysis", "trajectory", "{analysis}__{unit}")
    conda:
        r_env("analysis", variant="trajectory", required=False).conda
    container:
        r_env("analysis", variant="trajectory", required=False).container
    script:
        os.path.join(AN_SCRIPTS, "trajectory.R")
