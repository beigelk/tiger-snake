# ==============================================================================
# MODULE: custom
# Your own R scripts, run on the annotated object (or an analysis object)
# with the pipeline's logging, paths and software. One job per entry of
# custom.scripts ({custom}). For one-off figures and tables that are not
# worth a rule, such as the manuscript extras.
# ==============================================================================

CUSTOM_SCRIPTS = os.path.join(MODULES_DIR, "custom", "scripts")
CUSTOM_CFG = config["custom"]
CUSTOM_ENV = r_env(CUSTOM_CFG["env_module"])
CUSTOM = {e["name"]: e for e in CUSTOM_CFG["scripts"]}

wildcard_constraints:
    custom="|".join(re.escape(n) for n in CUSTOM) or "NO_CUSTOM_SCRIPTS",


def custom_object(wc):
    """The object a custom script reads: an analysis object, or the annotated object."""
    a = CUSTOM[wc.custom].get("analysis")
    return CTX.analyses.object_path(a) if a else CTX.annotated_object


rule custom_script:
    """Run one custom.scripts entry: the script gets `seu`, `out_dir`, `params` and the core helpers."""
    input:
        seurat_obj=custom_object,
        script=lambda wc: CUSTOM[wc.custom]["script"],
    output:
        out_dir=directory(P.result("custom", "{custom}", "output")),
        done=P.result("custom", "{custom}", "done.tsv"),
    params:
        entry=lambda wc: CUSTOM[wc.custom],
    log:
        P.log("custom", "custom_script", "{custom}"),
    benchmark:
        P.benchmark("custom", "custom_script", "{custom}")
    conda:
        CUSTOM_ENV.conda
    container:
        CUSTOM_ENV.container
    script:
        os.path.join(CUSTOM_SCRIPTS, "run_custom.R")
