# ==============================================================================
# MODULE: report
# One report of the run as HTML, Word and a plain Word file that pastes
# cleanly into Notion (snake_core.report): samples, preprocessing, the
# integrated and annotated object, the TCR repertoire and epitopes, and per
# analysis the DE, gene-set and composition results. Each section is there
# when its module is in `modules`. Full tables stay in results/.
# ==============================================================================

REPORT_SCRIPTS = os.path.join(MODULES_DIR, "report", "scripts")
REPORT_ENV = module_env("report", config, MODULES_DIR)
REPORT_CFG = config["report"]
REPORT_FILES = {"html": "report.html", "docx": "report.docx", "notion": "report_notion.docx"}


def report_plan():
    """Files each report section reads, for the modules that run."""
    plan = {"annotate": {}, "repertoire": {}, "analyses": []}
    if "integrate" in MODULES:
        plan["integrate_umaps"] = [
            P.result("integrate", "harmonize_seurat", "figures", f"{PROJECT}__UMAP_{g}.png")
            for g in config["integrate"]["umap_groups"]
        ]
    if "annotate" in MODULES:
        a = lambda *p: P.result("annotate", *p)
        plan["annotate"] = {
            "figures": a("annotate_object", "figures"),
            "sample_metadata": a("annotate_object", "tables", "sample_metadata.tsv"),
            "celltype_levels": a("relevel_celltypes", "tables", "celltype_levels.tsv"),
            "tcr_summary": a("tcr_clones", "tables", "tcr_summary.tsv") if CTX.tcr_samples() else None,
        }
    if "repertoire" in MODULES and CTX.tcr_samples():
        r = lambda *p: P.result("repertoire", *p)
        rc = config["repertoire"]
        plan["repertoire"] = {
            "clone_size_figures": r("clone_size_plots", "figures"),
            "clone_size_table": r("clone_size_plots", "tables", "clone_size_counts.tsv"),
            "overlap_index": r("clonotype_overlap", "overlap_index.tsv"),
            "overlap_figures": r("clonotype_overlap", "figures"),
            "trex_figures": r("trex_embedding", "figures") if rc["trex"]["enabled"] else None,
            "epitope": [
                {"edit_dist": ed,
                 "table": r("epitope_annotate", f"editdist{ed}", "tables", "cells_per_species__condition.tsv"),
                 "figures": r("epitope_figures", f"editdist{ed}", "figures")}
                for ed in rc["epitope"]["edit_dist"]
            ],
        }
    if "analysis" in MODULES:
        an = CTX.analyses
        res = lambda rule, aid, uid, f: P.result("analysis", rule, aid, uid, "tables", f)
        for aid in an.ids():
            entry = {"id": aid, "de": [], "fgsea": [], "propeller": []}
            for kind, rule in (("sc", "de_sc"), ("pseudobulk", "de_pseudobulk"), ("clone_size", "de_clone_size")):
                for a2, u in an.each(kind):
                    if a2 == aid:
                        entry["de"].append({"kind": kind, "unit": u["id"], "table": res(rule, aid, u["id"], "de_results_combined.tsv")})
            for a2, u in an.each("fgsea"):
                if a2 == aid:
                    entry["fgsea"].append({"unit": u["id"], "table": res("fgsea", aid, u["id"], "fgsea_results_combined.tsv")})
            for a2, u in an.each("composition"):
                if a2 == aid and "propeller" in u["methods"]:
                    entry["propeller"].append({"unit": u["id"], "table": res("composition_propeller", aid, u["id"], "propeller_results.tsv")})
            if "visualization" in MODULES and config["visualization"]["umaps"]:
                entry["umaps"] = P.result("visualization", "umaps", aid, "figures")
            plan["analyses"].append(entry)
    return plan


REPORT_PLAN = report_plan()


def _files(obj):
    """Every path in the plan."""
    if isinstance(obj, dict):
        return [f for v in obj.values() for f in _files(v)]
    if isinstance(obj, list):
        return [f for v in obj for f in _files(v)]
    return [obj] if isinstance(obj, str) and os.sep in obj else []


rule build_report:
    """Write the run's report as Markdown and the formats in report.formats (HTML, DOCX, Notion DOCX)."""
    input:
        status=P.result("setup", "samplesheet", "sample_status.tsv"),
        preprocess_summary=P.result("preprocess", "preprocess_summary.tsv") if "preprocess" in MODULES else [],
        sections=_files(REPORT_PLAN),
    output:
        md=P.report("report.md"),
        formats=[P.report(REPORT_FILES[f]) for f in REPORT_CFG["formats"]],
    params:
        project=config["project"],
        options=REPORT_CFG,
        plan=REPORT_PLAN,
        settings={k: config.get(k) for k in ("preprocess", "integrate", "annotate", "repertoire", "analysis")},
    log:
        P.log("report", "build_report"),
    conda:
        REPORT_ENV.conda
    container:
        REPORT_ENV.container
    script:
        os.path.join(REPORT_SCRIPTS, "build_report.py")


rule rule_reports:
    """Write one methods-style report per rule (HTML, Word, Notion Word) from the R jobs' records, after every other output."""
    input:
        lambda wc: [f for f in output_files if not f.startswith(P.report("rules"))],
    output:
        directory(P.report("rules")),
    params:
        root=os.path.dirname(os.path.normpath(P.report(""))),
        project=f"{config['project']['name']} {config['project'].get('version', '')}".strip(),
        formats=REPORT_CFG["formats"],
        docstrings={r.name: (r.docstring or "") for r in workflow.rules},
        limits=config["export"],
    log:
        P.log("report", "rule_reports"),
    conda:
        REPORT_ENV.conda
    container:
        REPORT_ENV.container
    script:
        os.path.join(REPORT_SCRIPTS, "rule_reports.py")
