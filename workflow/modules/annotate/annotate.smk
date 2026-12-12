# ==============================================================================
# MODULE: annotate
# SingleR labels and their coarser levels, sample-level columns derived from
# the sample table, scRepertoire clonotypes, and one annotated object with all
# of them that every later module starts from.
# ==============================================================================

ANN_SCRIPTS = os.path.join(MODULES_DIR, "annotate", "scripts")
ANN_CFG = config["annotate"]
ANN_ENV = r_env("annotate")


def ann(rule_name, *parts):
    """Path under results/annotate/{rule_name}/."""
    return P.result("annotate", rule_name, *parts)


def spec_input(key):
    """The mapping spec file of annotate.<key> as an input (nothing when it is inline or unset)."""
    v = ANN_CFG.get(key)
    return [v] if isinstance(v, str) else []


rule singler:
    """Label every cell with SingleR against annotate.singler.reference (celldex MonacoImmuneData by default)."""
    input:
        seurat_obj=CTX.integrated_object,
    output:
        labels=ann("singler", "objects", "singler_labels.qs2"),
        table=ann("singler", "tables", "singler_labels.tsv"),
    params:
        reference=ANN_CFG["singler"]["reference"],
        label_column=ANN_CFG["singler"]["label_column"],
    log:
        P.log("annotate", "singler"),
    benchmark:
        P.benchmark("annotate", "singler")
    conda:
        ANN_ENV.conda
    container:
        ANN_ENV.container
    script:
        os.path.join(ANN_SCRIPTS, "singler.R")


rule relevel_celltypes:
    """Map each SingleR label to the coarser levels in annotate.celltype_levels (celltype_level_1, ...), in order."""
    input:
        labels=rules.singler.output.table,
        spec=spec_input("celltype_levels"),
    output:
        table=ann("relevel_celltypes", "tables", "celltype_levels.tsv"),
        rds=ann("relevel_celltypes", "objects", "celltype_levels.rds"),
    params:
        spec=ANN_CFG["celltype_levels"],
    log:
        P.log("annotate", "relevel_celltypes"),
    conda:
        ANN_ENV.conda
    container:
        ANN_ENV.container
    script:
        os.path.join(ANN_SCRIPTS, "relevel_celltypes.R")


rule derive_metadata:
    """Make new sample-level columns (e.g. Group from Full_Condition) from annotate.metadata_to_add."""
    input:
        sample_table=CTX.sample_table,
        spec=spec_input("metadata_to_add"),
    output:
        table=ann("derive_metadata", "tables", "derived_metadata.tsv"),
        rds=ann("derive_metadata", "objects", "derived_metadata.rds"),
    params:
        spec=ANN_CFG["metadata_to_add"],
    log:
        P.log("annotate", "derive_metadata"),
    conda:
        ANN_ENV.conda
    container:
        ANN_ENV.container
    script:
        os.path.join(ANN_SCRIPTS, "derive_metadata.R")


rule tcr_clones:
    """Combine every sample's TCR contigs with scRepertoire combineTCR (samples named by Sample_ID)."""
    input:
        contigs=[SAMPLES[d][s]["tcr"] for d, s in CTX.tcr_samples()],
    output:
        combined=ann("tcr_clones", "objects", "combined_tcr.qs2"),
        summary=ann("tcr_clones", "tables", "tcr_summary.tsv"),
    params:
        samples=[s for d, s in CTX.tcr_samples()],
        remove_na=ANN_CFG["tcr"]["remove_na"],
        remove_multi=ANN_CFG["tcr"]["remove_multi"],
        filter_multi=ANN_CFG["tcr"]["filter_multi"],
    log:
        P.log("annotate", "tcr_clones"),
    benchmark:
        P.benchmark("annotate", "tcr_clones")
    conda:
        ANN_ENV.conda
    container:
        ANN_ENV.container
    script:
        os.path.join(ANN_SCRIPTS, "tcr_clones.R")


rule annotate_object:
    """Add the SingleR labels, cell-type levels, derived metadata and clonotypes (combineExpression, Clone_size) to the integrated object."""
    input:
        seurat_obj=CTX.integrated_object,
        labels=rules.singler.output.labels,
        celltype_levels=rules.relevel_celltypes.output.rds,
        derived=rules.derive_metadata.output.rds,
        tcr=[rules.tcr_clones.output.combined] if CTX.tcr_samples() else [],
    output:
        seurat_obj=CTX.annotated_object,
        cell_metadata=ann("annotate_object", "tables", "cell_metadata.tsv"),
        sample_metadata=ann("annotate_object", "tables", "sample_metadata.tsv"),
        figures=directory(ann("annotate_object", "figures")),
    params:
        label_prefix=ANN_CFG["singler"]["label_prefix"],
        sample_column="Sample_ID",
        tcr=ANN_CFG["tcr"],
        umap_columns=ANN_CFG["umap_columns"] or [f"{ANN_CFG['singler']['label_prefix']}_labels"],
        figure_prefix=PROJECT,
    log:
        P.log("annotate", "annotate_object"),
    benchmark:
        P.benchmark("annotate", "annotate_object")
    conda:
        ANN_ENV.conda
    container:
        ANN_ENV.container
    script:
        os.path.join(ANN_SCRIPTS, "annotate_object.R")
