# ==============================================================================
# MODULE: preprocess
# Per sample: a Seurat object from the h5 file with the sample's metadata, then
# QC plots, cell filtering and clustering. Then one QC table across samples.
# ==============================================================================

PRE_SCRIPTS = os.path.join(MODULES_DIR, "preprocess", "scripts")
PRE_CFG = config["preprocess"]
PRE_ENV = r_env("preprocess")


def pre(rule_name, *parts):
    """Path under results/preprocess/{rule_name}/{dataset}/."""
    return P.result("preprocess", rule_name, "{dataset}", *parts)


rule make_seurat:
    """Build one sample's Seurat object from its h5 file, with its row of the sample table on every cell."""
    input:
        h5=lambda wc: CTX.h5(wc.dataset, wc.sample),
        sample_table=CTX.sample_table,
    output:
        seurat_obj=pre("make_seurat", "objects", "{sample}_Seurat.qs2"),
    params:
        sample_id="{sample}",
    resources:
        seurat_jobs=1,
    log:
        P.log("preprocess", "make_seurat", "{dataset}", "{sample}"),
    benchmark:
        P.benchmark("preprocess", "make_seurat", "{dataset}", "{sample}")
    conda:
        PRE_ENV.conda
    container:
        PRE_ENV.container
    script:
        os.path.join(PRE_SCRIPTS, "make_seurat.R")


rule filter_and_process:
    """QC plots before and after filtering, filter cells (preprocess.filter), then normalise, cluster and run UMAP."""
    input:
        seurat_obj=rules.make_seurat.output.seurat_obj,
    output:
        seurat_obj=pre("filter_and_process", "objects", "{sample}_Seurat_processed.qs2"),
        qc_prefilt_pdf=pre("filter_and_process", "figures", "{sample}_QC_Prefilt_Plots.pdf"),
        qc_postfilt_pdf=pre("filter_and_process", "figures", "{sample}_QC_Postfilt_Plots.pdf"),
        cell_counts=pre("filter_and_process", "tables", "{sample}_cell_counts.tsv"),
    params:
        filters=PRE_CFG["filter"],
        mt_pattern=PRE_CFG["mt_pattern"],
        resolution=PRE_CFG["cluster_resolution"],
    resources:
        seurat_jobs=1,
    log:
        P.log("preprocess", "filter_and_process", "{dataset}", "{sample}"),
    benchmark:
        P.benchmark("preprocess", "filter_and_process", "{dataset}", "{sample}")
    conda:
        PRE_ENV.conda
    container:
        PRE_ENV.container
    script:
        os.path.join(PRE_SCRIPTS, "filter_and_process.R")


localrules:
    qc_summary,


rule qc_summary:
    """Join every sample's cell counts before and after filtering into one table."""
    input:
        counts=[P.result("preprocess", "filter_and_process", d, "tables", f"{s}_cell_counts.tsv") for d, s in USABLE],
    output:
        tsv=P.result("preprocess", "preprocess_summary.tsv"),
    log:
        P.log("preprocess", "qc_summary"),
    run:
        import pandas as pd

        rows = []
        for (d, s), f in zip(USABLE, input.counts):
            t = pd.read_csv(f, sep="\t")
            t.insert(0, "dataset", d)
            rows.append(t)
        df = pd.concat(rows, ignore_index=True)
        df["Removed"] = df["Before_filtering"] - df["After_filtering"]
        df["Kept_pct"] = (100 * df["After_filtering"] / df["Before_filtering"]).round(1)
        df.to_csv(output.tsv, sep="\t", index=False)
