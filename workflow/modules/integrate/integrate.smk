# ==============================================================================
# MODULE: integrate
# Merge every sample's processed Seurat object, then Harmony integration,
# clusters and UMAPs.
# ==============================================================================

INT_SCRIPTS = os.path.join(MODULES_DIR, "integrate", "scripts")
INT_CFG = config["integrate"]
INT_ENV = r_env("integrate")


rule merge_seurat:
    """Merge every sample's processed Seurat object; cell names become {Sample_ID}_{barcode}."""
    input:
        seurat_objs=[P.result("preprocess", "filter_and_process", d, "objects", f"{s}_Seurat_processed.qs2") for d, s in USABLE],
    output:
        seurat_obj=CTX.merged_object,
    resources:
        merge_jobs=1,
    log:
        P.log("integrate", "merge_seurat"),
    benchmark:
        P.benchmark("integrate", "merge_seurat")
    conda:
        INT_ENV.conda
    container:
        INT_ENV.container
    script:
        os.path.join(INT_SCRIPTS, "merge_seurat.R")


rule harmonize_seurat:
    """Normalise, PCA, Harmony by integrate.batch_column, then clusters and UMAPs on the Harmony dimensions."""
    input:
        seurat_obj=rules.merge_seurat.output.seurat_obj,
    output:
        seurat_obj=CTX.integrated_object,
        umaps=[
            P.result("integrate", "harmonize_seurat", "figures", f"{PROJECT}__UMAP_{g}.{ext}")
            for g in INT_CFG["umap_groups"]
            for ext in ("pdf", "png")
        ],
    params:
        batch_column=INT_CFG["batch_column"],
        dims=INT_CFG["dims"],
        resolution=INT_CFG["resolution"],
        umap_groups=INT_CFG["umap_groups"],
        figure_base=P.result("integrate", "harmonize_seurat", "figures", f"{PROJECT}__UMAP"),
    resources:
        merge_jobs=1,
    log:
        P.log("integrate", "harmonize_seurat"),
    benchmark:
        P.benchmark("integrate", "harmonize_seurat")
    conda:
        INT_ENV.conda
    container:
        INT_ENV.container
    script:
        os.path.join(INT_SCRIPTS, "harmonize_seurat.R")
