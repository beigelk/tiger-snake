# ==============================================================================
# MODULE: setup
# Record what a run used (the config and the sample table with every sample's
# status) and stage each sample's h5 file for make_seurat.
# ==============================================================================

SETUP_CFG = config["setup"]

localrules:
    copy_config,
    samplesheet,
    stage_inputs,


rule copy_config:
    """Copy the run's config (after defaults are filled in) into the output folder."""
    output:
        config=P.config_copy(),
    log:
        P.log("setup", "copy_config"),
    run:
        import yaml

        with open(output.config, "w") as fh:
            yaml.safe_dump(config, fh, sort_keys=False)
        log_message(f"Copied config to {output.config}", level="INFO")


rule samplesheet:
    """Write the sample metadata table (h5 files joined to the metadata sheets) and every sample's status.

    The table is what make_seurat adds to each sample's cells. It is built by
    workflow/lib/tiger_snake/samples.py when the pipeline starts (that is how
    the pipeline knows its samples); this rule saves it. It reruns when the
    config or a metadata sheet changes.
    """
    input:
        metadata=[
            f
            for ds in config["datasets"].values()
            for key in ("main", "rename", "supplementary")
            for f in [((ds.get("metadata") or {}).get(key) or {}).get("file")]
            if f
        ],
    output:
        table=CTX.sample_table,
        status=P.result("setup", "samplesheet", "sample_status.tsv"),
    params:
        datasets=config["datasets"],
    log:
        P.log("setup", "samplesheet"),
    run:
        from tiger_snake.samples import all_samples

        df = all_samples(config)
        df[df["status"] == "run"].drop(columns=["status", "reason"]).to_csv(output.table, sep="\t", index=False)
        cols = ["Dataset", "Sample_ID", "status", "reason", "h5_path", "tcr_path"]
        df[cols].to_csv(output.status, sep="\t", index=False)
        log_message(f"{(df['status'] == 'run').sum()} sample(s) run, {(df['status'] != 'run').sum()} excluded", level="INFO")


rule stage_inputs:
    """Link (or copy, setup.stage: copy) one sample's h5 file into the output folder.

    Replaces copy_and_symlink, which copied each file into ~/temp; copies now
    stay under the output folder (scratch on the cluster).
    """
    input:
        h5=lambda wc: SAMPLES[wc.dataset][wc.sample]["h5"],
    output:
        h5=P.result("setup", "stage_inputs", "{dataset}", "{sample}_filtered_feature_bc_matrix.h5"),
    params:
        mode=SETUP_CFG["stage"],
    log:
        P.log("setup", "stage_inputs", "{dataset}", "{sample}"),
    shell:
        """
        if [ "{params.mode}" = "copy" ]; then
            cp {input.h5:q} {output.h5:q}
        else
            ln -sf "$(realpath {input.h5:q})" {output.h5:q}
        fi
        echo "{params.mode}: {input.h5} -> {output.h5}" > {log:q}
        """
