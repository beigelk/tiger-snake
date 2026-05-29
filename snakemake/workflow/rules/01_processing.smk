# Define rule to create symlinks for renamed samples

#
rule create_symlink:
    input:
        lambda wildcards: f"{SAMPLE_DIR}{get_original_sample(wildcards.s)}"
    output:
        OUTDIR + '/symlinks/{s}_filtered_feature_bc_matrix.h5'
    shell:
        "ln -s {input} {output}"


rule make_seurat_obj:
    input:
        script = SCRIPTDIR + '/01_processing/make_seurat_obj.R',
        h5_file = lambda wildcards: f"{OUTDIR}/symlinks/{wildcards.s}_filtered_feature_bc_matrix.h5",
        metadata_file = project_metadata_file
    params:
        sample_id = '{s}'
    output:
        seurat_outfile = RES_PROCESSING_MAKE_SEURAT_OBJ + '/objects/{s}_Seurat.qs'
    log:
        logfile = LOGS + '/make_seurat_obj/' + 'make_seurat_obj' + '_{s}.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "(Rscript \
        {input.script} \
        --sample_id {params.sample_id} \
        --h5_file {input.h5_file} \
        --metadata_file {input.metadata_file} \
        --seurat_outfile {output.seurat_outfile}) \
        > {log.logfile} 2>&1"


rule filter_and_process:
    input:
        script = SCRIPTDIR + '/01_processing/filter_and_process.R',
        seurat_infile = lambda wildcards: f"{RES_PROCESSING_MAKE_SEURAT_OBJ}/objects/{wildcards.s}_Seurat.qs"
    output:
        seurat_outfile = RES_PROCESSING_FILTER_AND_PROCESS + "/objects/{s}_Seurat.qs",
        qc_prefilt_pdf = RES_PROCESSING_FILTER_AND_PROCESS + "/figures/{s}_QC_Prefilt_Plots.pdf",
        qc_postfilt_pdf = RES_PROCESSING_FILTER_AND_PROCESS + "/figures/{s}_QC_Postfilt_Plots.pdf",
    log:
        logfile = LOGS + '/filter_and_process/' + 'filter_and_process_{s}.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "(Rscript \
        {input.script} \
        --seurat_infile {input.seurat_infile} \
        --seurat_outfile {output.seurat_outfile} \
        --qc_prefilt_pdf {output.qc_prefilt_pdf} \
        --qc_postfilt_pdf {output.qc_postfilt_pdf}) \
        > {log.logfile} 2>&1"
