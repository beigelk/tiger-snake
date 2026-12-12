# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule make_seurat:
    input:
        script         = RULE_IDX['preprocessing/make_seurat']['r'],
        h5_file        = lambda wildcards:
                            f"{RES_IDX['setup/copy_and_symlink']['dir']}{wildcards.s}_filtered_feature_bc_matrix.h5",
        metadata_file  = METADATA_FILE
    params:
        sample_id      = '{s}'
    output:
        seurat_outfile = RES_IDX['preprocessing/make_seurat']['dir'] + "objects/{s}_Seurat.qs2"
    log:
        logfile        = LOG_IDX['preprocessing/make_seurat']['log'] + 'make_seurat_{s}.log'
    resources:
        tmpdir         = 'tmp/'
    shell:
        "( \
        Rscript {input.script} \
            --sample_id {params.sample_id} \
            --h5_file {input.h5_file} \
            --metadata_file {input.metadata_file} \
            --seurat_outfile {output.seurat_outfile} \
        ) \
        > {log.logfile} 2>&1"

