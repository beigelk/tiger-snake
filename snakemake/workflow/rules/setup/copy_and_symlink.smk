# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule copy_and_symlink:
    input:
        metadata     = METADATA_FILE,
        sample       = lambda wildcards: f"{config['data']['gene_expression']}{get_original_sample(wildcards.s)}"
    params:
        copy_dir     = TEMP_DIR,
        sample_copy  = os.path.join(TEMP_DIR, '{s}_filtered_feature_bc_matrix.h5')
    output:
        symlink      = RES_IDX['setup/copy_and_symlink']['dir'] + '{s}_filtered_feature_bc_matrix.h5'
    log:
        logfile      = LOG_IDX['setup/copy_and_symlink']['log'] + 'copy_and_symlink_{s}.log'
    resources:
        tmpdir       = os.path.join(HOME, "temp")
    shell:
        """
        mkdir -p {params.copy_dir}
        cp {input.sample} {params.sample_copy}
        ln -s {params.sample_copy} {output.symlink}
        """
