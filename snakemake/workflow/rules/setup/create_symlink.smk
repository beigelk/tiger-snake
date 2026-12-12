# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule create_symlink:
    input:
        metadata = METADATA_FILE,
        sample = lambda wildcards: f"{config['data']['gene_expression']}{get_original_sample(wildcards.s)}"
    output:
        RES_IDX['setup/create_symlink']['dir'] + '{s}_filtered_feature_bc_matrix.h5'
    shell:
        """
        ln -s {input.sample} {output}
        """
