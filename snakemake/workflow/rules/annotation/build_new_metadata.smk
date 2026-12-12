# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
new_metadata_outfile_rds = new_metadata_outfile[0]
new_metadata_outfile_tsv = new_metadata_outfile[1]
rule build_new_metadata:
    input:
        script = RULE_IDX['annotation/build_new_metadata']['r'],
        metadata_infile = METADATA_FILE,
        metadata_to_add = 
    output:
        new_metadata_outfile_rds = new_metadata_outfile_rds,
        new_metadata_outfile_tsv = new_metadata_outfile_tsv
    log:
        logfile = LOGS + '/get_new_metadata/' + 'get_new_metadata.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "(Rscript \
        {input.script} \
        --metadata_infile {input.metadata_infile} \
        --metadata_to_add {input.metadata_to_add} \
        --new_metadata_outfile {output.new_metadata_outfile_rds}) \
        > {log.logfile} 2>&1"