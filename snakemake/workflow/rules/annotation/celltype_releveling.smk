# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
new_annotation_outfile_rds = new_annotation_outfile[0]
new_annotation_outfile_tsv = new_annotation_outfile[1]
rule celltype_releveling:
    input:
        script = SCRIPTDIR + '/annotation/celltype_releveling.R',
        annotation_infile = singler_anno,
        annotations_to_add = ANNOTATION_ADD_CELLTYPES
    output:
        new_annotation_outfile_rds = new_annotation_outfile_rds,
        new_annotation_outfile_tsv = new_annotation_outfile_tsv
    log:
        logfile = LOGS + '/celltype_releveling/' + 'celltype_releveling.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "(Rscript \
        {input.script} \
        --annotation_infile {input.annotation_infile} \
        --annotations_to_add {input.annotations_to_add} \
        --new_annotation_outfile {output.new_annotation_outfile_rds}) \
        > {log.logfile} 2>&1"

