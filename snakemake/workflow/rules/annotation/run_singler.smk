# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule run_singler:
    input:
        script = SCRIPTDIR + '/annotation/run_singler.R',
        seurat_infile = harmonized_seurat
    output:
        anno_outfile = singler_anno
    log:
        logfile = LOGS + '/run_singler/' + 'run_singler.log'
    resources:  
        tmpdir = 'tmp/'
    shell:
        "( \
        Rscript \
        {input.script} \
        --seurat_infile {input.seurat_infile} \
        --anno_outfile {output.anno_outfile}) \
        > {log.logfile} 2>&1"
