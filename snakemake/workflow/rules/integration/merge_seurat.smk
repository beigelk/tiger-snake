# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule merge_seurat:
    input:
        script             = RULE_IDX['integration/merge_seurat']['r'],
        seurat_infile_list = FILTER_AND_PROCESS_OUTFILES
    params:
        seurat_infile_dir  = RES_IDX['preprocessing/filter_and_process']['dir'] + "objects/"
    output:
        seurat_outfile     = MERGED_SEURAT
    log:
        logfile            = LOG_IDX['integration/merge_seurat']['log'] + 'merge_seurat.log'
    resources:
        tmpdir             = 'tmp/'
    shell:
        "( \
        Rscript {input.script} \
            --seurat_infile_dir {params.seurat_infile_dir} \
            --seurat_outfile    {output.seurat_outfile} \
        ) \
        > {log.logfile} 2>&1"

