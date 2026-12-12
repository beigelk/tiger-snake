# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule prepare_tcr:
    input:
        script = SCRIPTDIR + '/annotation/add_tcr.R',
        seurat_infile = annotated_seurat
    params:
        tcr_dir = ANNOTATION_TCR_ANNO_DATA_DIR,
        sample_id = ANNOTATION_SAMPLE_ID
    log:
        logfile = LOGS + '/add_tcr/add_tcr.log'
    output:
        seurat_outfile = seurat_complete,
        combined_tcr_outfile = combined_tcr
    shell:
        "(Rscript \
        {input.script} \
        --seurat_infile {input.seurat_infile} \
        --tcr_dir {params.tcr_dir} \
        --sample_id {params.sample_id} \
        --seurat_outfile {output.seurat_outfile} \
        --combined_tcr_outfile {output.combined_tcr_outfile} \
        ) > {log.logfile} 2>&1"
