# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
new_metadata_infile = new_metadata_outfile[0]
new_annotation_infile = new_annotation_outfile[0]
new_project_metadata_outfile_rds = new_project_metadata_outfile[0]
new_project_metadata_outfile_tsv = new_project_metadata_outfile[1]
rule annotate_seurat:
    input:
        script = SCRIPTDIR + '/annotation/annotate_seurat.R',
        seurat_infile = harmonized_seurat,
        annotation_infile = singler_anno,
        new_metadata_infile = new_metadata_infile,
        new_annotation_infile = new_annotation_infile
    params:
        figure_outfile_base = RES_ANNOTATION_ANNOTATE_SEURAT + '/figures/' + PROJECT + '__UMAP',
        annotation_label_prefix = ANNOTATION_LABEL_PREFIX
    output:
        seurat_outfile = annotated_seurat,
        new_project_metadata_outfile_rds = new_project_metadata_outfile_rds,
        new_project_metadata_outfile_tsv = new_project_metadata_outfile_tsv
    log:
        logfile = LOGS + '/annotate_seurat/' + 'annotate_seurat.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "(Rscript \
        {input.script} \
        --seurat_infile {input.seurat_infile} \
        --annotation_infile {input.annotation_infile} \
        --annotation_label_prefix {params.annotation_label_prefix} \
        --new_metadata_infile {input.new_metadata_infile} \
        --new_annotation_infile {input.new_annotation_infile} \
        --figure_outfile_base {params.figure_outfile_base} \
        --seurat_outfile {output.seurat_outfile} \
        --new_project_metadata_outfile {output.new_project_metadata_outfile_rds}) \
        > {log.logfile} 2>&1"
