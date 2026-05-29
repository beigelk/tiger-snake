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
        script = SCRIPTDIR + '/03_annotation/run_singler.R',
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
rule get_new_metadata:
    input:
        script = SCRIPTDIR + '/03_annotation/get_new_metadata.R',
        metadata_infile = project_metadata_file,
        metadata_to_add = METADATA_ADDITIONAL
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
        script = SCRIPTDIR + '/03_annotation/celltype_releveling.R',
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
        script = SCRIPTDIR + '/03_annotation/annotate_seurat.R',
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


# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule add_tcr:
    input:
        script = SCRIPTDIR + '/03_annotation/add_tcr.R',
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
