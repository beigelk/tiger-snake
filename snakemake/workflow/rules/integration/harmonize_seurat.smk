# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule harmonize_seurat:
    input:
        script              = RULE_IDX['integration/harmonize_seurat']['r'],
        seurat_infile       = MERGED_SEURAT
    params:
        figure_outfile_base = RES_IDX['integration/harmonize_seurat']['dir'] + 'figures/' + PROJECT + '__UMAP'
    output:
        seurat_outfile      = HARMONIZED_SEURAT,
        umap_sample_png     = RES_IDX['integration/harmonize_seurat']['dir'] + 'figures/' + PROJECT + '__UMAP_Sample.png',
        umap_sample_pdf     = RES_IDX['integration/harmonize_seurat']['dir'] + 'figures/' + PROJECT + '__UMAP_Sample.pdf',
        umap_group_png      = RES_IDX['integration/harmonize_seurat']['dir'] + 'figures/' + PROJECT + '__UMAP_Group.png',
        umap_group_pdf      = RES_IDX['integration/harmonize_seurat']['dir'] + 'figures/' + PROJECT + '__UMAP_Group.pdf'
    log:
        logfile             = LOG_IDX['integration/harmonize_seurat']['log'] + 'harmonize_seurat.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "( \
        Rscript {input.script} \
            --seurat_infile       {input.seurat_infile} \
            --figure_outfile_base {params.figure_outfile_base} \
            --seurat_outfile      {output.seurat_outfile} \
        ) \
        > {log.logfile} 2>&1"
