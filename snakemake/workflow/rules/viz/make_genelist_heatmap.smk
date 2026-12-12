# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule make_ctyokine_heatmap:
    input:
        script = 'snakemake/workflow/scripts/make_ctyokine_heatmap.R',
        seurat_infile = annotated_seurat
    params:
        proj_name = PROJECT_NAME
    output:
        umap_1 = monaco_labs_umap
    log:
        logfile = paths['logs'] + 'make_ctyokine_heatmap/' + PROJECT_NAME + '_make_ctyokine_heatmap.log'
    resources:  
        tmpdir = 'tmp/'
    shell:
        "( \
        Rscript \
        {input.script} \
        {input.seurat_infile} \
        {params.proj_name} \
        {output.umap_1}) \
        > {log.logfile} 2>&1"