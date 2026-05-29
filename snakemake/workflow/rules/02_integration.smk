rule merge_seurat_objs:
    input:
        script = SCRIPTDIR + '/02_integration/merge_seurat_objs.R',
        seurat_infile_list = filter_and_process_outfiles
    output:
        seurat_outfile = merged_seurat_object
    log:
        logfile = LOGS + '/merge_seurat_objs/' + 'merge_seurat_objs.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "(Rscript \
        {input.script} \
        {input.seurat_infile_list} \
        {output.seurat_outfile} \
        ) > {log.logfile} 2>&1"

rule harmonize_seurat:
    input:
        script = SCRIPTDIR + '/02_integration/harmonize_seurat.R',
        seurat_infile = merged_seurat_object
    output:
        seurat_outfile = harmonized_seurat,
        umap_sample_png = RES_INTEGRATION_HARMONIZE_SEURAT + '/figures/' + PROJECT + '__UMAP_Sample.png',
        umap_sample_pdf = RES_INTEGRATION_HARMONIZE_SEURAT + '/figures/' + PROJECT + '__UMAP_Sample.pdf',
        umap_group_png = RES_INTEGRATION_HARMONIZE_SEURAT + '/figures/' + PROJECT + '__UMAP_Group.png',
        umap_group_pdf = RES_INTEGRATION_HARMONIZE_SEURAT + '/figures/' + PROJECT + '__UMAP_Group.pdf'
    params:
        figure_outfile_base = RES_INTEGRATION_HARMONIZE_SEURAT + '/figures/' + PROJECT + '__UMAP'
    log:
        logfile = LOGS + '/harmonize_seurat/' + 'harmonize_seurat.log'
    resources:
        tmpdir = 'tmp/'
    shell:
        "(Rscript \
        {input.script} \
        --seurat_infile {input.seurat_infile} \
        --figure_outfile_base {params.figure_outfile_base} \
        --seurat_outfile {output.seurat_outfile}) \
        > {log.logfile} 2>&1"
