



# rule epitope_analysis:
#     input:
#         script = SCRIPTDIR + '/05_tcr/annotate_epitopes.R',
#         seurat_infile = tcr_seurat_obj
#     params:
#         proj_name = PROJECT,
#         tbls_base = RES_TCR_EPITOPE_ANALYSIS + '/tables/' + PROJECT + '__Trex_annotated_epitopes__',
#         figs_base = RES_TCR_EPITOPE_ANALYSIS + '/figures/' + PROJECT + '__Trex_annotated_epitopes__'
#     output:
#         seurat_outfile = epitope_seurat_base + "{edit_dist}.qs"
#     log:
#         logfile = LOGS + '/epitope_analysis/' + 'epitope_analysis_{edit_dist}.log'
#     shell:
#         """
#         (Rscript snakemake/workflow/scripts/annotate_epitopes.R \
#         {input.seurat_infile} \
#         {params.proj_name} \
#         {wildcards.edit_dist} \
#         {params.tbls_base} \
#         {params.figs_base} \
#         {output.seurat_outfile}) \
#         > {log.logfile} 2>&1
#         """

# rule get_epitope_tables:
#     input:
#         seurat_infile = lambda wildcards: f"{RES_ANALYSIS}/epitope_analysis/objects/{PROJECT}__TCR__anno_epitopes_editdist_{wildcards.ed}.qs"
#     params:
#         proj_name = PROJECT,
#         edit_dist = '{ed}',
#         tbls_base = get_epitope_tables_tbls_base,
#         figs_base = get_epitope_tables_figs_base
#     output:
#         touch_complete = RES_TCR_GET_EPITOPE_TABLES + '/tables/' + PROJECT + "__{ed}__touch.txt",
#     log:
#         logfile = LOGS + '/get_epitope_tables/get_epitope_tables_editdist_{ed}.log'
#     shell:
#         """
#         (Rscript snakemake/workflow/scripts/get_epitope_tables.R \
#         {input.seurat_infile} \
#         {params.proj_name} \
#         {params.edit_dist} \
#         {params.tbls_base} \
#         {params.figs_base} \
#         {output.touch_complete}) \
#         > {log.logfile} 2>&1
#         """

# rule get_clonotype_overlap:
#     input:
#         seurat_infile = lambda wildcards: f"{RES_TCR_EPITOPE_ANALYSIS}/objects/{PROJECT}__TCR__anno_epitopes_editdist_{wildcards.ed}.qs"
#     params:
#         proj_name = PROJECT,
#         edit_dist = '{ed}',
#         tbls_base = get_clonotype_overlap_tbls_base,
#         figs_base = get_clonotype_overlap_figs_base
#     output:
#         touch_complete = RES_TCR_GET_CLONOTYPE_OVERLAP + '/tables/' + PROJECT + "__{ed}__touch.txt",
#     log:
#         logfile = LOGS + '/get_clonotype_overlap/' + 'get_clonotype_overlap_editdist_{ed}.log'
#     shell:
#         """
#         (Rscript snakemake/workflow/scripts/get_clonotype_overlap.R \
#         {input.seurat_infile} \
#         {params.proj_name} \
#         {params.edit_dist} \
#         {params.tbls_base} \
#         {params.figs_base} \
#         {output.touch_complete}) \
#         > {log.logfile} 2>&1
#         """

# rule more_epitope_figures:
#     input:
#         seurat_infile = lambda wildcards: f"{RES_ANALYSIS}epitope_analysis/objects/{PROJECT}__TCR__anno_epitopes_editdist_{wildcards.ed}.qs"
#     params:
#         proj_name = PROJECT,
#         edit_dist = '{ed}',
#         tbls_base = XXXX,
#         figs_base = XXXX
#     output:
#         touch_complete = RES_ANALYSIS  + 'more_epitope_figures/tables/' + PROJECT + "__{ed}__touch.txt",
#     log:
#         logfile = LOGS + 'more_epitope_figures/more_epitope_figures_editdist_{ed}.log'
#     shell:
#         """
#         (Rscript snakemake/workflow/scripts/more_epitope_figures.R \
#         {input.seurat_infile} \
#         {params.proj_name} \
#         {params.edit_dist} \
#         {params.tbls_base} \
#         {params.figs_base} \
#         {output.touch_complete}) \
#         > {log.logfile} 2>&1
#         """

# rule get_epitope_overlap:
#     input:
#         seurat_infile = lambda wildcards: f"{RES_ANALYSIS}epitope_analysis/objects/{PROJECT}__TCR__anno_epitopes_editdist_{wildcards.ed}.qs"
#     params:
#         proj_name = PROJECT,
#         edit_dist = '{ed}',
#         tbls_base = get_epitope_overlap_tbls_base,
#         figs_base = get_epitope_overlap_figs_base
#     output:
#         touch_complete = RES_ANALYSIS  + 'get_epitope_overlap/tables/' + PROJECT + "__{ed}__touch.txt",
#     log:
#         logfile = LOGS + 'get_epitope_overlap/get_epitope_overlap_editdist_{ed}.log'
#     shell:
#         """
#         (Rscript snakemake/workflow/scripts/get_epitope_overlap.R \
#         {input.seurat_infile} \
#         {params.proj_name} \
#         {params.edit_dist} \
#         {params.tbls_base} \
#         {params.figs_base} \
#         {output.touch_complete}) \
#         > {log.logfile} 2>&1
#         """
