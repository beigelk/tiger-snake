rule prepare_object:
    input:
        script = SCRIPTDIR + "/04_analysis/prepare_analysis.R",
        seurat_infile = lambda wc: (
            seurat_complete
            if wc.obj_type == "ALL"
            else f"{RES_ANALYSIS}/{wc.analysis_name}_ALL/objects/{PROJECT}__{wc.analysis_name}_ALL__Seurat.qs"
        )
    params:
        subsets_json = lambda wc: json.dumps(
            SEURAT_OBJS[(wc.analysis_name, wc.obj_type)]["subsets"]
        )
    output:
        seurat_outfile = RES_ANALYSIS + "/{analysis_name}_{obj_type}/objects/" + PROJECT + "__{analysis_name}_{obj_type}__Seurat.qs"
    log:
        logfile = LOGS + "/prepare_analysis/prepare_analysis__{analysis_name}_{obj_type}.log"
    shell:
        """
        Rscript {input.script} \
            --seurat_infile {input.seurat_infile} \
            --subsets '{params.subsets_json}' \
            --seurat_outfile {output.seurat_outfile} \
            > {log.logfile} 2>&1
        """


# -----------------------------------------------------------------------------
# Rule: diff_exp
# Purpose: Run differential expression for each pairwise comparison of a metadata
#          column in a Seurat object, across all cell types.
# Input:  - Seurat object (.rds)
#         - metadata column to use for grouping (param)
# Output: - TSV files per cell type and comparison
# Params: - meta_col: name of the metadata column
# Logs:   - stdout/stderr to a log file
# Notes:  - Generates all pairwise comparisons automatically
#          - Can handle any number of cell types or metadata levels
# -----------------------------------------------------------------------------
rule diff_exp:
    input:
        script = SCRIPTDIR + "/04_analysis/diff_exp.R",
        seurat_infile = lambda wc: SEURAT_OBJS[(wc.analysis_name, wc.obj_type)]["seurat_file"]
    params:
        diffexp_json = lambda wc: json.dumps(
            {
                k: v for k, v in next(
                    t["diff_entry"] for t in de_touch_outfiles
                    if t["analysis_name"] == wc.analysis_name
                    and t["obj_type"] == wc.obj_type
                    and t["meta_col"] == wc.meta_col
                    and t["celltype_col"] == wc.celltype_col
                ).items()
                if k not in ["meta_cols", "celltype_cols"]
            } | {
                "meta_col": wc.meta_col,
                "celltype_col": [wc.celltype_col]
            }
        ),
        de_tbl_basename = lambda wc: (
            f"{RES_ANALYSIS}/{wc.analysis_name}_{wc.obj_type}/{wc.meta_col}__{wc.celltype_col}/"
            f"tables/{PROJECT}__{wc.analysis_name}_{wc.obj_type}"
        ),
    output:
        touch_outfile = (
            RES_ANALYSIS + "/{analysis_name}_{obj_type}/{meta_col}__{celltype_col}/"
            f"{PROJECT}__{{analysis_name}}_{{obj_type}}__FindMarkers__{{meta_col}}__{{celltype_col}}__outfile_list.tsv"
        )
    log:
        logfile = LOGS + '/diff_exp/diff_exp__{analysis_name}_{obj_type}__{meta_col}__{celltype_col}.log'
    shell:
        """
        Rscript {input.script} \
            --seurat_infile {input.seurat_infile} \
            --diffexp_info '{params.diffexp_json}' \
            --de_tbl_basename {params.de_tbl_basename} \
            --outfile {output.touch_outfile} \
            > {log.logfile} 2>&1
        """


rule chi_square:
    input:
        script = SCRIPTDIR + "/04_analysis/chi_square.R",
        seurat_infile = lambda wc: SEURAT_OBJS[(wc.analysis_name, wc.obj_type)]["seurat_file"]
    params:
        chi_json = lambda wc: json.dumps(
            DIFF_EXP_INFOS.get((wc.analysis_name, wc.obj_type), {})
        )
    output:
        outfile = (
            RES_ANALYSIS + "/{analysis_name}_{obj_type}/{meta_col}__{celltype_col}/"
            f"{PROJECT}__{{analysis_name}}_{{obj_type}}__ChiSquare__{{meta_col}}__{{celltype_col}}.tsv"
        )
    log:
        logfile = LOGS + '/chi_square/' + 'chi_square__' + '{analysis_name}_{obj_type}__{meta_col}__{celltype_col}' + '.log'
    shell:
        """
        Rscript \
            --seurat_infile {input.seurat_infile} \
            --chi_info '{params.chi_json}' \
            --meta_col {wildcards.meta_col} \
            --celltype_col {wildcards.celltype_col} \
            --outfile {output.outfile} \
            > {log.logfile} 2>&1
        """

rule diff_exp_heatmap:
    """
    Generate a heatmap of the top 10 DE genes per cell type for a given Seurat object.
    """
    input:
        seurat_infile = lambda wc: SEURAT_OBJS[(wc.analysis_name, wc.obj_type)]["seurat_file"],
        diffexp_files = lambda wc: [
            f"{RES_ANALYSIS}/{wc.analysis_name}_{wc.obj_type}/{meta_col}__{celltype_col}/"
            f"{PROJECT}__{wc.analysis_name}_{wc.obj_type}__FindMarkers__{meta_col}__{celltype_col}__outfile_list.tsv"
            for (meta_col, celltype_col) in [
                (de_entry["meta_col"], cc)
                for de_entry in DIFF_EXP_INFOS.get((wc.analysis_name, wc.obj_type), [])
                for cc in (de_entry["celltype_col"] if isinstance(de_entry["celltype_col"], list) else [de_entry["celltype_col"]])
            ]
        ]
    output:
        heatmap_file = RES_ANALYSIS + "/{analysis_name}_{obj_type}/" + "{analysis_name}_{obj_type}__top10_heatmap.pdf"
    log:
        heatmap_log = LOGS + "/diff_exp_heatmap/" + "{analysis_name}_{obj_type}__heatmap.log"
    script:
        "snakemake/workflow/scripts/04_analysis/diff_exp_heatmap.R"

rule epitope_analysis:
    input:
        seurat_infile = tcr_seurat
    params:
        proj_name = PROJECT,
        tbls_base = epitope_tbls_base,
        figs_base = epitope_figs_base
    output:
        seurat_outfile = epitope_seurat_base + "{edit_dist}.qs"
    log:
        logfile = paths['logs'] + 'epitope_analysis/epitope_analysis_{edit_dist}.log'
    shell:
        """
        (Rscript snakemake/workflow/scripts/annotate_epitopes.R \
        {input.seurat_infile} \
        {params.proj_name} \
        {wildcards.edit_dist} \
        {params.tbls_base} \
        {params.figs_base} \
        {output.seurat_outfile}) \
        > {log.logfile} 2>&1
        """

rule get_epitope_tables:
    input:
        seurat_infile = lambda wildcards: f"{paths['results_analysis']}epitope_analysis/objects/{PROJECT}__TCR__anno_epitopes_editdist_{wildcards.ed}.qs"
    params:
        proj_name = PROJECT,
        edit_dist = '{ed}',
        tbls_base = get_epitope_tbls_base,
        figs_base = get_epitope_figs_base
    output:
        touch_complete = paths['results_analysis']  + 'get_epitope_tables/tables/' + PROJECT + "__{ed}__touch.txt",
    log:
        logfile = paths['logs'] + 'get_epitope_tables/get_epitope_tables_editdist_{ed}.log'
    shell:
        """
        (Rscript snakemake/workflow/scripts/get_epitope_tables.R \
        {input.seurat_infile} \
        {params.proj_name} \
        {params.edit_dist} \
        {params.tbls_base} \
        {params.figs_base} \
        {output.touch_complete}) \
        > {log.logfile} 2>&1
        """

rule get_clonotype_overlap:
    input:
        seurat_infile = lambda wildcards: f"{paths['results_analysis']}epitope_analysis/objects/{PROJECT}__TCR__anno_epitopes_editdist_{wildcards.ed}.qs"
    params:
        proj_name = PROJECT,
        edit_dist = '{ed}',
        tbls_base = get_clonotype_overlap_tbls_base,
        figs_base = get_clonotype_overlap_figs_base
    output:
        touch_complete = paths['results_analysis']  + 'get_clonotype_overlap/tables/' + PROJECT + "__{ed}__touch.txt",
    log:
        logfile = paths['logs'] + 'get_clonotype_overlap/get_clonotype_overlap_editdist_{ed}.log'
    shell:
        """
        (Rscript snakemake/workflow/scripts/get_clonotype_overlap.R \
        {input.seurat_infile} \
        {params.proj_name} \
        {params.edit_dist} \
        {params.tbls_base} \
        {params.figs_base} \
        {output.touch_complete}) \
        > {log.logfile} 2>&1
        """
