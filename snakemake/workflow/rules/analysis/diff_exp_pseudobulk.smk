

rule diff_exp_pseudobulk:
    input:
        script = SCRIPTDIR + "/analysis/pseudobulk.R",
        seurat_infile = lambda wc: SEURAT_OBJS[(wc.analysis_name, wc.obj_type)]["seurat_file"]
    params:
        diffexp_json = lambda wc: json.dumps(
            {
                k: v for k, v in next(
                    t["diff_entry"] for t in pseudobulk_touch_outfiles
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
            f"{PROJECT}__{{analysis_name}}_{{obj_type}}__Pseudobulk_DESeq2__{{meta_col}}__{{celltype_col}}__outfile_list.tsv"
        )
    log:
        logfile = LOGS + '/pseudobulk/pseudobulk__{analysis_name}_{obj_type}__{meta_col}__{celltype_col}.log'
    shell:
        """
        Rscript {input.script} \
            --seurat_infile {input.seurat_infile} \
            --diffexp_info '{params.diffexp_json}' \
            --de_tbl_basename {params.de_tbl_basename} \
            --outfile {output.touch_outfile} \
            > {log.logfile} 2>&1
        """