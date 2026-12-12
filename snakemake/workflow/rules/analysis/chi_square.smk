# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule chi_square:
    input:
        script = SCRIPTDIR + "/analysis/chi_square.R",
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
