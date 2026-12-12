# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule prepare_seurat:
    input:
        script = SCRIPTDIR + "/analysis/prepare_analysis.R",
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