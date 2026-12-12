# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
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
        "snakemake/workflow/scripts/analysis/diff_exp_heatmap.R"