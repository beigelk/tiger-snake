# -----------------------------------------------------------------------------
# Rule: <rule_name>
# Purpose: <Short description of what the rule does>
# Input:   <List and description of input files>
# Output:  <List and description of output files>
# Params:  <List of parameters and their meaning>
# Logs:    <Log file capturing stdout/stderr>
# Notes:   <Any additional notes, assumptions, or special considerations>
# -----------------------------------------------------------------------------
rule filter_and_process:
    input:
        script           = RULE_IDX['preprocessing/filter_and_process']['r'],
        seurat_infile    = lambda wildcards:
                                f"{RES_IDX['preprocessing/make_seurat']['dir']}objects/{wildcards.s}_Seurat.qs2"
    params: 
        nCount_RNA_min   = config['filtering']['nCount_RNA_min'],
        nFeature_RNA_min = config['filtering']['nFeature_RNA_min'],
        nFeature_RNA_max = config['filtering']['nFeature_RNA_max'],
        percent_mt_max   = config['filtering']['percent_mt_max'],
    output:
        seurat_outfile   = RES_IDX['preprocessing/filter_and_process']['dir'] + "objects/{s}_Seurat_processed.qs2",
        qc_prefilt_pdf   = RES_IDX['preprocessing/filter_and_process']['dir'] + "figures/{s}_QC_Prefilt_Plots.pdf",
        qc_postfilt_pdf  = RES_IDX['preprocessing/filter_and_process']['dir'] + "figures/{s}_QC_Postfilt_Plots.pdf",
        cell_count_tbl   = RES_IDX['preprocessing/filter_and_process']['dir'] + "tables/{s}_cell_counts.tsv"
    log:
        logfile          = LOG_IDX['preprocessing/filter_and_process']['log'] + 'filter_and_process_{s}.log'
    resources:
        tmpdir           = 'tmp/'
    shell:
        "( \
        Rscript {input.script} \
            --seurat_infile {input.seurat_infile} \
            --seurat_outfile {output.seurat_outfile} \
            --qc_prefilt_pdf {output.qc_prefilt_pdf} \
            --qc_postfilt_pdf {output.qc_postfilt_pdf} \
            --cell_count_tbl {output.cell_count_tbl} \
            --nCount_RNA_min {params.nCount_RNA_min} \
            --nFeature_RNA_min {params.nFeature_RNA_min} \
            --nFeature_RNA_max {params.nFeature_RNA_max} \
            --percent_mt_max {params.percent_mt_max} \
        ) \
        > {log.logfile} 2>&1"
