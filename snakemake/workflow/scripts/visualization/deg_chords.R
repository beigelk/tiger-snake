
# Load packages
## Utility
library(tidyverse)
library(qs)
library(xlsx)
library(readxl)
library(cowplot)
library(scales)
library(ggraph)
library(ggpubr)

## Plotting
library(pheatmap)
library(ggplot2)
library(RColorBrewer)
library(scplotter)
library(scattermore)

## Single cell analysis
library(Seurat)
library(scCustomize)
library(speckle)
library(rstatix)
library(ggstatsplot)

library(circlize)

# seurat_infile = 'output/22q_5prime_V3/results/annotation/annotate_seurat/objects/22q_5prime_V3__AnnotatedSeurat.qs'
project_name = '22q_5prime_V3'
seurat_infile = 'output/22q_5prime_V3/results/analysis/tcr/objects/22q_5prime_V3__TCR.qs'
outdir = 'output/22q_5prime_V3/results/analysis/deg_chord/'
objdir = paste0(outdir, 'objects')
figdir = paste0(outdir, 'figures')
tbldir = paste0(outdir, 'tables')

for (dir in c(outdir, figdir, tbldir)) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
}

# Run differential expression analysis
run_dea = function(
    seu.obj,
    meta.col,
    condition.oi,
    celltype.col
) {
    # make outdir
    outdir = paste0(tbldir, '/', meta.col, '/')
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

    Idents(seu.obj) = meta.col
    seu.obj = subset(seu.obj, cells = WhichCells(seu.obj, idents = condition.oi))

    celltypes = seu.obj@meta.data[, celltype.col] %>% unique()

    print(celltypes)
    
    Idents(seu.obj) = celltype.col
    for (celltype in celltypes)
    {
        result = tryCatch({
            res = FindMarkers(
                subset(seu.obj, cells = WhichCells(seu.obj, idents = celltype)),
                group.by = 'cloneSize',
                ident.1 = 'Hyperexpanded (100 < X <= 565)',
                ident.2 = 'Single (0 < X <= 1)'
            ) %>%
            rownames_to_column('gene')

            print(res)
            write.xlsx(
               res,
                file = paste0(
                    outdir, project_name, '__', meta.col, '_',
                    gsub(' + ', 'w', condition.oi, fixed = TRUE), '__',
                    celltype, '__Hyperexpanded_v_Single', '.xlsx'),
                row.names = FALSE
            )
        }, error = function(e) {
                  message("Skipping group '", celltype, "' due to error: ", e$message)
            }
        )
    }
}

# Combine DEA results
compile_de_res = function(
    meta.col,
    condition.oi,
    top.n,
    avgl2fc.sign
) {

    indir = paste0(tbldir, '/', meta.col, '/')
    figdir = paste0(figdir, '/', meta.col, '/')
    dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

    infiles = list.files(
        indir,
        pattern = paste0(project_name, '__', meta.col, '_', gsub(' + ', 'w', condition.oi, fixed = TRUE), '__'),
        full.names = TRUE
    )

    print(infiles)

    res_list = lapply(infiles, function(file)
    {
        # Read the CSV file
        df = NULL
        df = read_excel(file)
        
        # Extract the filename without the directory path
        filename = basename(file)
        
        # Add part of the filename (celltype) as a column
        df$cell_type = str_split(filename, '__')[[1]][3]

        print(str_split(filename, '__')[[1]][3])

        if (avgl2fc.sign == 'positive') {

            df = df %>%
                filter(p_val_adj < 0.05) %>%
                filter(pct.1 > 0.25 | pct.2  > 0.25) %>%
                filter(avg_log2FC > 0) %>%
                arrange(desc(avg_log2FC)) %>%
                slice_head(n = top.n)

        } else if (avgl2fc.sign == 'negative') {
        
            df = df %>%
                filter(p_val_adj < 0.05) %>%
                filter(pct.1 > 0.25 | pct.2  > 0.25) %>%
                filter(avg_log2FC < 0) %>%
                arrange(avg_log2FC) %>%
                slice_head(n = top.n)

        } else {
            message("Invalid option for avgl2fc.sign.")
        }

        return(df)

        }
    )

    # Combine all data frames into one
    res = bind_rows(res_list)

    return(res)
}
# Make a chord diagram
make_chord = function(
    celltype,
    meta.col,
    meta.list,
    avgl2fc.dir
) {
    condition1 = compile_de_res(
        meta.col = meta.col,
        condition.oi = names(meta.list[1]),
        top.n = 20,
        avgl2fc.sign = avgl2fc.dir
    )
    condition2 = compile_de_res(
        meta.col = meta.col,
        condition.oi = names(meta.list[2]),
        top.n = 20,
        avgl2fc.sign = avgl2fc.dir
    )
    condition3 = compile_de_res(
        meta.col = meta.col,
        condition.oi = names(meta.list[3]),
        top.n = 20,
        avgl2fc.sign = avgl2fc.dir
    )

    # Table with the following columns:
    # Gene, Group1, Group2, Avg_Log2FC
    genes = bind_rows(
        condition1 %>% filter(cell_type == celltype) %>% mutate(!!meta.col := meta.list[[1]]),
        condition2 %>% filter(cell_type == celltype) %>% mutate(!!meta.col := meta.list[[2]]),
        condition3 %>% filter(cell_type == celltype) %>% mutate(!!meta.col := meta.list[[3]])
    )

    degs = genes %>%
        dplyr::select(gene, !!sym(meta.col), avg_log2FC)

    if (dim(degs)[1] > 0) {

        # degs has columns: gene, meta.col, avg_log2FC
        presence_tbl = degs %>%
            mutate(Freq = avg_log2FC) %>%
            complete(
                !!sym(meta.col), gene, fill = list(Freq = 0)
            ) %>%
            rename(
                Var1 = meta.col,
                feature = gene
            ) %>%
                dplyr::select(-c('avg_log2FC')) %>%
            arrange(feature, Var1)

        grid.col = setNames(
            c('#979797', '#093ec7', '#df4573'),
            unlist(unname(meta.list))
        )

        print(presence_tbl)

        dir.create(paste0(figdir, '/', meta.col), showWarnings = FALSE, recursive = TRUE)
        filename.base = paste0(
            figdir, '/', meta.col, '/', project_name, '__',
            meta.col, '__', celltype, '__', 
            'DEGs_', avgl2fc.dir, '_avglog2FC', '__Hyperexpanded_v_Single_cloneSize'
        )   

        h = 10
        w = 10

        pdf(
            file = paste0(filename.base, '.pdf'),
            height = h, 
            width = w
        )
        circlize::chordDiagram(
            presence_tbl,
            big.gap = 20,
            grid.col = grid.col,
            order = c(rev(unlist(unname(meta.list))), unique(degs$gene)),
            annotationTrack = c('grid'),
            preAllocateTracks = list(track.height = max(strwidth(unlist(dimnames(presence_tbl))))),
            scale = FALSE
        ) 
        circos.track(track.index = 1, panel.fun = function(x, y) {
        circos.text(CELL_META$xcenter, CELL_META$ylim[1], CELL_META$sector.index, 
            facing = "clockwise", niceFacing = TRUE, adj = c(0, 1))
        }, bg.border = NA)
        dev.off()

        png(
            file = paste0(filename.base, '.png'),
            height = h, 
            width = w,
            res = 600,
            units = 'in'
        )
        circlize::chordDiagram(
            presence_tbl,
            big.gap = 20,
            grid.col = grid.col,
            order = c(rev(unlist(unname(meta.list))), unique(degs$gene)),
            annotationTrack = c('grid'),
            preAllocateTracks = list(track.height = max(strwidth(unlist(dimnames(presence_tbl))))),
            scale = FALSE
        )
        circos.track(track.index = 1, panel.fun = function(x, y) {
        circos.text(CELL_META$xcenter, CELL_META$ylim[1], CELL_META$sector.index, 
            facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5))
        }, bg.border = NA)

        dev.off()
    }

}

# Read in and subset object
# --------------------------------------------------------------------------------------------------------
seu = qs::qread(
    file = seurat_infile
)

# Subset to keep only the T cells
seu = subset(
  seu,
  subset = Monaco_labels_broad %in% c('CD8 T cells', 'CD4 T cells', 'Gamma delta T cells')
)
# --------------------------------------------------------------------------------------------------------

# Differential expression analysis for cloneSize
# --------------------------------------------------------------------------------------------------------
run_dea(seu, 'Full_Condition', 'CH22 + Psychosis', 'Monaco_combo')
run_dea(seu, 'Full_Condition', 'CH22', 'Monaco_combo')
run_dea(seu, 'Full_Condition', 'Control', 'Monaco_combo')
# --------------------------------------------------------------------------------------------------------

Idents(seu) = 'Monaco_labels'

# CD8 T cells
make_chord(
    celltype = 'CD8 T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'positive'
)

make_chord(
    celltype = 'CD8 T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'negative'
)

# Gamma delta T cells
make_chord(
    celltype = 'Gamma delta T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'positive'
)

make_chord(
    celltype = 'Gamma delta T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'negative'
)

# Memory CD4 T cells
make_chord(
    celltype = 'Memory CD4 T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'positive'
)

make_chord(
    celltype = 'Memory CD4 T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'negative'
)

# Terminal effector CD4 T cells
make_chord(
    celltype = 'Terminal effector CD4 T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'positive'
)

make_chord(
    celltype = 'Terminal effector CD4 T cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'negative'
)

# T regulatory cells
make_chord(
    celltype = 'T regulatory cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'positive'
)

make_chord(
    celltype = 'T regulatory cells',
    meta.col = 'Full_Condition',
    meta.list = list(
        Control = 'Control',
        CH22 = '22q without psychosis',
        CH22wPsychosis = '22q with psychosis'),
    avgl2fc.dir = 'negative'
)

