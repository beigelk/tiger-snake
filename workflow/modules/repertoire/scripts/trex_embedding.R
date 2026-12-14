###############################################################################
# Rule:     trex_embedding
# Purpose:  Trex embedding of the TCR sequences, with clusters, a UMAP and
#           epitope colours on it
#
# Description:
#   From trex_analysis.R (dev-kb), following
#   https://www.borch.dev/uploads/screpertoire/articles/trex. CTaa strings
#   keep the first sequence of each chain ("a;b" -> "a"), and cells whose
#   CTaa is longer than trex.max_cdr3_length are dropped (the Trex models take
#   up to 60 residues). With trex.congafy, CoNGAfy() makes one representative
#   cell per clone first. trex.downsample caps the cells per condition (the
#   old script saved 1,000 / 10,000 / 50,000 / all-cell versions by hand).
#   runTrex() needs TensorFlow through reticulate: the python next to R in
#   the env, or trex.python. Then FindNeighbors / FindClusters / RunUMAP on the Trex
#   reduction (reduction "trex.umap") and annotateDB() at trex.edit_dist.
#
# Methods:
#   TCR sequences were embedded with Trex (runTrex), and the embedding was
#   used for a nearest-neighbour graph, clusters and a UMAP (Seurat). Known
#   epitopes (Trex annotateDB) were shown on the UMAP.
#
# Inputs:   snakemake@input$seurat_obj (annotated object)
# Params:   cfg (repertoire config), figure_prefix
# Outputs:  seurat_obj (Trex object), clusters (TSV), figures
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
lib <- file.path(smk@scriptdir, "..", "..", "..", "lib", "R")

cfg <- smk@params$cfg
tc <- cfg$trex
# The python next to this R (conda env or image built from env_r.yaml)
py <- tc$python %||% file.path(R.home(), "..", "..", "bin", "python")
if (nzchar(py) && file.exists(py) && !nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
  py <- normalizePath(py)
  Sys.setenv(RETICULATE_PYTHON = py)
  log_message(sprintf("reticulate python: %s", py), "INFO")
}
suppressPackageStartupMessages({
  library(qs2)
  library(Trex)
})
source(file.path(lib, "subset.R"))
source(file.path(lib, "repertoire.R"))
set.seed(smk@config$seed %||% 42)

cond <- cfg$condition_col
seu <- tcr_cells(qs2::qs_read(smk@input$seurat_obj), filters = cfg$cell_filter)
seu <- set_levels(seu, cond, cfg$condition_levels)
seu$CTaa <- normalize_ctaa(seu$CTaa)
ok <- !is.na(seu$CTaa) & nchar(seu$CTaa) <= tc$max_cdr3_length
log_message(sprintf("%d cells with CTaa longer than %d residues dropped", sum(!ok), tc$max_cdr3_length), "INFO")
seu <- subset(seu, cells = colnames(seu)[ok])

if (isTRUE(tc$congafy)) {
  carry <- unique(c("CTaa", "CTgene", cond, cfg$sample_col, cfg$clone_size_col))
  carry <- carry[carry %in% colnames(seu@meta.data)]
  seu <- CoNGAfy(seu, method = tc$congafy_method, meta.carry = carry)
  log_message(sprintf("CoNGAfy: %d representative cells (one per clone)", ncol(seu)), "INFO")
}
if (!is.null(tc$downsample)) {
  Idents(seu) <- cond
  seu <- subset(seu, downsample = tc$downsample)
  log_message(sprintf("Downsampled to at most %d cells per condition: %d cells", tc$downsample, ncol(seu)), "INFO")
}

log_message(sprintf("runTrex: chains %s, %s on %s, %d cells", tc$chains, tc$encoder_model, tc$encoder_input, ncol(seu)), "INFO")
seu <- runTrex(seu, chains = tc$chains, encoder.model = tc$encoder_model,
               encoder.input = tc$encoder_input, reduction.name = "Trex")
dims <- seq_len(min(tc$dims, ncol(Embeddings(seu, "Trex"))))
seu <- FindNeighbors(seu, reduction = "Trex", dims = dims, verbose = FALSE)
seu <- FindClusters(seu, algorithm = tc$cluster_algorithm, verbose = FALSE)
seu$trex_cluster <- seu$seurat_clusters
seu <- RunUMAP(seu, reduction = "Trex", dims = dims, reduction.name = "trex.umap",
               reduction.key = "trexUMAP_", verbose = FALSE)

chain <- if (tc$chains == "both") "TRB" else tc$chains
use_trex_database(chain, cfg$epitope$single_species_only)
seu <- annotateDB(seu, chains = chain, edit.distance = tc$edit_dist)
sp_col <- paste0(chain, "_Epitope.species")
if (!sp_col %in% colnames(seu@meta.data)) seu@meta.data[[sp_col]] <- NA_character_
qs2::qs_save(seu, smk@output$seurat_obj)

cols <- intersect(c("CTaa", cond, cfg$sample_col, cfg$clone_size_col, "trex_cluster", sp_col), colnames(seu@meta.data))
tbl <- seu@meta.data[, cols, drop = FALSE] %>% rownames_to_column("cell")
write.table(tbl, smk@output$clusters, sep = "\t", quote = FALSE, row.names = FALSE)

dir.create(smk@output$figures, recursive = TRUE, showWarnings = FALSE)
base <- file.path(smk@output$figures, smk@params$figure_prefix)
for (g in intersect(c("trex_cluster", sp_col, cfg$clone_size_col, cond), colnames(seu@meta.data))) {
  p <- DimPlot(seu, reduction = "trex.umap", group.by = g) +
    guides(color = guide_legend(ncol = 1, override.aes = list(size = 3)))
  plot_pdf_and_png(p, sprintf("%s__TrexUMAP__%s", base, safe_name(g)), h = tc$height, w = tc$width,
                   caption = sprintf("UMAP of the Trex embedding (%s %s on %s, %s cells) coloured by %s.",
                                     tc$encoder_model, tc$encoder_input, tc$chains,
                                     if (isTRUE(tc$congafy)) "one representative cell per clone" else "all", g))
}
log_message("Done", "DONE")
