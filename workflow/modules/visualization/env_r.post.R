# Run in tiger-visualization-r after the conda env is built (with Rscript
# --vanilla, so a personal ~/.Rprofile, e.g. renv, is skipped).
# MSigDB gene sets for pathway_volcano_combo: msigdbr >= 26 (conda) downloads
# them on first use. From the pipeline folder they are downloaded now into
# resources/msigdbr, the default analysis.fgsea.msigdbr_cache (the analysis
# env does the same; the second run finds them there). msigdbr 10.x needed the
# msigdbdf package, which is no longer published and is not used.
# workflow/lib/R is not there in an image build (only this module's folder is)
cache_r <- file.path("workflow", "lib", "R", "msigdbr_cache.R")
if (file.exists(cache_r)) {
  source(cache_r)
  fetch_msigdbr_cache()
}
