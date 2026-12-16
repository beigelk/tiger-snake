# Run in tiger-analysis-r after the conda env is built (envs/create_module_envs.sh
# and the image build run it, with Rscript --vanilla so a personal ~/.Rprofile,
# e.g. renv, is skipped). Needs internet once.
#   cmdstanr >= 0.9: sccomp runs its Stan models through it; CmdStan itself
#     is the conda package cmdstan (its activation sets CMDSTAN). Its R
#     dependencies come from conda (env_r.yaml), so nothing is compiled here.
#   MSigDB gene sets: msigdbr >= 26 (conda) downloads them from Zenodo on
#     first use. When this runs from the pipeline folder (create_module_envs.sh),
#     they are downloaded now into resources/msigdbr, the default
#     analysis.fgsea.msigdbr_cache, so fgsea jobs on nodes without internet
#     find them. (Older msigdbr 10.x read them from the msigdbdf package,
#     which is no longer published; it is not needed.)
lib <- .libPaths()[1]  # the env's own library
utils::install.packages("cmdstanr", lib = lib, dependencies = NA,
                        repos = c("https://stan-dev.r-universe.dev", "https://cloud.r-project.org"))
if (!requireNamespace("cmdstanr", lib.loc = lib, quietly = TRUE)) stop("Installing cmdstanr failed; see the messages above")
# workflow/lib/R is not there in an image build (only this module's folder is)
cache_r <- file.path("workflow", "lib", "R", "msigdbr_cache.R")
if (file.exists(cache_r)) {
  source(cache_r)
  fetch_msigdbr_cache()
}
