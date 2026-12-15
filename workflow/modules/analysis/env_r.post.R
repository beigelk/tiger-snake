# Packages conda does not have, installed into tiger-analysis-r after the
# conda env is built (envs/create_module_envs.sh and the image build run it,
# with Rscript --vanilla so a personal ~/.Rprofile, e.g. renv, is skipped).
# Needs internet once.
#   msigdbdf: the MSigDB gene sets msigdbr >= 10 reads (only on r-universe).
#     Without it, use GMT files in analysis.fgsea.collections.
#   cmdstanr >= 0.9: sccomp runs its Stan models through it; CmdStan itself
#     is the conda package cmdstan (its activation sets CMDSTAN). Its R
#     dependencies come from conda (env_r.yaml), so nothing is compiled here.
lib <- .libPaths()[1]  # the env's own library
repos <- c("https://igordot.r-universe.dev", "https://stan-dev.r-universe.dev", "https://cloud.r-project.org")
utils::install.packages(c("msigdbdf", "cmdstanr"), lib = lib, repos = repos, dependencies = NA)
for (p in c("msigdbdf", "cmdstanr")) {
  if (!requireNamespace(p, lib.loc = lib, quietly = TRUE)) stop("Installing ", p, " failed; see the messages above")
}
