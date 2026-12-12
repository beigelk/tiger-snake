# Packages conda does not have, installed into tiger-analysis-r after the
# conda env is built (envs/create_module_envs.sh and the image build run it).
# Needs internet once.
#   msigdbdf: the MSigDB gene sets msigdbr >= 10 reads (only on r-universe).
#     Without it, use GMT files in analysis.fgsea.collections.
#   cmdstanr >= 0.9: sccomp runs its Stan models through it; CmdStan itself
#     is the conda package cmdstan (its activation sets CMDSTAN).
repos <- c("https://igordot.r-universe.dev", "https://stan-dev.r-universe.dev", "https://cloud.r-project.org")
install.packages(c("msigdbdf", "cmdstanr"), repos = repos)
