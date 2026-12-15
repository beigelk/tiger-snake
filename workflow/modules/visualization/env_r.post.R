# Packages conda does not have, installed into tiger-visualization-r after
# the conda env is built (run with Rscript --vanilla, so a personal
# ~/.Rprofile, e.g. renv, is skipped). msigdbdf: MSigDB gene sets for
# msigdbr >= 10 (only on r-universe); not needed when the fgsea collections
# are GMT files.
lib <- .libPaths()[1]  # the env's own library
utils::install.packages("msigdbdf", lib = lib, dependencies = NA,
                        repos = c("https://igordot.r-universe.dev", "https://cloud.r-project.org"))
if (!requireNamespace("msigdbdf", lib.loc = lib, quietly = TRUE)) stop("Installing msigdbdf failed; see the messages above")
