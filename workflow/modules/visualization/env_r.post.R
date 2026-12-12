# Packages conda does not have, installed into tiger-visualization-r after
# the conda env is built. msigdbdf: MSigDB gene sets for msigdbr >= 10 (only
# on r-universe); not needed when the fgsea collections are GMT files.
install.packages("msigdbdf", repos = c("https://igordot.r-universe.dev", "https://cloud.r-project.org"))
