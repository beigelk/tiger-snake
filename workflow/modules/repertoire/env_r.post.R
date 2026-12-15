# Packages conda does not have, installed into tiger-repertoire-r after the
# conda env is built. Trex is not on Bioconductor or conda: install the
# GitHub version the scripts were written for (0.99.12, the keras /
# TensorFlow API with runTrex(encoder.input = "KF") and annotateDB()).
# Change TREX_REF to try another commit.
TREX_REF <- Sys.getenv("TREX_REF", "7a26c2840c9c1d5023a762487b42247df6b2d307")
remotes::install_github(paste0("BorchLab/Trex@", TREX_REF), upgrade = "never", dependencies = FALSE,
                        lib = .libPaths()[1])
