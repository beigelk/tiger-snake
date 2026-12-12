# celltype_coupling() on simulated per-sample data (the synthetic project has
# too few samples per group for it). Run from the repo root in the analysis env:
#   Rscript tests/r/test_coupling.R
source("core/R/logging.R"); source("core/R/io.R")
source("workflow/lib/R/coupling.R")
set.seed(1)
rows <- list()
for (i in 1:16) {
  g <- if (i <= 8) "Control" else "SCZ"
  tfh <- rbinom(1, 300, plogis(rnorm(1, -2, .4)))
  swm <- rbinom(1, 200, plogis(-1 + (if (g == "SCZ") 0.8 else 0.1) * qlogis(tfh / 300 + 1e-3) / 2))
  rows[[i]] <- data.frame(sample = paste0("S", i), group = g,
    ct = c(rep("Tfh", tfh), rep("Naive CD4", 300 - tfh), rep("SwMemB", swm), rep("Naive B", 200 - swm)))
}
meta <- do.call(rbind, rows)
res <- celltype_coupling(meta, sample_col = "sample", group_col = "group", cell_type_col = "ct",
  control_level = "Control", disease_level = "SCZ", predictor_labels = "Tfh",
  predictor_denominator = c("Tfh", "Naive CD4"), outcome_labels = "SwMemB",
  outcome_denominator = c("SwMemB", "Naive B"), n_perm = 200, n_boot = 200,
  test_name = "test", out_dir = "file.path(tempdir(), "coupling_test")")
print(res$tables$slopes); list.files("file.path(tempdir(), "coupling_test")")
