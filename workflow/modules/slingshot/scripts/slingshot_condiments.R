###############################################################################
# Rule:     slingshot_condiments
# Purpose:  condiments tests of trajectory differences between the two
#           conditions (cell level)
#
# Description:
#   The "condiments tests" chunk of slingshot-pipeline's
#   trajectory_analysis.Rmd. Each test is wrapped so one failing test (e.g.
#   the topology permutations on few cells) leaves the others. The fate
#   test is fateSelectionTest, or differentiationTest in older condiments,
#   and only runs with more than one lineage. These tests treat cells as
#   independent, so with many cells small shifts become significant: read
#   them with the per-sample tests (slingshot_sample_tests).
#
# Methods:
#   Differences between the conditions were tested with condiments:
#   topologyTest (whether one trajectory fits both conditions, with
#   permutations), progressionTest (whether the pseudotime distribution
#   differs, per lineage and globally) and, with more than one lineage,
#   fateSelectionTest (whether cells are distributed differently between the
#   lineages).
#
# Inputs:   sce (from slingshot_fit)
# Params:   unit (settings)
# Outputs:  tests (TSV)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(slingshot)
  library(condiments)
  library(qs2)
})
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))

ss <- slingshot_unit(smk, out_dir = NULL)
s <- ss$s
sce <- qs2::qs_read(smk@input$sce)
sds <- SlingshotDataSet(sce)
n_lin <- length(slingLineages(sds))
cond <- as.character(sce$condition)

try_test <- function(name, expr) {
  tryCatch(expr, error = function(e) {
    log_message(sprintf("%s failed: %s", name, conditionMessage(e)), "WARN")
    record_note(sprintf("condiments %s failed: %s", name, conditionMessage(e)))
    NULL
  })
}
res <- list(
  topology = try_test("topologyTest", topologyTest(sds, conditions = cond, rep = s$topology_reps)),
  progression = try_test("progressionTest", progressionTest(sds, conditions = cond, global = TRUE, lineages = TRUE)))
if (n_lin > 1) {
  fate_fun <- if (exists("fateSelectionTest", where = asNamespace("condiments"))) {
    condiments::fateSelectionTest
  } else {
    condiments::differentiationTest
  }
  res$fate_selection <- try_test("fateSelectionTest", fate_fun(sds, conditions = cond, global = TRUE, pairwise = TRUE))
}
res <- res[!vapply(res, is.null, logical(1))]
out <- bind_rows(lapply(names(res), function(nm) {
  mutate(as.data.frame(res[[nm]]), across(everything(), as.character), test = nm, .before = 1)
}))
if (nrow(out) == 0) out <- data.frame(test = character(0), p.value = character(0))
ss$tab(out, smk@output$tests,
       sprintf("condiments tests, %s: topology (one trajectory for both conditions?), progression (pseudotime distributions differ?) and fate selection (cells split differently between lineages?). Cell-level tests: with many cells small shifts become significant.", ss$label))
log_message("Done", "DONE")
