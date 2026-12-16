###############################################################################
# Rule:     slingshot_sample_tests
# Purpose:  Per-sample pseudotime and lineage usage, compared between the
#           conditions (sample level)
#
# Description:
#   The "Per-sample tests" and "pseudotime densities" chunks of
#   slingshot-pipeline's trajectory_analysis.Rmd. One value per sample and
#   lineage: the weighted mean (and median) pseudotime of its cells on the
#   lineage and the mean normalised lineage weight (lineage usage). Samples
#   with fewer than min_cells_per_sample cells in the group are left out.
#   Each measure is compared between the conditions with a Wilcoxon rank-sum
#   test per lineage when both have at least min_samples_per_condition
#   samples (was fixed at 3); p-values get a BH FDR over all tests.
#
# Methods:
#   For each sample and lineage, the weighted mean pseudotime (weights: the
#   Slingshot curve weights) and the mean normalised lineage weight were
#   computed. Samples with too few cells were excluded. Disease and control
#   samples were compared per lineage with a two-sided Wilcoxon rank-sum test,
#   and p-values were adjusted with the Benjamini-Hochberg method. This
#   respects donor-to-donor variation, unlike the cell-level tests.
#
# Inputs:   pseudotime (per-cell TSV from slingshot_fit)
# Params:   unit (settings), figure_prefix
# Outputs:  per_sample, tests (TSV), figures (folder)
###############################################################################

source(file.path(Sys.getenv("SNAKE_CORE"), "R", "snake_init.R"))
smk <- snake_init(snakemake)
source(file.path(smk@scriptdir, "..", "..", "..", "lib", "R", "slingshot.R"))

ss <- slingshot_unit(smk)
s <- ss$s
lv <- c(ss$control, ss$disease)
ptl <- utils::read.delim(smk@input$pseudotime, check.names = FALSE, stringsAsFactors = FALSE)
ptl$condition <- factor(as.character(ptl$condition), levels = lv)
ptl$sample <- as.character(ptl$sample)
n_lin <- length(unique(ptl$Lineage))

ptd <- ptl |> filter(!is.na(pseudotime), weight > 0)
per_sample <- ptd |> group_by(sample, condition, Lineage) |>
  summarise(n_cells = n(), mean_pseudotime = weighted.mean(pseudotime, weight),
            median_pseudotime = median(pseudotime), .groups = "drop") |>
  left_join(ptl |> group_by(sample, Lineage) |>
              summarise(lineage_usage = mean(weight_norm), total_cells = n(), .groups = "drop"),
            by = c("sample", "Lineage")) |>
  filter(total_cells >= s$min_cells_per_sample)
ss$tab(per_sample, smk@output$per_sample,
       sprintf("One row per sample and lineage: cells on the lineage, weighted mean and median pseudotime, lineage usage (mean normalised weight) and the sample's cells in the group (samples with fewer than %d left out).", s$min_cells_per_sample))

wtest <- function(d, var) {
  x <- d[[var]][d$condition == ss$disease]
  y <- d[[var]][d$condition == ss$control]
  base <- data.frame(n_disease = length(x), n_control = length(y),
                     median_disease = if (length(x)) median(x) else NA_real_,
                     median_control = if (length(y)) median(y) else NA_real_)
  base$p_value <- if (length(x) < s$min_samples_per_condition || length(y) < s$min_samples_per_condition) {
    NA_real_
  } else {
    wilcox.test(x, y, exact = FALSE)$p.value
  }
  base
}
sample_tests <- bind_rows(
  per_sample |> group_by(Lineage) |> group_modify(~ wtest(.x, "mean_pseudotime")) |> mutate(measure = "mean pseudotime"),
  if (n_lin > 1) per_sample |> group_by(Lineage) |> group_modify(~ wtest(.x, "lineage_usage")) |> mutate(measure = "lineage usage")
) |> ungroup() |> mutate(direction = ifelse(median_disease > median_control, paste("higher in", ss$disease),
                                             paste("higher in", ss$control)),
                         fdr = p.adjust(p_value, "BH")) |> relocate(measure, Lineage)
if (all(is.na(sample_tests$p_value))) {
  record_note(sprintf("No per-sample test was run: each condition needs at least %d samples with %d or more cells (min_samples_per_condition, min_cells_per_sample).",
                      s$min_samples_per_condition, s$min_cells_per_sample))
}
ss$tab(sample_tests, smk@output$tests,
       sprintf("Per-sample tests, %s: Wilcoxon rank-sum test of each sample's mean pseudotime and lineage usage between %s and %s samples, per lineage; fdr = Benjamini-Hochberg over all rows. NA: fewer than %d samples in a condition.",
               ss$label, ss$disease, ss$control, s$min_samples_per_condition))

# ---- Figures ---------------------------------------------------------------------
sample_box <- function(var, measure_name, ylab, file, title, caption) {
  lab <- sample_tests |> filter(measure == measure_name) |>
    transmute(Lineage, label = ifelse(is.na(p_value), "not tested", sprintf("Wilcoxon p = %.3g", p_value)))
  p <- ggplot(per_sample, aes(condition, .data[[var]], colour = condition)) +
    geom_boxplot(outlier.shape = NA, width = 0.5) + geom_jitter(width = 0.12, size = 2) +
    geom_text(data = lab, aes(x = 1.5, y = Inf, label = label), inherit.aes = FALSE, vjust = 1.5, size = 3.3) +
    facet_wrap(~Lineage, scales = "free_y") + scale_colour_manual(values = ss$colors) +
    theme_classic(base_size = 11) + theme(legend.position = "none") +
    labs(title = paste(ss$label, ":", title), x = NULL, y = ylab)
  ss$fig(p, file, 3 + 2.5 * n_lin, 4.5, caption)
}
if (nrow(per_sample)) {
  sample_box("mean_pseudotime", "mean pseudotime", "Mean pseudotime", "sample_mean_pseudotime", "mean pseudotime per sample",
             "Weighted mean pseudotime per sample (one dot per sample), by condition and lineage, with the Wilcoxon p-value. A higher value in disease means its cells sit further along the lineage.")
  if (n_lin > 1) {
    sample_box("lineage_usage", "lineage usage", "Mean normalised lineage weight", "sample_lineage_usage",
               "share of each sample's cells per lineage",
               "Lineage usage per sample: the mean normalised weight of the sample's cells on each lineage, by condition, with the Wilcoxon p-value.")
  }
}

ptd <- ptd |> group_by(Lineage, condition) |> mutate(w_cond = weight / sum(weight)) |>
  group_by(Lineage, sample) |> mutate(w_sample = weight / sum(weight)) |> ungroup()
p <- ggplot(ptd, aes(pseudotime, fill = condition, colour = condition, weight = w_cond)) +
  geom_density(alpha = 0.3) + facet_wrap(~Lineage, scales = "free", ncol = 1) +
  scale_fill_manual(values = ss$colors) + scale_colour_manual(values = ss$colors) +
  theme_classic(base_size = 11) + labs(title = paste(ss$label, ": pseudotime distribution"), y = "Density")
ss$fig(p, "pseudotime_density", 7, 2.6 * n_lin + 1, "Weighted pseudotime density per condition and lineage (weights: curve weights). A shift to the right means cells further along the lineage.")

p <- ggplot(ptd, aes(pseudotime, colour = condition, group = sample, weight = w_sample)) +
  geom_density(linewidth = 0.4) + facet_wrap(~Lineage, scales = "free", ncol = 1) +
  scale_colour_manual(values = ss$colors) + theme_classic(base_size = 11) +
  labs(title = paste(ss$label, ": pseudotime distribution per sample"),
       subtitle = "One line per sample: is the shift consistent across donors?", y = "Density")
ss$fig(p, "pseudotime_density_per_sample", 7, 2.6 * n_lin + 1, "Pseudotime density per sample (one line each), coloured by condition: a shift every sample shows is more convincing than one driven by a few.")
log_message("Done", "DONE")
