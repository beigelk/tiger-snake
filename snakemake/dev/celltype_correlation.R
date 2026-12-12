# =============================================================================
# tfh_bcell_coupling()
#
# Question: is a lower fraction of a T-cell population (e.g. Tfh or naive CD4 T)
# accompanied by a lower fraction of a B-cell population (e.g. switched memory B)
# in disease compared with control?
#
# One row per SAMPLE (never per cell). Each fraction uses its own lineage
# denominator (predictor / CD4 T cells, outcome / B cells), so the two
# variables do not share a denominator.
#
# Model:  logit(outcome fraction) ~ centered logit(predictor fraction) * group
#                                   [+ covariates]
#
# Reports: slope per group, slope difference (interaction), permutation test of
# the interaction, group gap at the average predictor level and at -1 SD / +1 SD,
# Spearman correlation per group (bootstrap CI), leave-one-out influence check,
# "does the predictor explain the group difference" comparison, a two-panel
# figure, and an auto-written results paragraph.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(emmeans)
})

# ---- small helpers ----------------------------------------------------------
.tbc_logit <- function(k, n) {            # continuity-corrected logit of k / n
  p <- (k + 0.5) / (n + 1)
  log(p / (1 - p))
}

.tbc_fmt_p <- function(p) {
  if (is.na(p)) "p = NA" else if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
}

.tbc_typical <- function(x) {             # value used to hold covariates fixed
  if (is.numeric(x)) mean(x, na.rm = TRUE) else {
    tb <- table(x); factor(names(tb)[which.max(tb)], levels = levels(factor(x)))
  }
}

.tbc_logit_axis <- function(rng) {        # percent labels on a logit axis
  cand <- c(0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9)
  pad  <- diff(rng) * 0.05
  keep <- cand[qlogis(cand) >= rng[1] - pad & qlogis(cand) <= rng[2] + pad]
  if (length(keep) < 2) keep <- cand[which.min(abs(qlogis(cand) - mean(rng)))]
  scale_fn <- function(...) NULL
  list(breaks = qlogis(keep),
       labels = scales::percent(keep, accuracy = 0.1, drop0trailing = TRUE))
}

# ---- core model + emmeans summaries (used for main fit and sensitivity fit) --
.tbc_analyze <- function(dat, covariates) {
  dat$x_c <- dat$x_l - mean(dat$x_l)
  rhs <- function(terms) reformulate(c(terms, covariates), response = "y_l")

  fit     <- lm(rhs("x_c * group"), data = dat)
  fit_red <- lm(rhs("x_c + group"), data = dat)
  int_p   <- anova(fit_red, fit)[["Pr(>F)"]][2]

  tr <- suppressMessages(emtrends(fit, ~ group, var = "x_c"))
  slopes <- as.data.frame(summary(tr, infer = TRUE))
  names(slopes)[2] <- "slope"
  slope_diff <- as.data.frame(summary(pairs(tr, reverse = TRUE), infer = TRUE))  # disease - control

  em0 <- suppressMessages(emmeans(fit, ~ group, at = list(x_c = 0)))
  gap <- as.data.frame(summary(pairs(em0), infer = TRUE))                        # control - disease

  list(dat = dat, fit = fit, fit_red = fit_red, int_p = int_p,
       slopes = slopes, slope_diff = slope_diff, gap = gap)
}

# ---- Freedman-Lane permutation test of the interaction ----------------------
.tbc_perm <- function(fit, fit_red, dat, n_perm) {
  tname <- grep(":", names(coef(fit)), value = TRUE)[1]
  obs   <- coef(summary(fit))[tname, "t value"]
  f  <- formula(fit)
  fr <- fitted(fit_red); er <- resid(fit_red)
  ts <- vapply(seq_len(n_perm), function(i) {
    d <- dat; d$y_l <- fr + sample(er)
    coef(summary(lm(f, data = d)))[tname, "t value"]
  }, numeric(1))
  (sum(abs(ts) >= abs(obs) - 1e-12) + 1) / (n_perm + 1)
}

# ---- Spearman per group with bootstrap CI -----------------------------------
.tbc_spearman <- function(dat, n_boot) {
  do.call(rbind, lapply(split(dat, dat$group), function(d) {
    n <- nrow(d)
    if (n < 4) return(data.frame(group = d$group[1], n = n, rho = NA, p = NA, lo = NA, hi = NA))
    ct <- suppressWarnings(cor.test(d$x_l, d$y_l, method = "spearman", exact = FALSE))
    bs <- replicate(n_boot, {
      i <- sample.int(n, replace = TRUE)
      suppressWarnings(cor(d$x_l[i], d$y_l[i], method = "spearman"))
    })
    ci <- quantile(bs, c(0.025, 0.975), na.rm = TRUE)
    data.frame(group = d$group[1], n = n, rho = unname(ct$estimate), p = ct$p.value,
               lo = ci[[1]], hi = ci[[2]])
  }))
}

# =============================================================================
# MAIN FUNCTION
# =============================================================================
tfh_bcell_coupling <- function(
  data,                     # Seurat object OR cell-level metadata data.frame
  sample_col,               # column: sample / subject ID
  group_col,                # column: disease vs control
  cell_type_col,            # column: cell type annotation
  control_level,            # e.g. "control"
  disease_level,            # e.g. "disease"
  predictor_labels,         # numerator labels, e.g. "Tfh"  (or "Naive CD4 T")
  predictor_denominator,    # ALL labels in that lineage, e.g. all CD4 T subsets
  outcome_labels,           # numerator labels, e.g. "Switched memory B"
  outcome_denominator,      # ALL B-cell labels
  predictor_name    = "Tfh",
  outcome_name      = "switched memory B",
  predictor_lineage = "CD4 T cells",
  outcome_lineage   = "B cells",
  covariates        = NULL, # sample-level columns, e.g. c("age", "sex", "batch")
  min_cells         = 50,   # min cells in EACH lineage denominator per sample
  n_perm            = 2000,
  n_boot            = 2000,
  seed              = 123,
  test_name         = "coupling",
  out_dir           = ".",
  save              = TRUE
) {
  set.seed(seed)
  cols <- c("control" = "#3B6FB6", "disease" = "#D1495B")

  # ---------------------------------------------------------------------------
  # 1. Per-sample table (zeros are kept automatically because we count per sample)
  # ---------------------------------------------------------------------------
  meta <- if (inherits(data, "Seurat")) data@meta.data else as.data.frame(data)

  predictor_denominator <- union(predictor_denominator, predictor_labels)
  outcome_denominator   <- union(outcome_denominator, outcome_labels)

  all_labels <- unique(as.character(meta[[cell_type_col]]))
  missing    <- setdiff(c(predictor_labels, predictor_denominator,
                          outcome_labels, outcome_denominator), all_labels)
  if (length(missing) > 0) warning("Labels not found in '", cell_type_col, "': ",
                                   paste(missing, collapse = ", "))
  if (!any(predictor_labels %in% all_labels) || !any(outcome_labels %in% all_labels))
    stop("None of the predictor or outcome labels were found in the cell type column.")

  m <- data.frame(
    sample_id = as.character(meta[[sample_col]]),
    group     = as.character(meta[[group_col]]),
    cell_type = as.character(meta[[cell_type_col]]),
    stringsAsFactors = FALSE
  )
  for (cv in covariates) m[[cv]] <- meta[[cv]]
  m <- m[m$group %in% c(control_level, disease_level), ]

  sample_meta <- distinct(m[, c("sample_id", "group", covariates), drop = FALSE])
  if (anyDuplicated(sample_meta$sample_id))
    stop("A sample has more than one group/covariate value; covariates must be sample-level.")

  counts <- m |>
    group_by(sample_id) |>
    summarise(
      n_pred     = sum(cell_type %in% predictor_labels),
      n_pred_den = sum(cell_type %in% predictor_denominator),
      n_out      = sum(cell_type %in% outcome_labels),
      n_out_den  = sum(cell_type %in% outcome_denominator),
      .groups = "drop"
    )

  df_all <- left_join(sample_meta, counts, by = "sample_id")
  df <- df_all |>
    filter(n_pred_den >= min_cells, n_out_den >= min_cells) |>
    mutate(
      pred_frac = n_pred / n_pred_den,
      out_frac  = n_out / n_out_den,
      x_l = .tbc_logit(n_pred, n_pred_den),
      y_l = .tbc_logit(n_out, n_out_den),
      group = factor(ifelse(group == control_level, "control", "disease"),
                     levels = c("control", "disease"))
    )
  df <- as.data.frame(df)
  dropped <- setdiff(df_all$sample_id, df$sample_id)
  n_c <- sum(df$group == "control"); n_d <- sum(df$group == "disease")
  if (n_c < 4 || n_d < 4) stop("Fewer than 4 samples in a group after filtering (control = ",
                               n_c, ", disease = ", n_d, ").")

  group_summary <- df |>
    group_by(group) |>
    summarise(n = n(),
              predictor_median = median(pred_frac), predictor_mean_logit = mean(x_l), predictor_sd_logit = sd(x_l),
              outcome_median = median(out_frac), outcome_mean_logit = mean(y_l), outcome_sd_logit = sd(y_l),
              median_pred_denominator = median(n_pred_den), median_out_denominator = median(n_out_den),
              .groups = "drop") |>
    as.data.frame()

  # ---------------------------------------------------------------------------
  # 2. Main model
  # ---------------------------------------------------------------------------
  main <- .tbc_analyze(df, covariates)
  dat  <- main$dat
  fit  <- main$fit
  x_mean <- mean(df$x_l)
  sd_x   <- sd(dat$x_c)

  # gap (control - disease) at -1 SD, mean, +1 SD, flagged if outside shared range
  rng <- dat |> group_by(group) |> summarise(lo = min(x_c), hi = max(x_c), .groups = "drop")
  shared_lo <- max(rng$lo); shared_hi <- min(rng$hi)
  at_vals <- c(-sd_x, 0, sd_x)
  em_at <- suppressMessages(emmeans(fit, ~ group | x_c, at = list(x_c = at_vals)))
  gap_at <- as.data.frame(summary(pairs(em_at), infer = TRUE))
  gap_at$level <- c("-1 SD", "mean", "+1 SD")[match(round(gap_at$x_c, 8), round(at_vals, 8))]
  gap_at$odds_ratio_ctrl_vs_dis <- exp(gap_at$estimate)
  gap_at$within_shared_range <- gap_at$x_c >= shared_lo & gap_at$x_c <= shared_hi

  # gap curve across the shared observed range (for the plot)
  gap_curve <- NULL
  if (shared_hi > shared_lo) {
    grid <- seq(shared_lo, shared_hi, length.out = 50)
    em_g <- suppressMessages(emmeans(fit, ~ group | x_c, at = list(x_c = grid)))
    gap_curve <- as.data.frame(summary(pairs(em_g), infer = TRUE))
  }

  # ---------------------------------------------------------------------------
  # 3. Permutation test, Spearman, influence, "does the predictor explain the gap"
  # ---------------------------------------------------------------------------
  perm_p <- .tbc_perm(fit, main$fit_red, dat, n_perm)
  spearman <- .tbc_spearman(dat, n_boot)

  cd <- cooks.distance(fit)
  top_i <- which.max(cd)
  flagged <- dat$sample_id[cd > 4 / nrow(dat)]
  sens <- .tbc_analyze(dat[-top_i, ], covariates)
  sens_perm_p <- NA

  m1 <- lm(reformulate(c("group", covariates), "y_l"), data = dat)
  m2 <- lm(reformulate(c("group", "x_c", covariates), "y_l"), data = dat)
  gn <- grep("^group", names(coef(m1)), value = TRUE)[1]
  mediation <- data.frame(
    model = c("group only", "group + predictor"),
    disease_minus_control = c(coef(m1)[gn], coef(m2)[gn]),
    lower = c(confint(m1)[gn, 1], confint(m2)[gn, 1]),
    upper = c(confint(m1)[gn, 2], confint(m2)[gn, 2]),
    p = c(coef(summary(m1))[gn, 4], coef(summary(m2))[gn, 4]),
    row.names = NULL
  )
  pct_change <- if (abs(mediation$disease_minus_control[1]) > 1e-8)
    100 * (mediation$disease_minus_control[1] - mediation$disease_minus_control[2]) /
      mediation$disease_minus_control[1] else NA

  # ---------------------------------------------------------------------------
  # 4. Figure
  # ---------------------------------------------------------------------------
  dat$flag <- dat$sample_id %in% flagged
  newd <- do.call(rbind, lapply(levels(dat$group), function(g) {
    d <- dat[dat$group == g, ]
    nd <- data.frame(x_c = seq(min(d$x_c), max(d$x_c), length.out = 60),
                     group = factor(g, levels = levels(dat$group)))
    for (cv in covariates) nd[[cv]] <- .tbc_typical(dat[[cv]])
    nd
  }))
  pr <- predict(fit, newdata = newd, se.fit = TRUE)
  tcrit <- qt(0.975, fit$df.residual)
  newd$fit <- pr$fit; newd$lo <- pr$fit - tcrit * pr$se.fit; newd$hi <- pr$fit + tcrit * pr$se.fit
  newd$x_l <- newd$x_c + x_mean

  s <- main$slopes; sd_row <- main$slope_diff
  subtitle_txt <- sprintf(
    "Slope  control: %.2f [%.2f, %.2f]  |  disease: %.2f [%.2f, %.2f]\nSlope difference (disease - control): %.2f [%.2f, %.2f], F-test %s, permutation %s",
    s$slope[1], s$lower.CL[1], s$upper.CL[1], s$slope[2], s$lower.CL[2], s$upper.CL[2],
    sd_row$estimate, sd_row$lower.CL, sd_row$upper.CL,
    .tbc_fmt_p(main$int_p), .tbc_fmt_p(perm_p))

  xax <- .tbc_logit_axis(range(dat$x_l)); yax <- .tbc_logit_axis(range(dat$y_l))

  p_scatter <- ggplot(dat, aes(x_l, y_l, colour = group, fill = group)) +
    geom_ribbon(data = newd, aes(y = fit, ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(data = newd, aes(y = fit), linewidth = 0.9) +
    geom_point(aes(size = n_out_den), alpha = 0.8, shape = 21, colour = "white", stroke = 0.4) +
    scale_colour_manual(values = setNames(cols, c("control", "disease"))) +
    scale_fill_manual(values = setNames(cols, c("control", "disease"))) +
    scale_size_continuous(range = c(1.5, 5), name = paste0("n ", outcome_lineage)) +
    scale_x_continuous(breaks = xax$breaks, labels = xax$labels) +
    scale_y_continuous(breaks = yax$breaks, labels = yax$labels) +
    labs(x = paste0(predictor_name, " (% of ", predictor_lineage, ", logit scale)"),
         y = paste0(outcome_name, " (% of ", outcome_lineage, ", logit scale)"),
         title = paste0(outcome_name, " vs ", predictor_name, " by group"),
         subtitle = subtitle_txt, colour = NULL, fill = NULL) +
    theme_classic(base_size = 10) +
    theme(plot.subtitle = element_text(size = 7.5), legend.position = "bottom",
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          axis.line = element_blank())
  flagged_dat <- dat[dat$flag, ]
  if (nrow(flagged_dat) > 0) {
    p_scatter <- p_scatter +
      (if (requireNamespace("ggrepel", quietly = TRUE))
        ggrepel::geom_text_repel(data = flagged_dat, aes(label = sample_id), size = 2.5,
                                 show.legend = FALSE, min.segment.length = 0)
       else geom_text(data = flagged_dat, aes(label = sample_id), size = 2.5,
                      vjust = -1, show.legend = FALSE))
  }

  p_gap <- NULL
  if (!is.null(gap_curve)) {
    gap_curve$x_l <- gap_curve$x_c + x_mean
    gap_curve$or <- exp(gap_curve$estimate)
    gap_curve$or_lo <- exp(gap_curve$lower.CL)
    gap_curve$or_hi <- exp(gap_curve$upper.CL)
    xax2 <- .tbc_logit_axis(range(gap_curve$x_l))
    p_gap <- ggplot(gap_curve, aes(x_l, or)) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
      geom_ribbon(aes(ymin = or_lo, ymax = or_hi), fill = "grey60", alpha = 0.3) +
      geom_line(linewidth = 0.9) +
      geom_rug(data = dat, aes(x = x_l, colour = group), inherit.aes = FALSE, sides = "b") +
      scale_colour_manual(values = setNames(cols, c("control", "disease")), guide = "none") +
      scale_x_continuous(breaks = xax2$breaks, labels = xax2$labels) +
      scale_y_log10() +
      labs(x = paste0(predictor_name, " (% of ", predictor_lineage, ")"),
           y = paste0("Odds ratio, control vs disease\n(", outcome_name, ")"),
           title = paste0("Group gap across ", predictor_name, " levels"),
           subtitle = "Above 1 = higher in control. Shown over the range both groups cover.") +
      theme_classic(base_size = 10) +
      theme(plot.subtitle = element_text(size = 7.5),
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
            axis.line = element_blank())
  }

  p_combined <- if (!is.null(p_gap) && requireNamespace("patchwork", quietly = TRUE))
    patchwork::wrap_plots(p_scatter, p_gap, nrow = 1, widths = c(1.35, 1)) else p_scatter

  # ---------------------------------------------------------------------------
  # 5. Results paragraph
  # ---------------------------------------------------------------------------
  P <- predictor_name; O <- outcome_name
  assoc <- function(slope, p) {
    dir <- if (slope > 0) "positive" else "negative"
    if (p < 0.05) paste0("a significant ", dir, " association")
    else if (p < 0.10) paste0("a borderline ", dir, " association")
    else "no clear association"
  }
  sl_txt <- function(i) sprintf("slope %.2f, 95%% CI %.2f to %.2f, %s",
                                s$slope[i], s$lower.CL[i], s$upper.CL[i], .tbc_fmt_p(s$p.value[i]))

  g0 <- main$gap
  or0 <- exp(g0$estimate); or0_lo <- exp(g0$lower.CL); or0_hi <- exp(g0$upper.CL)
  if (g0$estimate >= 0) {
    gap_dir <- "higher in control than in disease"
    or_txt <- sprintf("odds ratio %.2f, 95%% CI %.2f to %.2f", or0, or0_lo, or0_hi)
  } else {
    gap_dir <- "higher in disease than in control"
    or_txt <- sprintf("odds ratio %.2f, 95%% CI %.2f to %.2f", 1 / or0, 1 / or0_hi, 1 / or0_lo)
  }

  int_word <- if (main$int_p < 0.05) "differed significantly between groups"
              else if (main$int_p < 0.10) "differed between groups at a borderline level"
              else "did not differ significantly between groups"

  gap_shape <- if (main$int_p >= 0.10) {
    sprintf("There was no clear evidence that this group gap depended on %s level.", P)
  } else if (sd_row$estimate > 0) {
    sprintf("The gap was larger at lower %s levels and narrowed as %s increased, which is the pattern expected if reduced %s accompanies the %s deficit in disease.", P, P, P, O)
  } else {
    sprintf("The gap was larger at higher %s levels and narrowed as %s decreased, which is the opposite of a %s-linked deficit.", P, P, P)
  }

  expl <- if (is.na(pct_change)) "" else {
    magnitude <- if (abs(pct_change) < 10) "barely changed"
                 else if (pct_change > 0) sprintf("shrank by %.0f%%", pct_change)
                 else sprintf("grew by %.0f%%", abs(pct_change))
    sprintf(" Adjusting for %s %s the disease-versus-control difference in %s (logit %.2f to %.2f), so %s abundance %s of the group difference in this dataset.",
            P, magnitude, O, mediation$disease_minus_control[1], mediation$disease_minus_control[2], P,
            if (!is.na(pct_change) && pct_change >= 25) "accounts for part" else "accounts for little")
  }

  sp <- spearman
  sp_txt <- sprintf("Spearman correlations were rho = %.2f (bootstrap 95%% CI %.2f to %.2f, n = %d) in control and rho = %.2f (%.2f to %.2f, n = %d) in disease.",
                    sp$rho[1], sp$lo[1], sp$hi[1], sp$n[1], sp$rho[2], sp$lo[2], sp$hi[2], sp$n[2])

  sens_s <- sens$slopes
  sens_txt <- sprintf("Removing the most influential sample (%s, Cook's D = %.2f) gave a disease slope of %.2f (%s) and an interaction %s, compared with %.2f and %s with all samples.",
                      dat$sample_id[top_i], cd[top_i], sens_s$slope[2], .tbc_fmt_p(sens_s$p.value[2]),
                      .tbc_fmt_p(sens$int_p), s$slope[2], .tbc_fmt_p(main$int_p))

  drop_txt <- if (length(dropped) > 0)
    sprintf("; %d sample(s) with fewer than %d cells in either lineage were excluded", length(dropped), min_cells) else ""

  paragraph <- paste0(
    sprintf("Using one value per sample (n = %d: %d control, %d disease%s), %s was expressed as a fraction of %s and %s as a fraction of %s, each on the logit scale. ",
            nrow(dat), n_c, n_d, drop_txt, P, predictor_lineage, O, outcome_lineage),
    sprintf("In control samples there was %s between %s and %s (%s). ", assoc(s$slope[1], s$p.value[1]), P, O, sl_txt(1)),
    sprintf("In disease samples there was %s (%s). ", assoc(s$slope[2], s$p.value[2]), sl_txt(2)),
    sprintf("The slopes %s (disease minus control slope difference %.2f, 95%% CI %.2f to %.2f; F-test %s; permutation test %s). ",
            int_word, sd_row$estimate, sd_row$lower.CL, sd_row$upper.CL, .tbc_fmt_p(main$int_p), .tbc_fmt_p(perm_p)),
    sprintf("At the average %s level, %s was %s (%s, %s). ", P, O, gap_dir, or_txt, .tbc_fmt_p(g0$p.value)),
    gap_shape, expl, " ",
    sp_txt, " ", sens_txt, " ",
    "These are observational, per-sample proportions, so the results show association rather than causation. ",
    "The p-values are not adjusted for multiple testing (for example if both Tfh and naive CD4 T cells are examined), ",
    "and confounders such as age, treatment, batch, and tissue could influence both populations."
  )

  # ---------------------------------------------------------------------------
  # 6. Output
  # ---------------------------------------------------------------------------
  tables <- list(
    per_sample = df[, c("sample_id", "group", covariates, "n_pred", "n_pred_den", "pred_frac",
                        "n_out", "n_out_den", "out_frac", "x_l", "y_l")],
    group_summary = group_summary,
    slopes = main$slopes,
    slope_difference_disease_minus_control = main$slope_diff,
    gap_at_mean_control_minus_disease = main$gap,
    gap_at_levels = gap_at,
    interaction_tests = data.frame(test = c("F-test (nested models)", "Permutation (Freedman-Lane)"),
                                   p = c(main$int_p, perm_p)),
    spearman = spearman,
    sensitivity_drop_top_cooks = list(sample_removed = dat$sample_id[top_i], cooks_d = cd[top_i],
                                      interaction_p = sens$int_p, slopes = sens$slopes),
    explains_group_difference = mediation,
    influential_samples = data.frame(sample_id = dat$sample_id, cooks_d = cd)[order(-cd), ][1:min(5, nrow(dat)), ],
    dropped_samples = dropped
  )

  cat("\n================ ", test_name, " ================\n", sep = "")
  cat("n =", nrow(dat), "(control", n_c, ", disease", n_d, ")\n")
  if (length(dropped) > 0) cat("Dropped (low cells):", paste(dropped, collapse = ", "), "\n")
  cat("\n-- Slopes (logit outcome per logit predictor) --\n");               print(main$slopes, digits = 3, row.names = FALSE)
  cat("\n-- Slope difference (disease - control) --\n");                     print(main$slope_diff, digits = 3, row.names = FALSE)
  cat("\n-- Interaction p: F-test", signif(main$int_p, 3), "| permutation", signif(perm_p, 3), "\n")
  cat("\n-- Group gap (control - disease) at mean predictor --\n");          print(main$gap, digits = 3, row.names = FALSE)
  cat("\n-- Group gap at -1 SD / mean / +1 SD --\n");
  print(gap_at[, c("level", "estimate", "lower.CL", "upper.CL", "p.value", "odds_ratio_ctrl_vs_dis", "within_shared_range")], digits = 3, row.names = FALSE)
  cat("\n-- Spearman --\n");                                                print(spearman, digits = 3, row.names = FALSE)
  cat("\n-- Does the predictor explain the group difference? --\n");         print(mediation, digits = 3, row.names = FALSE)
  cat("\n-- Top influential samples --\n");                                  print(tables$influential_samples, digits = 3, row.names = FALSE)
  cat("\n-- Paragraph --\n", strwrap(paragraph, width = 100), sep = "\n")
  cat("\n")

  if (save) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    pre <- file.path(out_dir, test_name)
    w <- if (!is.null(p_gap)) 11 else 5.5
    ggsave(paste0(pre, "__coupling_plot.pdf"), p_combined, width = w, height = 5)
    ggsave(paste0(pre, "__coupling_plot.png"), p_combined, width = w, height = 5, dpi = 300)
    wt <- function(x, nm) write.table(x, paste0(pre, "__", nm, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    wt(tables$per_sample, "per_sample_table")
    wt(tables$slopes, "slopes")
    wt(tables$slope_difference_disease_minus_control, "slope_difference")
    wt(tables$gap_at_levels, "group_gap_at_levels")
    wt(tables$spearman, "spearman")
    wt(tables$explains_group_difference, "explains_group_difference")
    writeLines(strwrap(paragraph, width = 100), paste0(pre, "__results_paragraph.txt"))
    capture.output(summary(fit), file = paste0(pre, "__lm_summary.txt"))
  }

  invisible(list(tables = tables, fit = fit, plot = p_combined,
                 plot_scatter = p_scatter, plot_gap = p_gap, paragraph = paragraph))
}

# =============================================================================
# EXAMPLE
# =============================================================================
# source("tfh_bcell_coupling.R")
#
# res <- tfh_bcell_coupling(
#   data                  = seurat_obj,
#   sample_col            = "sample_id",
#   group_col             = "group",
#   cell_type_col         = "cell_type",
#   control_level         = "control",
#   disease_level         = "disease",
#   predictor_labels      = "Tfh",
#   predictor_denominator = c("Naive CD4 T", "Tfh", "Th1", "Th2", "Th17", "Treg"),  # all CD4 T labels
#   outcome_labels        = "Switched memory B",
#   outcome_denominator   = c("Naive B", "Switched memory B", "Unswitched memory B"), # all B labels
#   predictor_name        = "Tfh",
#   outcome_name          = "switched memory B",
#   covariates            = NULL,        # e.g. c("age", "sex", "batch")
#   test_name             = "Tfh_vs_SwMemB"
# )
#
# res$plot         # figure
# res$paragraph    # text
# res$tables$slopes
#
# # Same analysis for naive CD4 T cells (then correct across the two predictors):
# res_naive <- tfh_bcell_coupling(..., predictor_labels = "Naive CD4 T",
#                                 predictor_name = "naive CD4 T", test_name = "NaiveCD4_vs_SwMemB")
res <- tfh_bcell_coupling(
  data                  = seurat_obj,
  sample_col            = "sample.name",
  group_col             = "Condition",
  cell_type_col         = "Monaco_celltype_level_4",
  control_level         = "22q11.2DS NP",
  disease_level         = "22q11.2DS SCZ",
  predictor_labels      = "Follicular helper T cells",
  predictor_denominator = c("Naive CD4 T cells", "Th1 cells", "Th1/Th17 cells", "Th17 cells", "Th2 cells", "Terminal effector CD4 T cells", "Follicular helper T cells", "T regulatory cells"),
  outcome_labels        = "Switched memory B cells",
  outcome_denominator   = c("Naive B cells",  "Non-switched memory B cells", "Switched memory B cells", "Exhausted B cells", "Plasmablasts"),
  predictor_name        = "Follicular helper T cells",
  outcome_name          = "Switched memory B cells",
  covariates            = NULL,
  test_name             = "Tfh_vs_SwMemB__22q11.2DS_SCZ__v__22q11.2DS_NP"
)

plot_pdf_and_png(
    res$plot,
    file = paste0("BCELL_ANALYSIS_v3.5", "__", "Tfh_vs_SwMemB__22q11.2DS_SCZ__v__22q11.2DS_NP"),
    width = 12,
    height = 6

)
res$paragraph    # text
res$tables$slopes

# Same analysis for naive CD4 T cells (then correct across the two predictors):
res_naive <- tfh_bcell_coupling(..., predictor_labels = "Naive CD4 T",
                                predictor_name = "naive CD4 T", test_name = "NaiveCD4_vs_SwMemB")