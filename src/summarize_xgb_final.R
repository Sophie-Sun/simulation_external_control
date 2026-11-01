library(dplyr)
library(ggplot2)

# Run from the project root:
#   Rscript src/summarize_xgb_final.R [result_tag] [exclude_dml_extreme|include_dml_extreme] [output_dir] [compare_previous]
# Defaults reproduce xgb_final_preview_no_dml_outlier from the original final run.
# Use include_dml_extreme to retain all estimates as a sensitivity analysis.
# compare_previous additionally requires the archived xgb_1008 result files in data/.

args <- commandArgs(trailingOnly = TRUE)
result_tag <- if (length(args) >= 1) args[[1]] else "xgb_final"
exclusion_mode <- if (length(args) >= 2) args[[2]] else "exclude_dml_extreme"
stopifnot(exclusion_mode %in% c("exclude_dml_extreme", "include_dml_extreme"))
exclude_dml_extreme <- exclusion_mode == "exclude_dml_extreme"
compare_previous <- "compare_previous" %in% args
final_dir <- file.path("data", "xgb_final")
out_dir <- if (length(args) >= 3) args[[3]] else file.path("reports", if (exclude_dml_extreme) {
  paste0(result_tag, "_preview_no_dml_outlier")
} else {
  result_tag
})
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

scenarios <- c("linear", "nonlinear")
final_batches <- c(1, 251)
previous_batch <- 1
final_n_rep <- 500L
previous_n_rep <- 100L
comparison_n_rep <- 100L

method_labels <- c(
  "tmle-superlearner-prescreen" = "TMLE (xgb in g)",
  "tmle-superlearner-prescreen-gnoxgb" = "TMLE (no xgb in g)",
  "dml-superlearner" = "DML",
  "aipw-superlearner" = "AIPW",
  "G-superlearner" = "G-comp",
  "psw-superlearner" = "PSW",
  "oracle" = "Oracle"
)

read_result_batch <- function(path, scenario, batch, version) {
  if (!file.exists(path)) stop("Missing result file: ", path)
  jobs <- readRDS(path)
  is_data <- vapply(jobs, is.data.frame, logical(1))
  if (any(!is_data)) {
    message(path, ": ", sum(!is_data), " failed job result(s) omitted from file")
  }
  bind_rows(jobs[is_data]) %>%
    mutate(
      outcome_scenario = ifelse(scenario == "linear", "Linear", "Nonlinear"),
      result_version = version,
      seed_batch = batch,
      diff_val = as.numeric(diff_val)
    )
}

read_final <- function() {
  bind_rows(lapply(scenarios, function(scenario) {
    bind_rows(lapply(final_batches, function(batch) {
      read_result_batch(
        file.path(final_dir, sprintf("result_latent_%s_%s_%d.rds",
                                     scenario, result_tag, batch)),
        scenario, batch, "Final tuned xgboost"
      )
    }))
  }))
}

read_previous <- function() {
  bind_rows(lapply(scenarios, function(scenario) {
    read_result_batch(
      file.path("data", sprintf("result_latent_%s_xgb_1008_%d.rds",
                                scenario, previous_batch)),
      scenario, previous_batch, "Previous xgboost"
    )
  }))
}

add_replicate_metrics <- function(dat) {
  dat %>%
    mutate(
      bias = est - true_att,
      covered = ifelse(!is.na(lower) & !is.na(upper),
                       lower <= true_att & upper >= true_att, NA),
      reject_null = ifelse(!is.na(lower) & !is.na(upper),
                           lower > 0 | upper < 0, NA)
    )
}

final <- add_replicate_metrics(read_final())

## Audit of extreme DML estimates (|est| > 100) in this result set
dml_extremes <- final %>%
  filter(method == "dml-superlearner", !is.na(est), abs(est) > 100) %>%
  select(outcome_scenario, seed, n1, diff_val, trt_eff, est, true_att, se) %>%
  arrange(outcome_scenario, seed, trt_eff)
write.csv(dml_extremes, file.path(out_dir, "dml_extreme_estimates.csv"),
          row.names = FALSE, na = "")

## Preview only: drop the extreme DML estimates (counted as failed replicates)
if (exclude_dml_extreme) {
  final <- final %>%
    filter(!(method == "dml-superlearner" & !is.na(est) & abs(est) > 100))
  message("PREVIEW: removed ", nrow(dml_extremes), " extreme DML estimate(s)")
}

summarise_results <- function(dat, expected_n) {
  dat %>%
    group_by(outcome_scenario, n1, n0, diff_val, trt_eff, method) %>%
    summarise(
      n_success = sum(!is.na(est)),
      n_total = expected_n,
      failure_pct = 100 * (1 - n_success / expected_n),
      mean_est = if (n_success > 0) mean(est, na.rm = TRUE) else NA_real_,
      mean_bias = if (n_success > 0) mean(bias, na.rm = TRUE) else NA_real_,
      median_bias = if (n_success > 0) median(bias, na.rm = TRUE) else NA_real_,
      pct_bias = if (n_success > 0 && first(true_att) != 0) {
        100 * mean(bias, na.rm = TRUE) / abs(first(true_att))
      } else {
        NA_real_
      },
      rmse = if (n_success > 0) sqrt(mean(bias^2, na.rm = TRUE)) else NA_real_,
      empirical_sd = if (n_success > 1) sd(est, na.rm = TRUE) else NA_real_,
      avg_se = if (any(!is.na(se))) mean(se, na.rm = TRUE) else NA_real_,
      se_sd_ratio = if (n_success > 1 && sd(est, na.rm = TRUE) > 0) {
        mean(se, na.rm = TRUE) / sd(est, na.rm = TRUE)
      } else {
        NA_real_
      },
      n_ci = sum(!is.na(covered)),
      coverage = if (first(method) == "oracle" || !any(!is.na(covered))) {
        NA_real_
      } else {
        mean(covered, na.rm = TRUE)
      },
      type1_error = if (first(true_att) == 0 && any(!is.na(reject_null))) {
        mean(reject_null, na.rm = TRUE)
      } else {
        NA_real_
      },
      .groups = "drop"
    ) %>%
    mutate(
      imbalance = factor(
        diff_val, levels = c(0, 1, 2),
        labels = c("None (0)", "Moderate (1)", "High (2)")
      ),
      effect = factor(
        trt_eff, levels = c(0, 0.5, 1),
        labels = c("Null (0)", "Moderate (0.5)", "Strong (1.0)")
      ),
      method_label = unname(method_labels[method])
    )
}

final_summary <- summarise_results(final, final_n_rep) %>%
  arrange(outcome_scenario, n1, diff_val, trt_eff, method)
write.csv(final_summary, file.path(out_dir, "simulation_summary.csv"),
          row.names = FALSE, na = "")

if (compare_previous) {
previous <- add_replicate_metrics(read_previous())
previous_summary <- summarise_results(previous, previous_n_rep) %>%
  arrange(outcome_scenario, n1, diff_val, trt_eff, method)
write.csv(previous_summary, file.path(out_dir, "previous_xgb_summary.csv"),
          row.names = FALSE, na = "")

# The older run used diff_val = 0, 0.5, 1.5; only the no-imbalance cells
# match the final design. Compare the shared methods on paired seeds 1-100.
paired <- inner_join(
  final %>%
    filter(diff_val == 0, seed <= comparison_n_rep) %>%
    select(outcome_scenario, seed, n1, trt_eff, method,
           est_new = est, true_att_new = true_att,
           lower_new = lower, upper_new = upper),
  previous %>%
    filter(diff_val == 0, seed <= comparison_n_rep) %>%
    select(outcome_scenario, seed, n1, trt_eff, method,
           est_previous = est, true_att_previous = true_att,
           lower_previous = lower, upper_previous = upper),
  by = c("outcome_scenario", "seed", "n1", "trt_eff", "method")
) %>%
  mutate(
    valid_est_pair = !is.na(est_new) & !is.na(est_previous),
    error_new = est_new - true_att_new,
    error_previous = est_previous - true_att_previous,
    valid_ci_pair = !is.na(lower_new) & !is.na(upper_new) &
      !is.na(lower_previous) & !is.na(upper_previous),
    covered_new = lower_new <= true_att_new & upper_new >= true_att_new,
    covered_previous = lower_previous <= true_att_previous &
      upper_previous >= true_att_previous
  )

comparison_failures <- bind_rows(
  final %>%
    filter(diff_val == 0, seed <= comparison_n_rep) %>%
    group_by(outcome_scenario, n1, trt_eff, method) %>%
    summarise(final_successes = sum(!is.na(est)), .groups = "drop"),
  previous %>%
    filter(diff_val == 0, seed <= comparison_n_rep) %>%
    group_by(outcome_scenario, n1, trt_eff, method) %>%
    summarise(previous_successes = sum(!is.na(est)), .groups = "drop")
) %>%
  group_by(outcome_scenario, n1, trt_eff, method) %>%
  summarise(
    final_successes = sum(final_successes, na.rm = TRUE),
    previous_successes = sum(previous_successes, na.rm = TRUE),
    .groups = "drop"
  )

paired_comparison <- paired %>%
  group_by(outcome_scenario, n1, trt_eff, method) %>%
  summarise(
    n_expected = comparison_n_rep,
    n_paired_rows = n(),
    n_paired_estimates = sum(valid_est_pair),
    previous_mean_bias = if (any(!is.na(error_previous))) {
      mean(error_previous, na.rm = TRUE)
    } else NA_real_,
    final_mean_bias = if (any(!is.na(error_new))) {
      mean(error_new, na.rm = TRUE)
    } else NA_real_,
    delta_mean_bias = final_mean_bias - previous_mean_bias,
    previous_rmse = if (any(!is.na(error_previous))) {
      sqrt(mean(error_previous^2, na.rm = TRUE))
    } else NA_real_,
    final_rmse = if (any(!is.na(error_new))) {
      sqrt(mean(error_new^2, na.rm = TRUE))
    } else NA_real_,
    delta_rmse = final_rmse - previous_rmse,
    n_paired_ci = sum(valid_ci_pair),
    previous_coverage = if (first(method) != "oracle" && any(valid_ci_pair)) {
      mean(covered_previous[valid_ci_pair])
    } else NA_real_,
    final_coverage = if (first(method) != "oracle" && any(valid_ci_pair)) {
      mean(covered_new[valid_ci_pair])
    } else NA_real_,
    delta_coverage = final_coverage - previous_coverage,
    .groups = "drop"
  ) %>%
  left_join(comparison_failures,
            by = c("outcome_scenario", "n1", "trt_eff", "method")) %>%
  mutate(
    previous_failure_pct = 100 * (1 - previous_successes / comparison_n_rep),
    final_failure_pct = 100 * (1 - final_successes / comparison_n_rep)
  ) %>%
  mutate(
    effect = factor(trt_eff, levels = c(0, 0.5, 1),
                    labels = c("Null (0)", "Moderate (0.5)", "Strong (1.0)")),
    method_label = unname(method_labels[method])
  ) %>%
  arrange(outcome_scenario, n1, trt_eff, method)
write.csv(paired_comparison,
          file.path(out_dir, "paired_comparison_diff0_seeds1-100.csv"),
          row.names = FALSE, na = "")
paired_overview <- paired_comparison %>%
  group_by(outcome_scenario, method, method_label) %>%
  summarise(
    design_cells = n(),
    paired_estimates = sum(n_paired_estimates),
    previous_failure_pct = mean(previous_failure_pct, na.rm = TRUE),
    final_failure_pct = mean(final_failure_pct, na.rm = TRUE),
    previous_mean_bias = mean(previous_mean_bias, na.rm = TRUE),
    final_mean_bias = mean(final_mean_bias, na.rm = TRUE),
    previous_rmse = mean(previous_rmse, na.rm = TRUE),
    final_rmse = mean(final_rmse, na.rm = TRUE),
    delta_rmse = mean(delta_rmse, na.rm = TRUE),
    previous_coverage = mean(previous_coverage, na.rm = TRUE),
    final_coverage = mean(final_coverage, na.rm = TRUE),
    delta_coverage = mean(delta_coverage, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(outcome_scenario, method)
write.csv(paired_overview,
          file.path(out_dir, "paired_comparison_overview_diff0.csv"),
          row.names = FALSE, na = "")
}

# Separate comparison of the two final TMLE g-model libraries, paired on seed
# and design cell. This isolates the effect of omitting xgboost from g.
tmle_keys <- c("outcome_scenario", "seed", "n1", "diff_val", "trt_eff")
tmle_xgb_in_g <- final %>%
  filter(diff_val %in% c(0, 1, 2),
         method == "tmle-superlearner-prescreen") %>%
  select(all_of(tmle_keys), est, true_att, lower, upper) %>%
  rename(est_xgb_in_g = est, true_att_xgb_in_g = true_att,
         lower_xgb_in_g = lower, upper_xgb_in_g = upper)
tmle_no_xgb_in_g <- final %>%
  filter(diff_val %in% c(0, 1, 2),
         method == "tmle-superlearner-prescreen-gnoxgb") %>%
  select(all_of(tmle_keys), est, true_att, lower, upper) %>%
  rename(est_no_xgb_in_g = est, true_att_no_xgb_in_g = true_att,
         lower_no_xgb_in_g = lower, upper_no_xgb_in_g = upper)

tmle_comparison <- full_join(tmle_xgb_in_g, tmle_no_xgb_in_g,
                             by = tmle_keys) %>%
  mutate(
    paired_est = !is.na(est_xgb_in_g) & !is.na(est_no_xgb_in_g),
    error_xgb_in_g = est_xgb_in_g - true_att_xgb_in_g,
    error_no_xgb_in_g = est_no_xgb_in_g - true_att_no_xgb_in_g,
    paired_ci = !is.na(lower_xgb_in_g) & !is.na(upper_xgb_in_g) &
      !is.na(lower_no_xgb_in_g) & !is.na(upper_no_xgb_in_g),
    cover_xgb_in_g = lower_xgb_in_g <= true_att_xgb_in_g &
      upper_xgb_in_g >= true_att_xgb_in_g,
    cover_no_xgb_in_g = lower_no_xgb_in_g <= true_att_no_xgb_in_g &
      upper_no_xgb_in_g >= true_att_no_xgb_in_g
  ) %>%
  group_by(outcome_scenario, n1, diff_val, trt_eff) %>%
  summarise(
    n_paired = sum(paired_est),
    rmse_xgb_in_g = if (any(paired_est)) {
      sqrt(mean(error_xgb_in_g[paired_est]^2))
    } else NA_real_,
    rmse_no_xgb_in_g = if (any(paired_est)) {
      sqrt(mean(error_no_xgb_in_g[paired_est]^2))
    } else NA_real_,
    delta_rmse_no_xgb_minus_xgb = rmse_no_xgb_in_g - rmse_xgb_in_g,
    mean_estimate_difference_no_xgb_minus_xgb = if (any(paired_est)) {
      mean(est_no_xgb_in_g[paired_est] - est_xgb_in_g[paired_est])
    } else NA_real_,
    n_paired_ci = sum(paired_ci),
    coverage_xgb_in_g = if (any(paired_ci)) {
      mean(cover_xgb_in_g[paired_ci])
    } else NA_real_,
    coverage_no_xgb_in_g = if (any(paired_ci)) {
      mean(cover_no_xgb_in_g[paired_ci])
    } else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(outcome_scenario, n1, diff_val, trt_eff)
write.csv(tmle_comparison,
          file.path(out_dir, "paired_tmle_g_library_comparison.csv"),
          row.names = FALSE, na = "")

plot_colors <- c(
  "TMLE (xgb in g)" = "#0072B2",
  "TMLE (no xgb in g)" = "#56B4E9",
  "DML" = "#D55E00", "AIPW" = "#009E73",
  "G-comp" = "#CC79A7", "PSW" = "#E69F00", "Oracle" = "#000000"
)
plot_linetypes <- c(
  "TMLE (xgb in g)" = "solid",
  "TMLE (no xgb in g)" = "dashed",
  "DML" = "dotdash", "AIPW" = "longdash",
  "G-comp" = "twodash", "PSW" = "dotted", "Oracle" = "12345678"
)

plot_metric <- function(dat, scenario, metric, y_label, reference = NULL,
                        name = metric, include_oracle = TRUE) {
  pdat <- dat %>%
    filter(outcome_scenario == scenario, !is.na(.data[[metric]]))
  if (!include_oracle) pdat <- filter(pdat, method != "oracle")
  p <- ggplot(pdat, aes(x = n1, y = .data[[metric]], color = method_label,
                        linetype = method_label, group = method_label)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.5) +
    facet_grid(effect ~ imbalance) +
    scale_x_continuous(breaks = c(20, 40, 60, 100)) +
    scale_color_manual(values = plot_colors, drop = FALSE) +
    scale_linetype_manual(values = plot_linetypes, drop = FALSE) +
    labs(x = "Number of treated subjects", y = y_label, color = "Method",
         linetype = "Method") +
    theme_bw(base_size = 14) +
    theme(legend.position = "bottom", legend.key.width = unit(1.5, "cm"))
  if (!is.null(reference)) {
    p <- p + geom_hline(yintercept = reference, linetype = "dashed",
                        color = "grey45")
  }
  ggsave(file.path(out_dir, sprintf("%s_%s.pdf", name, tolower(scenario))),
         p, width = 13, height = 9, units = "in")
}

for (scenario in c("Linear", "Nonlinear")) {
  plot_metric(final_summary, scenario, "rmse", "RMSE")
  plot_metric(final_summary, scenario, "mean_bias", "Mean bias", 0)
  plot_metric(final_summary, scenario, "coverage", "95% CI coverage", 0.95,
              include_oracle = FALSE)
  plot_metric(final_summary, scenario, "avg_se", "Average estimated SE")
  plot_metric(final_summary, scenario, "se_sd_ratio",
              "Average estimated SE / empirical SD", 1)
  plot_metric(final_summary, scenario, "failure_pct", "Failed estimates (%)")
  plot_metric(
    final_summary %>% filter(trt_eff == 0),
    scenario, "type1_error", "Type I error", 0.05,
    name = "type1_error", include_oracle = FALSE
  )
}

cat("Wrote final summaries and figures to ", out_dir, "\n", sep = "")
if (compare_previous) cat("Paired prior-vs-final comparison uses diff_val = 0 and seeds 1-100 only.\n")
