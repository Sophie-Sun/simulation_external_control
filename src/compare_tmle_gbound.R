library(dplyr)
library(ggplot2)

# Compare TMLE with gbound = 1e-12 against the earlier runs, which used
# the tmle package default propensity-score bound. Run from the project root.

tmle_method <- "tmle-superlearner-prescreen"
seeds_new <- 1:100
diff_keep <- c(0, 0.5, 1.5)
# "ranger" = original ensembles; "xgb" = xgboost ensembles
learner_set <- "xgb"

tmle_files <- if (learner_set == "xgb") {
  list(
    linear_default = "result_latent_linear_xgb_tmle_defaultgbound_1011_1.rds",
    linear_gbound = "result_latent_linear_xgb_1008_1.rds",
    nonlinear_default = "result_latent_nonlinear_xgb_tmle_defaultgbound_1011_1.rds",
    nonlinear_gbound = "result_latent_nonlinear_xgb_1008_1.rds"
  )
} else {
  list(
    linear_default = c("result_latent_linear_0930_1.rds", "result_latent_linear_highimb_0930_1.rds"),
    linear_gbound = "result_latent_linear_tmle_0930.rds",
    nonlinear_default = c("result_latent_nonlinear_0930_1.rds", "result_latent_nonlinear_highimb_0930_1.rds"),
    nonlinear_gbound = "result_latent_nonlinear_tmle_0930.rds"
  )
}

read_rds_rows <- function(file) {
  res <- readRDS(file)
  is_df <- vapply(res, is.data.frame, logical(1))
  if (any(!is_df)) message(file, ": dropping ", sum(!is_df), " failed job(s)")
  bind_rows(res[is_df])
}

read_tmle <- function(files, scenario, bound) {
  bind_rows(lapply(file.path("data", files), read_rds_rows)) %>%
    filter(method == tmle_method) %>%
    mutate(diff_val = as.numeric(diff_val)) %>%
    filter(seed %in% seeds_new, diff_val %in% diff_keep) %>%
    transmute(scenario, bound, n1, diff_val, trt_eff, seed,
              true_att, est, se, lower, upper)
}

tmle_all <- bind_rows(
  read_tmle(tmle_files$linear_default, "Scenario 1", "Default bound"),
  read_tmle(tmle_files$linear_gbound, "Scenario 1", "gbound = 1e-12"),
  read_tmle(tmle_files$nonlinear_default, "Scenario 2", "Default bound"),
  read_tmle(tmle_files$nonlinear_gbound, "Scenario 2", "gbound = 1e-12")
) %>%
  mutate(
    bound = factor(bound, levels = c("Default bound", "gbound = 1e-12")),
    imbalance = factor(diff_val, levels = diff_keep,
                       labels = c("Imbalance: None (0)", "Imbalance: Moderate (0.5)",
                                  "Imbalance: High (1.5)")),
    effect = factor(trt_eff, levels = c(0, 0.5, 1),
                    labels = c("Null (0)", "Moderate (0.5)", "Strong (1.0)")),
    covered = lower <= true_att & upper >= true_att,
    reject_null = lower > 0 | upper < 0
  )

# ------------------------------------------------------------
# Cell-level performance for each bound
# ------------------------------------------------------------

tmle_summary <- tmle_all %>%
  group_by(scenario, bound, n1, diff_val, imbalance, trt_eff, effect) %>%
  summarise(
    n_total = n(),
    n_success = sum(!is.na(est)),
    mean_bias = mean(est - true_att, na.rm = TRUE),
    rmse = sqrt(mean((est - true_att)^2, na.rm = TRUE)),
    empirical_sd = sd(est, na.rm = TRUE),
    avg_se = mean(se, na.rm = TRUE),
    se_sd_ratio = avg_se / empirical_sd,
    coverage = mean(covered, na.rm = TRUE),
    type1_error = if (first(trt_eff) == 0) mean(reject_null, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )

# Overall averages by scenario, imbalance and bound
tmle_overview <- tmle_summary %>%
  group_by(scenario, imbalance, bound) %>%
  summarise(
    across(c(mean_bias, rmse, se_sd_ratio, coverage), mean),
    type1_error = mean(type1_error, na.rm = TRUE),
    .groups = "drop"
  )
print(tmle_overview, n = Inf, width = Inf)

# ------------------------------------------------------------
# Paired comparison on identical simulated datasets (same seed)
# ------------------------------------------------------------

pair_keys <- c("scenario", "n1", "diff_val", "imbalance", "trt_eff", "effect", "seed")

tmle_paired <- inner_join(
  tmle_all %>% filter(bound == "Default bound") %>%
    select(all_of(pair_keys), est_default = est, se_default = se),
  tmle_all %>% filter(bound == "gbound = 1e-12") %>%
    select(all_of(pair_keys), est_gbound = est, se_gbound = se),
  by = pair_keys
) %>%
  filter(!is.na(est_default), !is.na(est_gbound))

paired_summary <- tmle_paired %>%
  group_by(scenario, imbalance) %>%
  summarise(
    n_pairs = n(),
    mean_est_diff = mean(est_gbound - est_default),
    mean_abs_est_diff = mean(abs(est_gbound - est_default)),
    max_abs_est_diff = max(abs(est_gbound - est_default)),
    cor_est = cor(est_gbound, est_default),
    se_ratio_gbound_default = mean(se_gbound) / mean(se_default),
    .groups = "drop"
  )
print(paired_summary, width = Inf)

# ------------------------------------------------------------
# Figures and tables
# ------------------------------------------------------------

bound_scales <- list(
  scale_color_manual(values = c("Default bound" = "#000000", "gbound = 1e-12" = "#0072B2")),
  scale_linetype_manual(values = c("Default bound" = "solid", "gbound = 1e-12" = "dashed"))
)

plot_metric <- function(metric, ylab, ref = NULL, data = tmle_summary) {
  p <- ggplot(data, aes(x = n1, y = .data[[metric]], color = bound,
                        linetype = bound, group = bound)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    facet_grid(scenario + effect ~ imbalance) +
    scale_x_continuous(breaks = c(20, 40, 60, 100)) +
    labs(x = "Number of treated subjects", y = ylab, color = NULL, linetype = NULL) +
    theme_bw(base_size = 14) +
    bound_scales +
    theme(legend.position = "bottom")
  if (!is.null(ref)) p <- p + geom_hline(yintercept = ref, linetype = "dotted")
  p
}

comparison_plots <- list(
  "tmle_gbound_bias.pdf" = plot_metric("mean_bias", "Mean bias", 0),
  "tmle_gbound_rmse.pdf" = plot_metric("rmse", "RMSE"),
  "tmle_gbound_coverage.pdf" = plot_metric("coverage", "95% CI coverage", 0.95),
  "tmle_gbound_se_ratio.pdf" = plot_metric("se_sd_ratio", "Average estimated SE / empirical SD", 1),
  "tmle_gbound_type1.pdf" = plot_metric("type1_error", "Type I error", 0.05,
                                        data = filter(tmle_summary, trt_eff == 0))
)

p_paired <- ggplot(tmle_paired, aes(x = est_default, y = est_gbound)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.3, size = 0.8) +
  facet_grid(scenario ~ imbalance) +
  labs(x = "TMLE estimate, default bound", y = "TMLE estimate, gbound = 1e-12") +
  theme_bw(base_size = 14)
comparison_plots[["tmle_gbound_paired_estimates.pdf"]] <- p_paired

out_dir <- if (learner_set == "xgb") file.path("reports", "xgboost", "tmle_gbound") else file.path("reports", "tmle_gbound")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
for (f in names(comparison_plots)) {
  ggsave(file.path(out_dir, f), comparison_plots[[f]], width = 12, height = 10, units = "in")
}
write.csv(tmle_summary, file.path(out_dir, "tmle_gbound_cell_summary.csv"), row.names = FALSE)
write.csv(tmle_overview, file.path(out_dir, "tmle_gbound_overview.csv"), row.names = FALSE)
write.csv(paired_summary, file.path(out_dir, "tmle_gbound_paired_summary.csv"), row.names = FALSE)
