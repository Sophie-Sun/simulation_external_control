library(dplyr)
library(ggplot2)

# Paired comparison: same seeds => identical simulated datasets (set.seed(12345 + seed) in one_sim)
seeds <- 1:100
diff_vals <- c(0, 0.5, 1.5)
out_dir <- file.path("reports", "xgboost")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_rds_df <- function(f) {
  res <- readRDS(f)
  bind_rows(res[vapply(res, is.data.frame, logical(1))])
}

read_scenario <- function(scenario) {
  ranger_files <- file.path("data", c(
    paste0("result_latent_", scenario, "_0930_1.rds"),
    paste0("result_latent_", scenario, "_highimb_0930_1.rds")
  ))
  xgb_file <- file.path("data", paste0("result_latent_", scenario, "_xgb_1008_1.rds"))
  bind_rows(
    bind_rows(lapply(ranger_files, read_rds_df)) %>% mutate(learner = "ranger"),
    read_rds_df(xgb_file) %>% mutate(learner = "xgboost")
  ) %>%
    mutate(outcome_scenario = tools::toTitleCase(scenario))
}

result <- bind_rows(read_scenario("linear"), read_scenario("nonlinear")) %>%
  filter(seed %in% seeds, diff_val %in% diff_vals) %>%
  mutate(
    imbalance = factor(diff_val, levels = diff_vals,
                       labels = c("Imbalance: None (0)", "Imbalance: Moderate (0.5)",
                                  "Imbalance: High (1.5)")),
    effect = factor(trt_eff, levels = c(0, 0.5, 1),
                    labels = c("Null (0)", "Moderate (0.5)", "Strong (1.0)")),
    method = factor(method,
                    levels = c("tmle-superlearner-prescreen", "dml-superlearner",
                               "aipw-superlearner", "G-superlearner",
                               "psw-superlearner", "oracle"),
                    labels = c("TMLE", "DML", "AIPW", "G-comp", "PSW", "Oracle")),
    learner = factor(learner, levels = c("ranger", "xgboost"))
  )

comparison <- result %>%
  group_by(outcome_scenario, n1, imbalance, effect, method, learner) %>%
  summarise(
    n_success = sum(!is.na(est)),
    mean_bias = mean(est - true_att, na.rm = TRUE),
    rmse = sqrt(mean((est - true_att)^2, na.rm = TRUE)),
    empirical_sd = sd(est, na.rm = TRUE),
    se_sd_ratio = mean(se, na.rm = TRUE) / empirical_sd,
    coverage = if (first(method) == "Oracle") NA_real_ else
      mean(lower <= true_att & upper >= true_att, na.rm = TRUE),
    type1_error = if (first(method) != "Oracle" && first(true_att) == 0)
      mean(lower > 0 | upper < 0, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )

write.csv(
  comparison %>% mutate(across(where(is.double), ~ round(.x, 3))),
  file.path(out_dir, "compare_ranger_xgb_summary.csv"),
  row.names = FALSE
)

method_colors <- c(
  "TMLE" = "#0072B2", "DML" = "#D55E00", "AIPW" = "#009E73",
  "G-comp" = "#CC79A7", "PSW" = "#E69F00", "Oracle" = "#000000"
)

plot_compare <- function(metric, ylab, ref = NULL, scenario) {
  dat <- comparison %>%
    filter(outcome_scenario == scenario, !is.na(.data[[metric]]))
  ggplot(dat, aes(x = n1, y = .data[[metric]], color = method,
                  linetype = learner, shape = learner,
                  group = interaction(method, learner))) +
    { if (!is.null(ref)) geom_hline(yintercept = ref, color = "grey50") } +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    facet_grid(effect ~ imbalance) +
    scale_x_continuous(breaks = c(20, 40, 60, 100)) +
    scale_color_manual(values = method_colors) +
    scale_linetype_manual(values = c(ranger = "dashed", xgboost = "solid")) +
    labs(x = "Number of treated subjects", y = ylab, color = "Method",
         linetype = "Learner", shape = "Learner",
         title = paste0(scenario, " outcome model: ranger vs xgboost (seeds 1-", max(seeds), ")")) +
    theme_bw(base_size = 17) +
    theme(strip.text = element_text(size = 15), legend.position = "bottom")
}

metrics <- list(
  rmse = list(ylab = "RMSE", ref = NULL),
  mean_bias = list(ylab = "Mean bias", ref = 0),
  coverage = list(ylab = "95% CI coverage", ref = 0.95),
  se_sd_ratio = list(ylab = "Average estimated SE / empirical SD", ref = 1)
)

for (scenario in c("Linear", "Nonlinear")) {
  for (m in names(metrics)) {
    ggsave(
      file.path(out_dir, sprintf("compare_%s_%s.pdf", m, tolower(scenario))),
      plot_compare(m, metrics[[m]]$ylab, metrics[[m]]$ref, scenario),
      width = 14, height = 9, units = "in"
    )
  }
}
