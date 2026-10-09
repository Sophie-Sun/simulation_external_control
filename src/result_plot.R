library(dplyr)
library(ggplot2)
# library(tidyr)

method_colors <- c(
  "TMLE" = "#0072B2", "DML" = "#D55E00", "AIPW" = "#009E73",
  "G-comp" = "#CC79A7", "PSW" = "#E69F00", "Oracle" = "#000000"
)
method_linetypes <- c(
  "TMLE" = "solid", "DML" = "dashed", "AIPW" = "dotted",
  "G-comp" = "dotdash", "PSW" = "longdash", "Oracle" = "solid"
)
method_scales <- list(
  scale_color_manual(values = method_colors),
  scale_linetype_manual(values = method_linetypes)
)
plot_theme <- theme_bw(base_size = 17) +
  theme(strip.text = element_text(size = 15))

# ============================================================
# 1. READ AND COMBINE LINEAR + NONLINEAR RESULTS
# ============================================================

# "ranger" = original manuscript results; "xgb" = rerun with xgboost replacing ranger
learner_set <- "xgb"

seed_starts <- c(1, 101, 301)
highimb_seed_starts <- c(1, 251)
xgb_seed_starts <- c(1)

read_results <- function(scenario) {
  if (learner_set == "xgb") {
    files <- file.path(
      "data",
      paste0("result_latent_", scenario, "_xgb_1008_", xgb_seed_starts, ".rds")
    )
    batch <- paste0("xgb_", xgb_seed_starts)
  } else {
    files <- file.path(
      "data",
      c(
        paste0("result_latent_", scenario, "_0930_", seed_starts, ".rds"),
        paste0("result_latent_", scenario, "_highimb_0930_", highimb_seed_starts, ".rds")
      )
    )
    batch <- c(as.character(seed_starts), paste0("highimb_", highimb_seed_starts))
  }
  if (any(!file.exists(files))) {
    stop("Missing result file(s): ", paste(files[!file.exists(files)], collapse = ", "))
  }
  bind_rows(lapply(seq_along(files), function(i) {
    res <- readRDS(files[i])
    # Failed clustermq jobs come back as error objects rather than data frames
    is_df <- vapply(res, is.data.frame, logical(1))
    if (any(!is_df)) {
      message(files[i], ": dropping ", sum(!is_df), " failed job(s)")
    }
    bind_rows(res[is_df]) %>%
      mutate(seed_batch = batch[i])
  }))
}

linear <- read_results("linear") %>%
  mutate(outcome_scenario = "Linear")

nonlinear <- read_results("nonlinear") %>%
  mutate(outcome_scenario = "Nonlinear")


result <- bind_rows(linear, nonlinear) %>%
  filter(diff_val %in% c(0, 0.5, 1.5))


# ============================================================
# 2. MAKE LABELS MORE READABLE
# ============================================================

result <- result %>%
  mutate(
    outcome_scenario = factor(
      outcome_scenario,
      levels = c("Linear", "Nonlinear")
    ),
    
    # Labels for latent-shift scenarios
    diff_val = as.numeric(diff_val),
    imbalance = case_when(
      diff_val == 0    ~ "Imbalance: None (0)",
      diff_val == 0.5  ~ "Imbalance: Moderate (0.5)",
      diff_val == 1.5  ~ "Imbalance: High (1.5)",
      TRUE ~ as.character(diff_val)
    ),
    
    imbalance = factor(
      imbalance,
      levels = c(
        "Imbalance: None (0)",
        "Imbalance: Moderate (0.5)",
        "Imbalance: High (1.5)"
      )
    ),
    
    # Labels for treatment-effect scenarios
    effect = case_when(
      trt_eff == 0   ~ "Null (0)",
      trt_eff == 0.5 ~ "Moderate (0.5)",
      trt_eff == 1   ~ "Strong (1.0)",
      TRUE ~ as.character(trt_eff)
    ),
    
    effect = factor(
      effect,
      levels = c(
        "Null (0)",
        "Moderate (0.5)",
        "Strong (1.0)"
      )
    ),
    method = factor(method,
                    levels = c("tmle-superlearner-prescreen",
                               "dml-superlearner",
                               "aipw-superlearner", 
                               "G-superlearner",
                               "psw-superlearner", 
                               "oracle"),
                    labels = c("TMLE", "DML", "AIPW", "G-comp", "PSW", "Oracle"))
  )


# ============================================================
# 3. CREATE REPLICATE-LEVEL PERFORMANCE VARIABLES
# ============================================================

result <- result %>%
  mutate(
    # Estimation error for each replicate
    bias = est - true_att,
    
    # Percent bias.
    # Undefined when the true treatment effect is zero.
    pct_bias_rep = if_else(
      true_att != 0,
      100 * (est - true_att) / abs(true_att),
      NA_real_
    ),
    
    # Does the 95% CI contain the true ATT?
    covered =
      lower <= true_att &
      upper >= true_att,
    
    # Reject H0: ATT = 0?
    # This becomes Type I error when true ATT = 0.
    reject_null =
      lower > 0 |
      upper < 0
  )


# ============================================================
# 4. SUMMARIZE ACROSS SIMULATION REPLICATES
# ============================================================

result_summary <- result %>%
  
  group_by(
    outcome_scenario,
    n1,
    n0,
    diff_val,
    imbalance,
    trt_eff,
    effect,
    method
  ) %>%
  
  summarise(
    
    # --------------------------------------------
    # Number of successful simulation replicates
    # --------------------------------------------
    
    n_success = sum(!is.na(est)),
    n_total = n(),
    
    failure_pct =
      100 * (1 - n_success / n_total),
    
    
    # --------------------------------------------
    # Point-estimation performance
    # --------------------------------------------
    
    mean_est =
      mean(est, na.rm = TRUE),
    
    mean_bias =
      mean(est - true_att, na.rm = TRUE),
    
    median_bias =
      median(est - true_att, na.rm = TRUE),
    
    
    # Percent bias
    # Not meaningful under true ATT = 0
    pct_bias = if (
      first(true_att) != 0
    ) {
      
      100 *
        mean(
          est - true_att,
          na.rm = TRUE
        ) /
        abs(first(true_att))
      
    } else {
      
      NA_real_
      
    },
    
    
    # Root mean squared error
    rmse =
      sqrt(
        mean(
          (est - true_att)^2,
          na.rm = TRUE
        )
      ),
    
    
    # --------------------------------------------
    # Variability / SE calibration
    # --------------------------------------------
    
    # Actual variability of estimates across
    # simulation replicates
    empirical_sd =
      sd(est, na.rm = TRUE),
    
    # Average model-estimated standard error
    avg_se =
      mean(se, na.rm = TRUE),
    
    # Ideal value is approximately 1
    se_sd_ratio =
      avg_se / empirical_sd,
    
    
    # --------------------------------------------
    # Confidence interval performance
    # --------------------------------------------
    
    coverage =
      if (first(as.character(method)) == "Oracle") NA_real_ else
        mean(covered, na.rm = TRUE),
    
    
    # --------------------------------------------
    # Type I error
    # Only defined under true ATT = 0
    # --------------------------------------------
    
    type1_error = if (
      first(as.character(method)) != "Oracle" && first(true_att) == 0
    ) {
      
      mean(
        reject_null,
        na.rm = TRUE
      )
      
    } else {
      
      NA_real_
      
    },
    
    .groups = "drop"
  )


# ============================================================
# 5. LOOK AT THE SUMMARY DATA
# ============================================================

head(result_summary)

# Check number of successful simulations
result_summary %>%
  dplyr::select(
    outcome_scenario,
    n1,
    imbalance,
    effect,
    method,
    n_success,
    n_total,
    failure_pct
  ) %>%
  arrange(
    outcome_scenario,
    n1,
    imbalance,
    effect,
    method
  )


# ============================================================
# 6. FIGURE 1: RMSE
# ============================================================
#
# Reviewer specifically requested RMSE.
#
# Lower = better.
#
# x-axis:
#   treated sample size
#
# columns:
#   imbalance
#
# rows:
#   treatment effect
#
# Separate plots for linear/nonlinear outcome models.
# ============================================================

p_rmse <- ggplot(
  result_summary,
  aes(
    x = n1,
    y = rmse,
    color = method,
    linetype = method,
    group = method
  )
) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_point(
    size = 1.8
  ) +
  
  facet_grid(
    effect ~ imbalance
  ) +
  
  scale_x_continuous(
    breaks = c(20, 40, 60, 100)
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "RMSE",
    color = "Method",
    linetype = "Method"
  ) +
  
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")


# Linear outcome model
p_rmse_linear <-
  p_rmse %+%
  filter(
    result_summary,
    outcome_scenario == "Linear"
  )


p_rmse_linear


# Nonlinear outcome model
p_rmse_nonlinear <-
  p_rmse %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear"
  )

p_rmse_nonlinear



# ============================================================
# 7. FIGURE 2: MEAN BIAS
# ============================================================
#
# Replaces the old violin plot.
#
# Horizontal line at 0 = unbiased.
# ============================================================

p_bias <- ggplot(
  result_summary,
  aes(
    x = n1,
    y = mean_bias,
    color = method,
    linetype = method,
    group = method
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_point(
    size = 1.8
  ) +
  
  facet_grid(
    effect ~ imbalance
  ) +
  
  scale_x_continuous(
    breaks = c(20, 40, 60, 100)
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "Mean bias",
    color = "Method",
    linetype = "Method"
  ) +
  
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")


# Linear
p_bias_linear <-
  p_bias %+%
  filter(
    result_summary,
    outcome_scenario == "Linear"
  )

p_bias_linear


# Nonlinear
p_bias_nonlinear <-
  p_bias %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear"
  )

p_bias_nonlinear



# ============================================================
# 8. FIGURE 3: 95% CI COVERAGE
# ============================================================
#
# Nominal coverage = 0.95.
#
# Values below 0.95 indicate undercoverage.
# ============================================================

p_coverage <- ggplot(
  result_summary,
  aes(
    x = n1,
    y = coverage,
    color = method,
    linetype = method,
    group = method
  )
) +
  
  geom_hline(
    yintercept = 0.95,
    linetype = "dashed"
  ) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_point(
    size = 1.8
  ) +
  
  facet_grid(
    effect ~ imbalance
  ) +
  
  scale_x_continuous(
    breaks = c(20, 40, 60, 100)
  ) +
  
  expand_limits(
    y = 1
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "95% CI coverage",
    color = "Method",
    linetype = "Method"
  ) +
  
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")


# Linear
p_coverage_linear <-
  p_coverage %+%
  filter(
    result_summary,
    outcome_scenario == "Linear" & method != "Oracle"
  )

p_coverage_linear


# Nonlinear
p_coverage_nonlinear <-
  p_coverage %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear" & method != "Oracle"
  )

p_coverage_nonlinear



# ============================================================
# 9. FIGURE 4: TYPE I ERROR
# ============================================================
#
# Only use the NULL treatment-effect scenario.
#
# Nominal Type I error = 0.05.
#
# This directly addresses Reviewer 1's question about
# whether undercoverage corresponds to inflated Type I error.
# ============================================================

type1_data <- result_summary %>%
  filter(
    trt_eff == 0,
    method != "Oracle"
  )


p_type1 <- ggplot(
  type1_data,
  aes(
    x = n1,
    y = type1_error,
    color = method,
    linetype = method,
    group = method
  )
) +
  
  geom_hline(
    yintercept = 0.05,
    linetype = "dashed"
  ) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_point(
    size = 1.8
  ) +
  
  facet_wrap(
    ~ imbalance,
    nrow = 1
  ) +
  
  scale_x_continuous(
    breaks = c(20, 40, 60, 100)
  ) +
  
  expand_limits(
    y = 0
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "Type I error",
    color = "Method",
    linetype = "Method"
  ) +
  
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")


# Linear
p_type1_linear <-
  p_type1 %+%
  filter(
    type1_data,
    outcome_scenario == "Linear"
  )

p_type1_linear


# Nonlinear
p_type1_nonlinear <-
  p_type1 %+%
  filter(
    type1_data,
    outcome_scenario == "Nonlinear"
  )

p_type1_nonlinear



# ============================================================
# 10. FIGURE 5: STANDARD ERROR CALIBRATION
# ============================================================
#
# Compare:
#
#       average estimated SE
#       --------------------
#          empirical SD
#
# Interpretation:
#
# ratio ~ 1:
#     SE accurately represents actual sampling variability
#
# ratio < 1:
#     SE is underestimated
#     -> may cause undercoverage / inflated Type I error
#
# ratio > 1:
#     SE is conservative
#
# Particularly useful for Reviewer 2's concern about
# interval construction.
# ============================================================

p_se <- ggplot(
  result_summary,
  aes(
    x = n1,
    y = se_sd_ratio,
    color = method,
    group = method,
    linetype = method
  )
) +
  
  geom_hline(
    yintercept = 1,
    linetype = "dashed"
  ) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_point(
    size = 1.8
  ) +
  
  facet_grid(
    effect ~ imbalance
  ) +
  
  scale_x_continuous(
    breaks = c(20, 40, 60, 100)
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "Average estimated SE / empirical SD",
    color = "Method",
    linetype = "Method"
  ) +
  
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")


# Linear
p_se_linear <-
  p_se %+%
  filter(
    result_summary,
    outcome_scenario == "Linear" & method != "Oracle"
  )

p_se_linear


# Nonlinear
p_se_nonlinear <-
  p_se %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear" & method != "Oracle"
  )

p_se_nonlinear



# ============================================================
# 11. FIGURE 6: AVERAGE ESTIMATED STANDARD ERROR
# ============================================================

p_avg_se <- ggplot(
  result_summary %>% filter(method != "Oracle"),
  aes(
    x = n1,
    y = avg_se,
    color = method,
    group = method,
    linetype = method
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  facet_grid(effect ~ imbalance) +
  scale_x_continuous(breaks = c(20, 40, 60, 100)) +
  labs(
    x = "Number of treated subjects",
    y = "Average estimated standard error",
    color = "Method",
    linetype = "Method"
  ) +
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")

p_avg_se_linear <- p_avg_se %+% filter(
  result_summary,
  outcome_scenario == "Linear" & method != "Oracle"
)

p_avg_se_nonlinear <- p_avg_se %+% filter(
  result_summary,
  outcome_scenario == "Nonlinear" & method != "Oracle"
)


# ============================================================
# 12. FIGURE 7: FAILURE / NON-CONVERGENCE RATE
# ============================================================
#
# Especially important for n = 20.
#
# IMPORTANT:
# Before calling this "non-convergence", verify that missing
# estimates really represent estimator failures rather than
# missing bootstrap quantities or output-processing problems.
# ============================================================

p_failure <- ggplot(
  result_summary,
  aes(
    x = n1,
    y = failure_pct,
    color = method,
    linetype = method,
    group = method
  )
) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_point(
    size = 1.8
  ) +
  
  facet_grid(
    effect ~ imbalance
  ) +
  
  scale_x_continuous(
    breaks = c(20, 40, 60, 100)
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "Failure rate (%)",
    color = "Method",
    linetype = "Method"
  ) +
  
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")


# Linear
p_failure_linear <-
  p_failure %+%
  filter(
    result_summary,
    outcome_scenario == "Linear"
  )

p_failure_linear


# Nonlinear
p_failure_nonlinear <-
  p_failure %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear"
  )

p_failure_nonlinear



# ============================================================
# 12. CREATE NUMERICAL TABLE FOR SUPPLEMENT
# ============================================================
#
# This contains essentially all reviewer-requested quantities.
# Percent bias is NA under the null by design.
# ============================================================

supplement_table <- result_summary %>%
  
  select(
    outcome_scenario,
    n1,
    n0,
    imbalance,
    effect,
    method,
    
    n_success,
    n_total,
    failure_pct,
    
    mean_est,
    mean_bias,
    median_bias,
    pct_bias,
    rmse,
    
    empirical_sd,
    avg_se,
    se_sd_ratio,
    
    coverage,
    type1_error
  ) %>%
  
  arrange(
    outcome_scenario,
    effect,
    imbalance,
    n1,
    method
  )


# ============================================================
# 13. OPTIONAL: ROUND FOR DISPLAY/EXPORT
# ============================================================

supplement_table_display <- supplement_table %>%
  
  mutate(
    across(
      c(
        mean_est,
        mean_bias,
        median_bias,
        pct_bias,
        rmse,
        empirical_sd,
        avg_se,
        se_sd_ratio,
        coverage,
        type1_error,
        failure_pct
      ),
      ~ round(.x, 3)
    )
  )


# ============================================================
# 14. SAVE MANUSCRIPT FIGURES AND SUMMARY RESULTS
# ============================================================

percent_bias_data <- result_summary %>%
  filter(!is.na(pct_bias))

p_pct_bias <- ggplot(
  percent_bias_data,
  aes(
    x = n1,
    y = pct_bias,
    color = method,
    linetype = method,
    group = method
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.8) +
  facet_grid(effect ~ imbalance) +
  scale_x_continuous(breaks = c(20, 40, 60, 100)) +
  labs(
    x = "Number of treated subjects",
    y = "Percent bias (%)",
    color = "Method",
    linetype = "Method"
  ) +
  plot_theme +
  method_scales +
  theme(legend.position = "bottom")

percent_bias_linear <- p_pct_bias %+% filter(
  percent_bias_data,
  outcome_scenario == "Linear"
)
percent_bias_nonlinear <- p_pct_bias %+% filter(
  percent_bias_data,
  outcome_scenario == "Nonlinear"
)

output_dirs <- if (learner_set == "xgb") {
  file.path("reports", "xgboost")
} else {
  c(file.path("..", "small_sample_external_control", "figures"), "reports")
}
for (d in output_dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

figure_exports <- list(
  "simulation_rmse_linear.pdf" = p_rmse_linear,
  "simulation_rmse_nonlinear.pdf" = p_rmse_nonlinear,
  "simulation_bias_linear.pdf" = p_bias_linear,
  "simulation_bias_nonlinear.pdf" = p_bias_nonlinear,
  "simulation_percent_bias_linear.pdf" = percent_bias_linear,
  "simulation_percent_bias_nonlinear.pdf" = percent_bias_nonlinear,
  "simulation_coverage_linear.pdf" = p_coverage_linear,
  "simulation_coverage_nonlinear.pdf" = p_coverage_nonlinear,
  "simulation_type1_linear.pdf" = p_type1_linear,
  "simulation_type1_nonlinear.pdf" = p_type1_nonlinear,
  "simulation_se_linear.pdf" = p_se_linear,
  "simulation_se_nonlinear.pdf" = p_se_nonlinear,
  "simulation_avg_se_linear.pdf" = p_avg_se_linear,
  "simulation_avg_se_nonlinear.pdf" = p_avg_se_nonlinear,
  "simulation_failures_linear.pdf" = p_failure_linear,
  "simulation_failures_nonlinear.pdf" = p_failure_nonlinear
)

for (d in output_dirs) {
  for (figure_name in names(figure_exports)) {
    ggsave(
      filename = file.path(d, figure_name),
      plot = figure_exports[[figure_name]],
      width = 12,
      height = 8,
      units = "in"
    )
  }

  write.csv(
    supplement_table_display,
    file.path(d, "simulation_summary.csv"),
    row.names = FALSE
  )
}