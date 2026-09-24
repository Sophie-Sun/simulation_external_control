library(dplyr)
library(ggplot2)
library(tidyr)


# ============================================================
# 1. READ AND COMBINE LINEAR + NONLINEAR RESULTS
# ============================================================

linear <- readRDS(
  "~/Projects/simulation_external_control/data/result_latent_linear_0923.rds"
) %>%
  bind_rows() %>%
  mutate(outcome_scenario = "Linear")


nonlinear <- readRDS(
  "~/Projects/simulation_external_control/data/result_latent_nonlinear_0923.rds"
) %>%
  bind_rows() %>%
  mutate(outcome_scenario = "Nonlinear")


result <- bind_rows(linear, nonlinear)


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
    imbalance = case_when(
      diff_val == 0    ~ "Imbalance: None (0)",
      diff_val == 0.75 ~ "Imbalance: Moderate (0.75)",
      diff_val == 1.5  ~ "Imbalance: High (1.5)",
      TRUE ~ as.character(diff_val)
    ),
    
    imbalance = factor(
      imbalance,
      levels = c(
        "Imbalance: None (0)",
        "Imbalance: Moderate (0.75)",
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
                    labels = c("TMLE", "DML", "AIPW", "G-est", "PSW", "Oracle"))
  )


# ============================================================
# 3. CREATE REPLICATE-LEVEL PERFORMANCE VARIABLES
# ============================================================

result <- result %>%
  mutate(
    ### recalculate CI based on bootstrap SE and normal approximation
    lower = est - 1.96*se,
    upper = est + 1.96*se,
    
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
      mean(
        covered,
        na.rm = TRUE
      ),
    
    
    # --------------------------------------------
    # Type I error
    # Only defined under true ATT = 0
    # --------------------------------------------
    
    type1_error = if (
      first(true_att) == 0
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
  
  theme_bw() +
  theme(legend.position = "bottom")


# Linear outcome model
p_rmse_linear <-
  p_rmse %+%
  filter(
    result_summary,
    outcome_scenario == "Linear"
  )

p_rmse_linear + ggtitle("RMSE linear")


# Nonlinear outcome model
p_rmse_nonlinear <-
  p_rmse %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear"
  )

p_rmse_nonlinear + ggtitle("RMSE nonlinear")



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
  
  theme_bw()+
  theme(legend.position = "bottom")


# Linear
p_bias_linear <-
  p_bias %+%
  filter(
    result_summary,
    outcome_scenario == "Linear"
  )

p_bias_linear + ggtitle("Bias linear")


# Nonlinear
p_bias_nonlinear <-
  p_bias %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear"
  )

p_bias_nonlinear + ggtitle("Bias nonlinear")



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
  
  coord_cartesian(
    ylim = c(0.7, 1)
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "95% CI coverage",
    color = "Method",
    linetype = "Method"
  ) +
  
  theme_bw() +
  theme(legend.position = "bottom")


# Linear
p_coverage_linear <-
  p_coverage %+%
  filter(
    result_summary,
    outcome_scenario == "Linear" & method != "oracle"
  )

p_coverage_linear + ggtitle("95% coverga linear")


# Nonlinear
p_coverage_nonlinear <-
  p_coverage %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear" & method != "oracle"
  )

p_coverage_nonlinear + ggtitle("95% coverga nonlinear")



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
    trt_eff == 0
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
    ~ imbalance
  ) +
  
  scale_x_continuous(
    breaks = c(20, 40, 60, 100)
  ) +
  
  coord_cartesian(
    ylim = c(0, 0.3)
  ) +
  
  labs(
    x = "Number of treated subjects",
    y = "Type I error",
    color = "Method",
    linetype = "Method"
  ) +
  
  theme_bw()+
  theme(legend.position = "bottom")


# Linear
p_type1_linear <-
  p_type1 %+%
  filter(
    type1_data,
    outcome_scenario == "Linear"
  )

p_type1_linear + ggtitle("type I error linear")


# Nonlinear
p_type1_nonlinear <-
  p_type1 %+%
  filter(
    type1_data,
    outcome_scenario == "Nonlinear"
  )

p_type1_nonlinear + ggtitle("type I error nonlinear")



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
  
  theme_bw()+
  theme(legend.position = "bottom")


# Linear
p_se_linear <-
  p_se %+%
  filter(
    result_summary,
    outcome_scenario == "Linear" & method != "Oracle"
  )

p_se_linear + ggtitle("SE Linear")


# Nonlinear
p_se_nonlinear <-
  p_se %+%
  filter(
    result_summary,
    outcome_scenario == "Nonlinear" & method != "Oracle"
  )

p_se_nonlinear + ggtitle("SE nonLinear")



# ============================================================
# 11. FIGURE 6: FAILURE / NON-CONVERGENCE RATE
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
    color = "Method"
  ) +
  
  theme_bw()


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


# View the table
View(supplement_table)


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


View(supplement_table_display)


# ============================================================
# 14. OPTIONAL: SAVE SUMMARY RESULTS
# ============================================================

write.csv(
  supplement_table_display,
  "~/Projects/simulation_external_control/data/reviewer_simulation_summary.csv",
  row.names = FALSE
)