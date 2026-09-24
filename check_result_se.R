# ============================================================
# DEBUG WHY TYPE I ERROR INCREASES WITH SAMPLE SIZE
# Nonlinear outcome + null effect + high imbalance
# ============================================================

debug_type1 <- result %>%
  filter(
    outcome_scenario == "Linear",
    trt_eff == 0,
    diff_val == 1.5
  ) %>%
  group_by(n1, method) %>%
  summarise(
    n = n(),
    n_success = sum(!is.na(est)),
    
    # Is the estimator systematically moving away from zero?
    mean_est = mean(est, na.rm = TRUE),
    bias = mean(est - true_att, na.rm = TRUE),
    
    # Actual sampling variability
    empirical_sd = sd(est, na.rm = TRUE),
    
    # Estimated uncertainty
    avg_se = mean(se, na.rm = TRUE),
    
    # SE calibration
    se_sd_ratio = avg_se / empirical_sd,
    
    # Average absolute standardized bias
    bias_over_se =
      abs(mean(est - true_att, na.rm = TRUE)) /
      mean(se, na.rm = TRUE),
    
    # Coverage and Type I error
    coverage =
      mean(
        lower <= true_att &
          upper >= true_att,
        na.rm = TRUE
      ),
    
    type1_error =
      mean(
        lower > 0 | upper < 0,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

debug_type1


### investigate PSW result
# ============================================================
# Investigate PSW under the NULL + HIGH IMBALANCE
# ============================================================

psw_debug <- result %>%
  filter(
    trt_eff == 0,
    diff_val == 1.5,
    grepl("aipw", method, ignore.case = TRUE)
  ) %>%
  group_by(
    outcome_scenario,
    n1,
    method
  ) %>%
  summarise(
    
    n_success = sum(!is.na(est)),
    
    # Point estimate / bias
    mean_est = mean(est, na.rm = TRUE),
    median_est = median(est, na.rm = TRUE),
    bias = mean(est - true_att, na.rm = TRUE),
    
    # Actual variability across simulations
    empirical_sd = sd(est, na.rm = TRUE),
    
    # Estimated uncertainty
    avg_se = mean(se, na.rm = TRUE),
    
    # SE calibration
    se_sd_ratio = avg_se / empirical_sd,
    
    # Bias relative to uncertainty
    abs_bias_over_se =
      abs(bias) / avg_se,
    
    # CI performance
    coverage =
      mean(
        lower <= true_att &
          upper >= true_att,
        na.rm = TRUE
      ),
    
    type1_error =
      mean(
        lower > 0 | upper < 0,
        na.rm = TRUE
      ),
    
    # Which direction are false positives occurring?
    reject_positive =
      mean(lower > 0, na.rm = TRUE),
    
    reject_negative =
      mean(upper < 0, na.rm = TRUE),
    
    .groups = "drop"
  )

psw_debug


## check onfidence interval

ci_check_all <- result %>%
  
  mutate(
    lower_expected = est - 1.96 * se,
    upper_expected = est + 1.96 * se,
    
    reject_stored =
      lower > 0 | upper < 0,
    
    reject_expected =
      lower_expected > 0 |
      upper_expected < 0
  ) %>%
  
  filter(
    trt_eff == 0
  ) %>%
  
  group_by(
    outcome_scenario,
    n1,
    diff_val,
    method
  ) %>%
  
  summarise(
    stored_type1 =
      mean(reject_stored, na.rm = TRUE),
    
    expected_type1 =
      mean(reject_expected, na.rm = TRUE),
    
    avg_abs_lower_difference =
      mean(
        abs(lower - lower_expected),
        na.rm = TRUE
      ),
    
    avg_abs_upper_difference =
      mean(
        abs(upper - upper_expected),
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

ci_check_all 