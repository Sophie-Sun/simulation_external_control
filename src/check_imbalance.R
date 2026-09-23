# ============================================================
# 2. CHECK LATENT-SHIFT IMBALANCE
# ============================================================
source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

shift_grid <- c(0, 0.25, 0.5, 0.75, 1, 1.25, 1.5)

# Use a large sample so this is calibration rather than
# small-sample Monte Carlo noise
n_treat <- 50000
n_control <- 100000


# Helper for standardized mean difference
smd_numeric <- function(x, A) {
  
  m1 <- mean(x[A == 1])
  m0 <- mean(x[A == 0])
  
  s1 <- sd(x[A == 1])
  s0 <- sd(x[A == 0])
  
  pooled_sd <- sqrt((s1^2 + s0^2) / 2)
  
  (m1 - m0) / pooled_sd
}


results <- list()

for (delta in shift_grid) {
  
  set.seed(123)
  
  # ----------------------------------------------------------
  # Replace this section with your actual latent-shift generator
  # ----------------------------------------------------------
  
  dat <- gen_data(
    n = n_treat + n_control,
    n0 = n_control,
    p = 30,
    nlats = 3,
    lcor = 0.3,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    
    imbalance_type = "latent_shift",
    diff_val = delta,
    
    prog = "(X1 == 'N') + log1p(X2) + 0.5*X3 + 0.6*X4 + X9",
    
    trt_eff = 0
  )
  
  # Change names if your treatment variable isn't "trt"
  A <- dat$trt
  
  # ----------------------------------------------------------
  # SMD for X2
  # ----------------------------------------------------------
  
  smd_X2 <- smd_numeric(dat$X2, A)
  
  
  # ----------------------------------------------------------
  # X1 is binary, so convert it to 0/1
  # ----------------------------------------------------------
  
  X1_binary <- as.numeric(dat$X1 == "N")
  
  smd_X1 <- smd_numeric(X1_binary, A)
  
  
  # ----------------------------------------------------------
  # Propensity score
  # Use all baseline covariates that methods can adjust for
  # ----------------------------------------------------------
  
  ps_mod <- glm(
    trt ~ .,
    data = dat %>%
      dplyr::select(trt, starts_with("X")),
    family = binomial()
  )
  
  ps <- predict(ps_mod, type = "response")
  
  
  # Useful PS summaries
  ps_treated <- ps[A == 1]
  ps_control <- ps[A == 0]
  
  
  results[[as.character(delta)]] <- data.frame(
    
    latent_shift = delta,
    
    smd_X1 = smd_X1,
    smd_X2 = smd_X2,
    
    ps_treat_q05 = quantile(ps_treated, 0.05),
    ps_treat_median = median(ps_treated),
    ps_treat_q95 = quantile(ps_treated, 0.95),
    
    ps_control_q05 = quantile(ps_control, 0.05),
    ps_control_median = median(ps_control),
    ps_control_q95 = quantile(ps_control, 0.95),
    
    # fraction with extreme estimated PS
    pct_ps_lt_005 = mean(ps < 0.05),
    pct_ps_gt_095 = mean(ps > 0.95)
  )
}

imbalance_summary <- bind_rows(results)

imbalance_summary

check_shifts <- c(0, 0.75, 1.5)

plot_data <- list()

for (delta in check_shifts) {
  
  set.seed(123)
  
  dat <- gen_data(
    n = n_treat + n_control,
    n0 = n_control,
    p = 30,
    nlats = 3,
    lcor = 0.3,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    imbalance_type = "latent_shift",
    diff_val = delta,
    prog = "(X1 == 'N') + log1p(X2) + 0.5*X3 + 0.6*X4 + X9",
    trt_eff = 0
  )
  
  ps_mod <- glm(
    trt ~ .,
    data = dat %>% dplyr::select(trt, starts_with("X")),
    family = binomial()
  )
  
  plot_data[[as.character(delta)]] <- data.frame(
    ps = predict(ps_mod, type = "response"),
    trt = factor(dat$trt),
    X1 = dat$X1,
    shift = factor(delta)
  )
}

plot_data <- bind_rows(plot_data)

ggplot(
  plot_data,
  aes(x = ps, group = trt, linetype = trt)
) +
  geom_density(linewidth = 1) +
  facet_wrap(X1 ~ shift, nrow = 2, scale = "free") +
  labs(
    x = "Estimated propensity score",
    y = "Density",
    linetype = "Treatment",
    title = "Propensity-score overlap by latent shift"
  ) +
  theme_bw()
