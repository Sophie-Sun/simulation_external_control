library(dplyr)
library(ggplot2)
library(glmnet)

# Run from the project root, as for result_plot.R
source(file.path("src", "generate_X_dist.R"))
source(file.path("src", "generate_data.R"))

# ============================================================
# PROPENSITY-SCORE OVERLAP UNDER THE SIMULATION DESIGN
# ============================================================
#
# A large sample is used so that the figure shows the overlap implied
# by the data-generating mechanism rather than Monte Carlo noise.
# The propensity score is a lasso logistic regression (cv.glmnet,
# lambda.1se) on all 30 candidate covariates.
# ============================================================

n1_large <- 20000
n0_large <- 2 * n1_large
shift_grid <- c(0, 0.5, 1.5)

imbalance_label <- function(delta) {
  factor(
    case_when(
      delta == 0    ~ "Imbalance: None (0)",
      delta == 0.5  ~ "Imbalance: Moderate (0.5)",
      delta == 1.5  ~ "Imbalance: High (1.5)"
    ),
    levels = c(
      "Imbalance: None (0)",
      "Imbalance: Moderate (0.5)",
      "Imbalance: High (1.5)"
    )
  )
}

smd <- function(x, A) {
  (mean(x[A == 1]) - mean(x[A == 0])) /
    sqrt((var(x[A == 1]) + var(x[A == 0])) / 2)
}

ps_data <- list()
overlap_summary <- list()

for (delta in shift_grid) {
  set.seed(2025)

  # Same covariate settings as run_sim_clustermq_linear.R
  dat <- gen_data(
    n = n1_large + n0_large,
    n0 = n0_large,
    p = 30,
    nlats = 3,
    lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    imbalance_type = "latent_shift",
    shift_latent = 1,
    diff_val = delta,
    trt_eff = 0,
    prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9"
  )

  A <- dat$trt
  x_ps <- model.matrix(
    trt ~ .,
    data = dat %>% dplyr::select(trt, starts_with("X"))
  )[, -1]
  ps_fit <- cv.glmnet(x_ps, A, family = "binomial")
  ps <- as.numeric(predict(ps_fit, newx = x_ps, s = "lambda.1se", type = "response"))

  beta <- as.matrix(coef(ps_fit, s = "lambda.1se"))[-1, 1]
  selected <- names(beta)[beta != 0]
  cat(sprintf("diff_val = %s: %d selected -> %s\n",
              delta, length(selected), paste(selected, collapse = ", ")))

  # ATT weights for external controls; Kish effective sample size
  w0 <- ps[A == 0] / (1 - ps[A == 0])
  ess0 <- sum(w0)^2 / sum(w0^2)

  ps_data[[as.character(delta)]] <- data.frame(
    ps = ps,
    group = factor(
      ifelse(A == 1, "Trial (treated)", "External control"),
      levels = c("Trial (treated)", "External control")
    ),
    imbalance = imbalance_label(delta)
  )

  overlap_summary[[as.character(delta)]] <- data.frame(
    diff_val = delta,
    n_selected = length(selected),
    selected_vars = paste(selected, collapse = "; "),
    smd_X1 = smd(as.numeric(dat$X1 == "Y"), A),
    smd_X2 = smd(dat$X2, A),
    smd_X3 = smd(dat$X3, A),
    smd_X4 = smd(dat$X4, A),
    ps_treated_median = median(ps[A == 1]),
    ps_treated_q95 = unname(quantile(ps[A == 1], 0.95)),
    ps_control_median = median(ps[A == 0]),
    ps_control_q95 = unname(quantile(ps[A == 0], 0.95)),
    max_control_weight = max(w0),
    ess_control_pct = 100 * ess0 / n0_large
  )
}

ps_data <- bind_rows(ps_data)
overlap_summary <- bind_rows(overlap_summary)
print(overlap_summary, digits = 3)

p_overlap <- ggplot(
  ps_data,
  aes(x = ps, fill = group, linetype = group)
) +
  geom_density(alpha = 0.35, adjust = 1.2) +
  facet_wrap(~ imbalance, nrow = 1, scales = "free_y") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(
    x = "Propensity score",
    y = "Density",
    fill = NULL,
    linetype = NULL
  ) +
  theme_bw(base_size = 17) +
  theme(legend.position = "bottom", strip.text = element_text(size = 15))

output_dirs <- c(
  file.path("..", "small_sample_external_control", "figures"),
  "reports"
)

for (d in output_dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  ggsave(
    filename = file.path(d, "simulation_ps_overlap.pdf"),
    plot = p_overlap,
    width = 12,
    height = 4.5,
    units = "in"
  )
  write.csv(
    overlap_summary,
    file.path(d, "simulation_ps_overlap_summary.csv"),
    row.names = FALSE
  )
}
