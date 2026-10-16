library(dplyr)
library(ggplot2)
library(glmnet)

# Run from the project root, as for plot_ps_overlap.R
source(file.path("src", "generate_X_dist.R"))
source(file.path("src", "generate_data.R"))

# ============================================================
# PS OVERLAP OVER A GRID OF IMBALANCE MAGNITUDES
# ============================================================
#
# Two imbalance mechanisms under the current covariate design
# (30 covariates, 3 latent factors, treated:control = 1:2):
#   (a) latent_shift: shift latent factor 1 in external controls
#       (affects X1-X4 jointly), diff_val in latent_grid
#   (b) x_shift: shift only X3 in external controls (as in the
#       previous submission), diff_val in x3_grid
#
# A large sample shows the overlap implied by the DGM. PS is a lasso
# logistic regression (cv.glmnet, lambda.1se) on all 30 covariates.
# ============================================================

n1_large <- 20000
n0_large <- 2 * n1_large
latent_grid <- c(0, 0.5, 0.75, 1, 1.5, 2, 2.5, 3)
x3_grid <- c(0, 1, 2)
out_dir <- file.path("reports", "ps_overlap_grid")

smd <- function(x, A) {
  (mean(x[A == 1]) - mean(x[A == 0])) /
    sqrt((var(x[A == 1]) + var(x[A == 0])) / 2)
}

# Mann-Whitney c-statistic of the estimated PS (0.5 = full overlap)
c_stat <- function(ps, A) {
  r <- rank(ps)
  n1 <- sum(A == 1)
  n0 <- sum(A == 0)
  (sum(r[A == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

fit_overlap <- function(imbalance_type, delta) {
  set.seed(2025)
  dat <- gen_data(
    n = n1_large + n0_large,
    n0 = n0_large,
    p = 30,
    nlats = 3,
    lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    imbalance_type = imbalance_type,
    diff_var = "X3",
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

  # ATT weights for external controls; Kish effective sample size
  w0 <- ps[A == 0] / (1 - ps[A == 0])
  ess0 <- sum(w0)^2 / sum(w0^2)

  cat(sprintf("%s, diff_val = %s: c = %.3f, ESS = %.1f%%\n",
              imbalance_type, delta, c_stat(ps, A), 100 * ess0 / n0_large))

  list(
    ps = data.frame(
      mechanism = imbalance_type,
      diff_val = delta,
      ps = ps,
      group = factor(
        ifelse(A == 1, "Trial (treated)", "External control"),
        levels = c("Trial (treated)", "External control")
      )
    ),
    summary = data.frame(
      mechanism = imbalance_type,
      diff_val = delta,
      c_statistic = c_stat(ps, A),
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
  )
}

plot_overlap <- function(ps_data, prefix, nrow) {
  ps_data$panel <- factor(
    paste0(prefix, " = ", ps_data$diff_val),
    levels = paste0(prefix, " = ", sort(unique(ps_data$diff_val)))
  )
  ggplot(ps_data, aes(x = ps, fill = group, linetype = group)) +
    geom_density(alpha = 0.35, adjust = 1.2) +
    facet_wrap(~ panel, nrow = nrow, scales = "free_y") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    labs(x = "Propensity score", y = "Density", fill = NULL, linetype = NULL) +
    theme_bw(base_size = 17) +
    theme(legend.position = "bottom", strip.text = element_text(size = 15))
}

res_latent <- lapply(latent_grid, function(d) fit_overlap("latent_shift", d))
res_x3 <- lapply(x3_grid, function(d) fit_overlap("x_shift", d))

ps_latent <- bind_rows(lapply(res_latent, `[[`, "ps"))
ps_x3 <- bind_rows(lapply(res_x3, `[[`, "ps"))
overlap_summary <- bind_rows(
  lapply(c(res_latent, res_x3), `[[`, "summary")
)
print(overlap_summary %>% dplyr::select(-selected_vars), digits = 3)

p_latent <- plot_overlap(ps_latent, "Latent shift", nrow = 2)

p_x3 <- plot_overlap(ps_x3, "X3 shift", nrow = 1)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "ps_overlap_latent_shift.pdf"), p_latent,
       width = 16, height = 8, units = "in")
ggsave(file.path(out_dir, "ps_overlap_x3_shift.pdf"), p_x3,
       width = 12, height = 4.5, units = "in")
write.csv(overlap_summary, file.path(out_dir, "ps_overlap_grid_summary.csv"),
          row.names = FALSE)
