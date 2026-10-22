library(dplyr)
library(ggplot2)
library(glmnet)

# Run from the project root:
#   Rscript src/plot_ps_overlap_selected.R
# PS overlap for the imbalance levels used in the final simulation (latent shift diff_val = 0, 1, 2).
# Same data-generating setup, large sample and lasso PS as src/plot_ps_overlap_grid.R;
# panel labels follow the manuscript figures.

source(file.path("src", "generate_X_dist.R"))
source(file.path("src", "generate_data.R"))

n1_large <- 20000
n0_large <- 2 * n1_large
diff_vals <- c(0, 1, 2)
panel_labels <- c("0" = "Imbalance: None (0)", "1" = "Imbalance: Moderate (1)",
                  "2" = "Imbalance: High (2)")
out_dir <- file.path("reports", "ps_overlap_selected")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fit_ps <- function(delta) {
  set.seed(2025)
  dat <- gen_data(
    n = n1_large + n0_large, n0 = n0_large, p = 30, nlats = 3, lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    imbalance_type = "latent_shift", diff_var = "X3", shift_latent = 1,
    diff_val = delta, trt_eff = 0,
    prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9"
  )
  A <- dat$trt
  x_ps <- model.matrix(trt ~ ., data = dat %>% dplyr::select(trt, starts_with("X")))[, -1]
  fit <- cv.glmnet(x_ps, A, family = "binomial")
  ps <- as.numeric(predict(fit, newx = x_ps, s = "lambda.1se", type = "response"))
  w0 <- ps[A == 0] / (1 - ps[A == 0])
  r <- rank(ps)
  list(
    ps = data.frame(
      diff_val = delta, ps = ps,
      group = factor(ifelse(A == 1, "Trial (treated)", "External control"),
                     levels = c("Trial (treated)", "External control"))
    ),
    summary = data.frame(
      diff_val = delta,
      c_statistic = (sum(r[A == 1]) - n1_large * (n1_large + 1) / 2) / (n1_large * n0_large),
      ps_treated_median = median(ps[A == 1]),
      ps_control_median = median(ps[A == 0]),
      ps_control_q95 = unname(quantile(ps[A == 0], 0.95)),
      max_control_weight = max(w0),
      ess_control_pct = 100 * sum(w0)^2 / sum(w0^2) / n0_large
    )
  )
}

res <- lapply(diff_vals, fit_ps)
ps_data <- bind_rows(lapply(res, `[[`, "ps")) %>%
  mutate(panel = factor(panel_labels[as.character(diff_val)], levels = panel_labels))
overlap_summary <- bind_rows(lapply(res, `[[`, "summary"))
print(overlap_summary, digits = 3)

p <- ggplot(ps_data, aes(x = ps, fill = group, linetype = group)) +
  geom_density(alpha = 0.35, adjust = 1.2) +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Propensity score", y = "Density", fill = NULL, linetype = NULL) +
  theme_bw(base_size = 17) +
  theme(legend.position = "bottom", strip.text = element_text(size = 15))

ggsave(file.path(out_dir, "ps_overlap_selected.pdf"), p, width = 12, height = 4.5, units = "in")
write.csv(overlap_summary, file.path(out_dir, "ps_overlap_selected_summary.csv"),
          row.names = FALSE)
