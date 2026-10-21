### Reproduce the DML outlier at seed 310, n1 = 40, latent diff_val = 1.
### Run on Davinci from the project root:
###   Rscript src/diagnose_dml_extreme.R <linear|nonlinear> [seed] [n1] [diff_val] [dml_trim]
### Needs the same environment as the simulation workers: with xgboost >= 3, DoubleML 1.0.1 +
### mlr3 0.23 fail in resample() (data.table::copy cannot copy xgboost ALTREP models).
### Finding (reproduced locally with xgboost 1.7.11.1): in cross-fitting fold 2 the stacked
### propensity model put all weight on rpart, whose pure leaf gave p = 1 for controls 13, 45, 49;
### with the 1e-12 default clipping their ATT weights were ~1e12-1e14.

library(dplyr)
source(file.path("src", "generate_X_dist.R"))
source(file.path("src", "generate_data.R"))
source(file.path("src", "funs_method.R"))

args <- commandArgs(trailingOnly = TRUE)
scenario <- if (length(args) >= 1) args[[1]] else "linear"
seed     <- if (length(args) >= 2) as.integer(args[[2]]) else 310L
n1       <- if (length(args) >= 3) as.numeric(args[[3]]) else 40
diff_val <- if (length(args) >= 4) as.numeric(args[[4]]) else 1
dml_trim <- if (length(args) >= 5) as.numeric(args[[5]]) else 1e-12
if (!scenario %in% c("linear", "nonlinear")) {
  stop("scenario must be 'linear' or 'nonlinear'")
}

## Same package loading as one_sim().
rlib_path <- "/home/sunhud/Projects/simulation_external_control/rlib"
for (pkg in c("DoubleML", "mlr3", "mlr3learners", "mlr3tuning",
              "mlr3pipelines", "mlr3extralearners")) {
  library(pkg, character.only = TRUE, lib.loc = rlib_path)
}
library(tmle, lib.loc = rlib_path)
library(CBPS)
library(glmnet)
library(SuperLearner)
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

cat("== Environment ==\n")
for (pkg in c("xgboost", "DoubleML", "mlr3", "mlr3pipelines", "data.table")) {
  cat(sprintf("%-14s %s  (%s)\n", pkg, as.character(packageVersion(pkg)),
              dirname(find.package(pkg))))
}

## Same settings as src/run_sim_clustermq_xgb_final.R
prog_setting <- list(
  linear = list(prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
                prog_var = c("X1", "X2", "X3", "X4", "X9")),
  nonlinear = list(prog = "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9",
                   prog_var = c("X1", "log(X2)", "X3", "X4", "X9"))
)[[scenario]]

## Mirror one_sim(): seed, data generation, design matrix; DML is the first method.
set.seed(12345 + seed)
n0 <- as.integer(2 * n1)
adat <- gen_data(
  n = n1 + n0, n0 = n0, p = 30, nlats = 3, lcor = 0.30,
  lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
  imbalance_type = "latent_shift", shift_latent = 1,
  diff_var = "X3", diff_val = diff_val, trt_eff = 0,
  prog = prog_setting$prog, prog_var = prog_setting$prog_var,
  hetero = FALSE, hetero_var = "X3", hetero_eff = 0.5
)
xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
W <- model.matrix(lm(form, data = adat))[, -1]
Y <- adat$Y
A <- adat$trt

fit <- fdml(Y, A, W, nfolds = 3, resamp.folds1 = 5, resamp.folds2 = 5,
            learners = c("rpart", "cv_glmnet", "xgboost"),
            trimming_threshold = dml_trim, diagnostics = TRUE)
m_dml <- fit$dml_model

cat(sprintf("\n== Scenario: %s, seed %d, n1 = %g, diff_val = %g, dml_trim = %g ==\n",
            scenario, seed, n1, diff_val, dml_trim))
cat("\n== DML estimate ==\n")
print(fit$est)
cat("\nY range:", paste(signif(range(Y), 4), collapse = " to "), "\n")

summarise_vec <- function(z, label) {
  finite <- is.finite(z)
  cat(sprintf("\n%s: finite %d / %d\n", label, sum(finite), length(z)))
  if (any(finite)) print(signif(quantile(z[finite], c(0, .01, .5, .99, 1)), 6))
}

pred <- m_dml$predictions
cat("\n== Cross-fitted nuisance predictions ==\n")
cat("Prediction fields:", paste(names(pred), collapse = ", "), "\n")
for (nm in names(pred)) summarise_vec(as.numeric(pred[[nm]][, 1, 1]), nm)

## ATTE score (DoubleML IRM): theta = -sum(psi_b) / sum(psi_a)
psi_a <- as.numeric(m_dml$psi_a[, 1, 1])
psi_b <- as.numeric(m_dml$psi_b[, 1, 1])
cat("\n== ATTE score decomposition ==\n")
cat("sum(psi_a):", signif(sum(psi_a), 6), "  sum(psi_b):", signif(sum(psi_b), 6),
    "  -> theta:", signif(-sum(psi_b) / sum(psi_a), 6), "\n")

m_hat <- as.numeric(pred$ml_m[, 1, 1])
g0_hat <- as.numeric(pred$ml_g0[, 1, 1])
contrib <- data.frame(
  id = seq_along(Y), A = A, Y = signif(Y, 4),
  g0_hat = signif(g0_hat, 4), resid = signif(Y - g0_hat, 4),
  m_hat = signif(m_hat, 8),
  odds = signif(m_hat / (1 - m_hat), 4),
  psi_b = signif(psi_b, 4)
)
cat("\nObservations with the largest |psi_b| (dominate the estimate):\n")
print(head(contrib[order(-abs(contrib$psi_b)), ], 10), row.names = FALSE)

cat("\n== Propensity extremes ==\n")
cat("Controls with m_hat > 0.99:", sum(A == 0 & m_hat > 0.99),
    "  > 1 - 1e-6:", sum(A == 0 & m_hat > 1 - 1e-6), "\n")
cat("Trimming threshold used by DoubleML:", m_dml$trimming_threshold, "\n")

ps_ctrl <- m_hat[A == 0]
cat("Largest control odds weights m/(1-m):\n")
print(signif(sort(ps_ctrl / (1 - ps_ctrl), decreasing = TRUE)[1:10], 4))
