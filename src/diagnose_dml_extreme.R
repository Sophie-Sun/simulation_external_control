### Reproduce the DML outlier at seed 310, n1 = 40, latent diff_val = 1.
### Run on Davinci from the project root:
###   Rscript src/diagnose_dml_extreme.R <linear|nonlinear>

library(dplyr)
source(file.path("src", "generate_X_dist.R"))
source(file.path("src", "generate_data.R"))
source(file.path("src", "funs_method.R"))

args <- commandArgs(trailingOnly = TRUE)
scenario <- if (length(args)) args[[1]] else "linear"
if (!scenario %in% c("linear", "nonlinear")) {
  stop("scenario must be 'linear' or 'nonlinear'")
}

## Load the same mlr3 stack and library used by one_sim() on Davinci.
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

prog <- if (scenario == "linear") {
  "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9"
} else {
  "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9"
}

## Match one_sim()'s data-generation seed and design.
set.seed(12345 + 310)
n1 <- 40
n0 <- 2 * n1
dat <- gen_data(
  n = n1 + n0, n0 = n0, p = 30, nlats = 3,
  lcor = 0.30,
  lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
  imbalance_type = "latent_shift", shift_latent = 1,
  diff_val = 1, trt_eff = 0, prog = prog
)

xnames <- names(dat)[grepl("^X", names(dat))]
W <- model.matrix(
  as.formula(paste("Y ~", paste(xnames, collapse = "+"))),
  data = dat
)[, -1, drop = FALSE]

fit <- fdml(
  Y = dat$Y, A = dat$trt, W = W, nfolds = 3,
  resamp.folds1 = 5, resamp.folds2 = 5,
  learners = c("rpart", "cv_glmnet", "xgboost"),
  diagnostics = TRUE
)

cat("\n== DML estimate ==\n")
print(fit$est)
cat("\n== Generated outcome and design-matrix ranges ==\n")
cat("Y:", paste(range(dat$Y), collapse = " to "), "\n")
cat("W:", paste(range(W), collapse = " to "), "\n")

summarise_array <- function(x, label) {
  if (is.null(x)) {
    cat(label, ": prediction not available\n")
    return(invisible(NULL))
  }
  z <- as.numeric(x)
  finite <- is.finite(z)
  cat("\n", label, " dimensions: ",
      paste(dim(x), collapse = " x "), "\n", sep = "")
  cat("finite:", sum(finite), "/", length(z),
      " nonfinite:", sum(!finite), "\n")
  if (any(finite)) {
    print(quantile(z[finite], c(0, 0.01, 0.5, 0.99, 1), names = TRUE))
  }
}

pred <- fit$dml_model$predictions
cat("\n== Cross-fitted nuisance prediction ranges ==\n")
summarise_array(pred$ml_g, "Outcome regression ml_g")
summarise_array(pred$ml_m, "Propensity regression ml_m")

## Inspect ATT odds weights based on the propensity predictions returned by fdml.
ps <- as.numeric(fit$ps)
control <- dat$trt == 0
att_weights <- ps[control] / (1 - ps[control])
cat("\n== ATT propensity weights for controls ==\n")
cat("PS range:", paste(range(ps, na.rm = TRUE), collapse = " to "), "\n")
cat("PS <= 1e-6:", sum(ps <= 1e-6, na.rm = TRUE),
    " PS >= 1 - 1e-6:", sum(ps >= 1 - 1e-6, na.rm = TRUE), "\n")
cat("Weight range:", paste(range(att_weights, na.rm = TRUE), collapse = " to "), "\n")
cat("Largest control weights:\n")
print(sort(att_weights, decreasing = TRUE)[seq_len(min(10, length(att_weights)))])

cat("\n== Model structure ==\n")
cat("Stored model fields:", paste(names(fit$dml_model), collapse = ", "), "\n")
cat("Prediction fields:", paste(names(pred), collapse = ", "), "\n")
