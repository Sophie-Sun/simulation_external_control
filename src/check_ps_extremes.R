### How often does each method's estimated propensity score fall outside [0.01, 0.99]?
### Regenerates the final-design datasets (latent shift, diff_val 0/1/2, n1 20/40/60/100)
### and refits only the propensity models used by each estimator:
###   DML         cross-fitted mlr3 ensemble (rpart + cv_glmnet + xgboost), as in fdml()
###   TMLE        tmle() g fit with prescreening, full library (xgb in g) and without xgb
###   AIPW / PSW  SuperLearner(SL.glmnet, SL.xgb, SL.rpart) on all data (same spec in both)
### Raw (unclipped) scores are summarised. For the ATT only control weights ps/(1 - ps)
### matter, so the key quantity is controls with ps > 0.99.
###
### Run from the project root:
###   Rscript src/check_ps_extremes.R [seed_start] [seed_end] [n_cores]

library(dplyr)
library(parallel)
source(file.path("src", "generate_X_dist.R"))
source(file.path("src", "generate_data.R"))
source(file.path("src", "funs_method.R"))

args <- commandArgs(trailingOnly = TRUE)
seed_start <- if (length(args) >= 1) as.integer(args[[1]]) else 1L
seed_end   <- if (length(args) >= 2) as.integer(args[[2]]) else 100L
n_cores    <- if (length(args) >= 3) as.integer(args[[3]]) else max(1L, detectCores() - 2L)

rlib_path <- "/home/sunhud/Projects/simulation_external_control/rlib"
lib_loc <- if (dir.exists(rlib_path)) rlib_path else NULL
for (pkg in c("DoubleML", "mlr3", "mlr3learners", "mlr3pipelines", "tmle")) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE, lib.loc = lib_loc))
}
suppressPackageStartupMessages({library(glmnet); library(SuperLearner)})
lgr::get_logger("mlr3")$set_threshold("error")
lgr::get_logger("bbotk")$set_threshold("error")

out_dir <- file.path("reports", "ps_extremes")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Y only enters TMLE's covariate prescreening; use the linear prognostic model, null effect.
prog <- "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9"
prog_var <- c("X1", "X2", "X3", "X4", "X9")
sl_lib <- c("SL.glmnet", "SL.xgb", "SL.rpart")

ps_stats <- function(ps, A, method) {
  ps <- as.numeric(ps)
  ctrl <- ps[A == 0]
  ctrl_clip <- pmin(ctrl, 1 - 1e-12)
  data.frame(
    method = method,
    n_ctrl_gt99 = sum(ctrl > 0.99),
    n_ctrl_eq1 = sum(ctrl >= 1 - 1e-8),
    n_trt_lt01 = sum(ps[A == 1] < 0.01),
    n_ctrl_lt01 = sum(ctrl < 0.01),
    min_ps = min(ps), max_ps_ctrl = max(ctrl),
    max_ctrl_weight = max(ctrl_clip / (1 - ctrl_clip)),
    ## weight share of the single largest control (ATT odds weights)
    top_ctrl_share = max(ctrl_clip / (1 - ctrl_clip)) / sum(ctrl_clip / (1 - ctrl_clip))
  )
}

one_dataset <- function(seed, n1, diff_val) {
  set.seed(12345 + seed)
  n0 <- as.integer(2 * n1)
  adat <- gen_data(
    n = n1 + n0, n0 = n0, p = 30, nlats = 3, lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    imbalance_type = "latent_shift", shift_latent = 1,
    diff_var = "X3", diff_val = diff_val, trt_eff = 0,
    prog = prog, prog_var = prog_var,
    hetero = FALSE, hetero_var = "X3", hetero_eff = 0.5
  )
  xnames <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
  W <- model.matrix(lm(as.formula(paste("Y ~", paste(xnames, collapse = "+"))),
                       data = adat))[, -1]
  X <- adat %>% dplyr::select(starts_with("X"))
  Y <- adat$Y
  A <- adat$trt

  safe <- function(expr, method) {
    tryCatch(expr, error = function(e) {
      data.frame(method = method, error = conditionMessage(e))
    })
  }
  res <- list(
    safe({
      fit <- fdml(Y, A, W, nfolds = 3, resamp.folds1 = 5, resamp.folds2 = 5,
                  learners = c("rpart", "cv_glmnet", "xgboost"), B = 10,
                  diagnostics = TRUE)
      ps_stats(fit$dml_model$predictions$ml_m[, 1, 1], A, "DML")
    }, "DML"),
    safe({
      fit <- tmle(Y = Y, A = A, W = X, family = "gaussian", fluctuation = "logistic",
                  Q.SL.library = sl_lib, g.SL.library = sl_lib, gbound = 1e-12,
                  prescreenW.g = TRUE, V.Q = 5, V.g = 5, B = 1)
      ps_stats(fit$g$g1W, A, "TMLE (xgb in g)")
    }, "TMLE (xgb in g)"),
    safe({
      fit <- tmle(Y = Y, A = A, W = X, family = "gaussian", fluctuation = "logistic",
                  Q.SL.library = sl_lib, g.SL.library = setdiff(sl_lib, "SL.xgb"),
                  gbound = 1e-12, prescreenW.g = TRUE, V.Q = 5, V.g = 5, B = 1)
      ps_stats(fit$g$g1W, A, "TMLE (no xgb in g)")
    }, "TMLE (no xgb in g)"),
    safe({
      Xw <- as.data.frame(W)
      fit <- SuperLearner::SuperLearner(Y = A, X = Xw, SL.library = sl_lib,
                                        family = "binomial", cvControl = list(V = 5),
                                        verbose = FALSE)
      ps_stats(predict(fit, newdata = Xw, type = "response")$pred, A, "AIPW / PSW")
    }, "AIPW / PSW")
  )
  bind_rows(res) %>% mutate(seed = seed, n1 = n1, diff_val = diff_val)
}

grid <- expand.grid(seed = seed_start:seed_end, n1 = c(20, 40, 60, 100),
                    diff_val = c(0, 1, 2))
message(nrow(grid), " datasets on ", n_cores, " cores")
t0 <- Sys.time()
raw <- mclapply(seq_len(nrow(grid)), function(i) {
  suppressWarnings(one_dataset(grid$seed[i], grid$n1[i], grid$diff_val[i]))
}, mc.cores = n_cores, mc.preschedule = FALSE)
message("Elapsed: ", format(Sys.time() - t0))

failed_jobs <- vapply(raw, function(x) !is.data.frame(x), logical(1))
if (any(failed_jobs)) message(sum(failed_jobs), " dataset(s) failed entirely")
raw <- bind_rows(raw[!failed_jobs])
if (!"error" %in% names(raw)) raw$error <- NA_character_
tag <- sprintf("seeds%d-%d", seed_start, seed_end)
write.csv(raw, file.path(out_dir, sprintf("ps_extremes_raw_%s.csv", tag)),
          row.names = FALSE, na = "")

method_order <- c("DML", "TMLE (xgb in g)", "TMLE (no xgb in g)", "AIPW / PSW")
summ <- raw %>%
  filter(is.na(error)) %>%
  group_by(method, n1, diff_val) %>%
  summarise(
    n_datasets = n(),
    pct_any_ctrl_gt99 = 100 * mean(n_ctrl_gt99 > 0),
    pct_any_ctrl_eq1 = 100 * mean(n_ctrl_eq1 > 0),
    pct_any_outside_01_99 = 100 * mean(n_ctrl_gt99 > 0 | n_trt_lt01 > 0 | n_ctrl_lt01 > 0),
    median_max_ctrl_weight = median(max_ctrl_weight),
    max_max_ctrl_weight = max(max_ctrl_weight),
    .groups = "drop"
  ) %>%
  mutate(method = factor(method, levels = method_order)) %>%
  arrange(method, diff_val, n1)
write.csv(summ, file.path(out_dir, sprintf("ps_extremes_summary_%s.csv", tag)),
          row.names = FALSE)

overall <- raw %>%
  filter(is.na(error)) %>%
  group_by(method) %>%
  summarise(
    n_datasets = n(),
    n_with_ctrl_gt99 = sum(n_ctrl_gt99 > 0),
    pct_with_ctrl_gt99 = 100 * mean(n_ctrl_gt99 > 0),
    n_with_ctrl_eq1 = sum(n_ctrl_eq1 > 0),
    max_ctrl_weight = max(max_ctrl_weight),
    .groups = "drop"
  ) %>%
  mutate(method = factor(method, levels = method_order)) %>%
  arrange(method)
write.csv(overall, file.path(out_dir, sprintf("ps_extremes_overall_%s.csv", tag)),
          row.names = FALSE)

print(as.data.frame(overall), digits = 4)
print(as.data.frame(summ), digits = 4)
