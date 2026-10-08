## Ablation-only TMLE functions. The shared methods remain in funs_method.R.
source(here::here("src/funs_method.R"))

ftmle_ablation <- function(Y, A, W, nfolds1 = 5, nfolds2 = 5,
                           Q_library = c("SL.glmnet", "SL.ranger", "SL.rpart"),
                           g_library = c("SL.glmnet", "SL.rpart"),
                           gbound = 1e-12, prescreen = TRUE, B = 100,
                           inference = c("targeted_bootstrap", "analytic")) {
  inference <- match.arg(inference)
  tmle_args <- list(
    Y = Y, A = A, W = W,
    family = "gaussian",
    fluctuation = "logistic",
    Q.SL.library = Q_library,
    g.SL.library = g_library,
    gbound = gbound,
    prescreenW.g = prescreen,
    V.Q = nfolds1,
    V.g = nfolds2,
    B = B
  )
  tmle_args <- tmle_args[names(tmle_args) %in% names(formals(tmle::tmle))]
  tmle_out <- do.call(tmle::tmle, tmle_args)
  att <- tmle_out$estimate$ATT
  analytic_se <- sqrt(att$var.psi)
  if (inference == "targeted_bootstrap" && !is.null(att$bs.var)) {
    se <- sqrt(att$bs.var)
    ci <- att$bs.CI.twosided
  } else {
    se <- analytic_se
    ci <- att$psi + stats::qnorm(c(0.025, 0.975)) * analytic_se
  }

  list(
    est = data.frame(
      method = "tmle",
      est = att$psi,
      se_CI = analytic_se,
      se = se,
      lower = ci[1],
      upper = ci[2]
    ),
    ps = tmle_out$g$g1W,
    prescreen = prescreen,
    n_method = length(Q_library)
  )
}

one_sim_tmle_ablation <- function(n1 = 50, control_ratio = 2,
                                  imbalance_type = "latent_shift",
                                  shift_latent = 1,
                                  diff_var = "X3", diff_val = 1.5,
                                  trt_eff = 1,
                                  prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
                                  prog_var = c("X1", "X2", "X3", "X4", "X9"),
                                  p = 30, nlats = 3, lcor = 0.30,
                                  lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
                                  hetero = FALSE, hetero_var = "X3",
                                  hetero_eff = 0.5, seed = 123456, B = 100,
                                  tmle_lib = NULL,
                                  tmle_g.SL.learners = c("SL.glmnet", "SL.rpart"),
                                  tmle_gbound = 1e-12,
                                  tmle_inference = "targeted_bootstrap",
                                  tmle_ablation = "current") {
  rlib_path <- "/home/sunhud/Projects/simulation_external_control/rlib"
  if (is.null(tmle_lib)) tmle_lib <- rlib_path
  library(tmle, lib.loc = tmle_lib)
  library(SuperLearner)

  set.seed(12345 + seed)
  n0 <- as.integer(control_ratio * n1)
  adat <- gen_data(
    n = n0 + n1, n0 = n0, p = p, nlats = nlats, lcor = lcor,
    lambda = lambda, imbalance_type = imbalance_type,
    shift_latent = shift_latent, diff_var = diff_var, diff_val = diff_val,
    trt_eff = trt_eff, prog = prog, prog_var = prog_var,
    hetero = hetero, hetero_var = hetero_var, hetero_eff = hetero_eff
  )
  true_att <- attr(adat, "true_att")
  X <- dplyr::select(adat, dplyr::starts_with("X"))
  fit <- tryCatch(
    ftmle_ablation(
      Y = adat$Y, A = adat$trt, W = X,
      Q_library = c("SL.glmnet", "SL.ranger", "SL.rpart"),
      g_library = tmle_g.SL.learners, gbound = tmle_gbound,
      prescreen = TRUE, B = B, inference = tmle_inference
    ),
    error = function(error) {
      message("TMLE error: ", conditionMessage(error))
      list(
        est = data.frame(method = "tmle", est = NA_real_, se = NA_real_,
                         lower = NA_real_, upper = NA_real_,
                         error_msg = conditionMessage(error)),
        ps = NULL
      )
    }
  )
  balance <- if (is.null(fit$ps)) {
    data.frame(ess = NA_real_, smd_m = NA_real_, smd_max = NA_real_,
               smd_ps = NA_real_, ks_m = NA_real_, ks_max = NA_real_,
               ks_ps = NA_real_)
  } else {
    smdEss(X = X, trt = adat$trt, ps = fit$ps)
  }

  dplyr::bind_cols(fit$est, balance) %>%
    dplyr::mutate(
      trt_eff = trt_eff, true_att = true_att, n1 = n1, n0 = n0,
      control_ratio = control_ratio, nlats = nlats, lcor = lcor,
      hetero = hetero, hetero_var = hetero_var, hetero_eff = hetero_eff,
      prog = prog, diff_var = paste0(diff_var, collapse = ","),
      diff_val = paste0(diff_val, collapse = ","),
      tmle_ablation = tmle_ablation, seed = seed
    )
}