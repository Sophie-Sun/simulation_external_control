### TMLE-only rerun of the xgboost simulation with tmle's default gbound (5/sqrt(n)/log(n))
### instead of gbound = 1e-12; same seeds/design as run_sim_clustermq_xgboost.R for paired comparison.
###
### Usage:
###   Rscript src/tmle_run_sim_clustermq_xgb_gbound.R <linear|nonlinear> [seed_start] [seed_end]

library(clustermq)
library(dplyr)
library(SuperLearner)
options(clustermq.scheduler = "lsf")
here::i_am("src/tmle_run_sim_clustermq_xgb_gbound.R")

lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

args <- commandArgs(trailingOnly = TRUE)
scenario <- if(length(args) >= 1) args[1] else "linear"
seed_start <- if(length(args) >= 2) as.integer(args[2]) else 1L
seed_end <- if(length(args) >= 3) as.integer(args[3]) else 100L
stopifnot(scenario %in% c("linear", "nonlinear"), seed_start <= seed_end)

prog_setting <- list(
  linear = list(prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
                prog_var = c("X1", "X2", "X3", "X4", "X9")),
  nonlinear = list(prog = "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9",
                   prog_var = c("X1", "log(X2)", "X3", "X4", "X9"))
)[[scenario]]

params_changed <- expand.grid(
  seed = seed_start:seed_end,
  n1 = c(20, 40, 60, 100),
  diff_val = c(0, 0.5, 1.5),
  trt_eff = c(0, 0.5, 1.0),
  stringsAsFactors = FALSE
)

sim_out <- Q_rows(
  fun = one_sim,
  df = params_changed,
  const = list(
    control_ratio = 2,
    diff_var = "X3",
    p = 30,
    nlats = 3,
    imbalance_type = "latent_shift",
    shift_latent = 1,
    lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    nfolds = 3,
    prog = prog_setting$prog,
    prog_var = prog_setting$prog_var,
    hetero = FALSE,
    hetero_var = "X3",
    hetero_eff = 0.5,
    tmle_gbound = NULL,   # NULL -> tmle default bound
    methods_full = c("tmle-superlearner-prescreen")
  ),
  seed = 2025,
  fail_on_error = FALSE,
  n_jobs = max(nrow(params_changed), 1000),
  template = list(
    walltime = 480,
    cores = 1,
    job_name = paste0("tmle_gbound_", scenario),
    log_file = paste0("tmle_gbound_", scenario, ".txt")
  ),
  pkgs = c("dplyr", "MASS"),
  export = list(
    generate_X_dist = generate_X_dist,
    gen_data = gen_data,
    SL.xgb = SL.xgb,
    predict.SL.xgb = predict.SL.xgb,
    ftmle = ftmle,
    smdEss = smdEss
  )
)

saveRDS(sim_out, file = here::here(sprintf("data/result_latent_%s_xgb_tmle_defaultgbound_1011_%d.rds",
                                           scenario, seed_start)))
