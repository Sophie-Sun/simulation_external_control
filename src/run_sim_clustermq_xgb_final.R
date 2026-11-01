### Final latent-shift simulation with xgboost in the ensembles
### (DML: rpart + cv_glmnet + xgboost; SuperLearner: SL.glmnet + SL.xgb + SL.rpart),
### latent imbalance diff_val = 0, 1, 2, and two TMLE variants:
###   - tmle-superlearner-prescreen:        xgboost in both Q and g
###   - tmle-superlearner-prescreen-gnoxgb: xgboost in Q only (g: SL.glmnet + SL.rpart)
### xgboost hyperparameters are set in SL.xgb() and define_leaner() (src/funs_method.R);
### see src/tune_xgb_hyperparameters.R.
###
### Usage:
###   Rscript src/run_sim_clustermq_xgb_final.R <linear|nonlinear> [seed_start] [seed_end] [n_workers] [xgb_final|xgb_final_ps01]
###   e.g. Rscript src/run_sim_clustermq_xgb_final.R linear 1 1 10       # smoke test (36 rows)
###        Rscript src/run_sim_clustermq_xgb_final.R linear 1 250
###        Rscript src/run_sim_clustermq_xgb_final.R linear 251 500
### Run the master inside tmux/screen and keep it alive until it finishes. Worker logs:
### logs/xgb_final_<scenario>_<seed_start>/worker_<index>.log
###
### The default xgb_final configuration uses 1e-12 for DML/TMLE and no bound for AIPW/PSW.
### xgb_final_ps01 is an optional sensitivity run with a common [0.01, 0.99] bound.
### Results: data/xgb_final/result_latent_<scenario>_<result_tag>_<seed_start>.rds

library(clustermq)
library(dplyr)
library(SuperLearner)
options(clustermq.scheduler = Sys.getenv("CLUSTERMQ_SCHEDULER", "lsf"))
here::i_am("src/run_sim_clustermq_xgb_final.R")

lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

args <- commandArgs(trailingOnly = TRUE)
scenario <- if(length(args) >= 1) args[1] else "linear"
seed_start <- if(length(args) >= 2) as.integer(args[2]) else 1L
seed_end <- if(length(args) >= 3) as.integer(args[3]) else 500L
## Number of LSF workers; each worker processes many rows in turn. Keep this well below the
## number of rows: one worker per row floods LSF, and workers that start after the master has
## finished exit with code 1 (too many exits close the nodes).
n_workers <- if(length(args) >= 4) as.integer(args[4]) else 200L
result_tag <- if(length(args) >= 5) args[5] else "xgb_final"
stopifnot(scenario %in% c("linear", "nonlinear"), seed_start >= 1,
          seed_start <= seed_end, n_workers >= 1,
          result_tag %in% c("xgb_final", "xgb_final_ps01"))
result_dir <- here::here("data", "xgb_final")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
result_path <- file.path(result_dir, sprintf("result_latent_%s_%s_%d.rds",
                                           scenario, result_tag, seed_start))
if (file.exists(result_path)) stop("Refusing to overwrite existing results: ", result_path)

log_dir <- here::here("logs", paste0(result_tag, "_", scenario, "_", seed_start))
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

## X2 term contributes ~30% of the total prognostic variance in both scenarios
prog_setting <- list(
  linear = list(prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
                prog_var = c("X1", "X2", "X3", "X4", "X9")),
  nonlinear = list(prog = "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9",
                   prog_var = c("X1", "log(X2)", "X3", "X4", "X9"))
)[[scenario]]

params_changed <- expand.grid(
  seed = seed_start:seed_end,
  n1 = c(20, 40, 60, 100),
  diff_val = c(0, 1, 2),       # no / moderate / high latent imbalance
  trt_eff = c(0, 0.5, 1.0),    # null / medium / strong
  stringsAsFactors = FALSE
)

methods_full <- c("dml-superlearner",
                  "tmle-superlearner-prescreen",
                  "tmle-superlearner-prescreen-gnoxgb",
                  "aipw-superlearner",
                  "oracle",
                  "G-superlearner",
                  "psw-superlearner")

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
    tmle_gbound = 1e-12,
    dml_trim = 1e-12,
    ps_bound = if (result_tag == "xgb_final_ps01") 0.01 else NULL,
    methods_full = methods_full
  ),
  seed = 2025,
  fail_on_error = FALSE,
  n_jobs = min(nrow(params_changed), n_workers),
  log_worker = TRUE,
  template = list(
    walltime = 720,  # minutes; ~45 rows x ~5-10 min per worker with 200 workers
    cores = 1,
    job_name = paste0("run_sim_xgb_final_", scenario),
    ## %I = LSF array index: one stdout/stderr log per worker
    log_file = file.path(log_dir, "worker_%I.log")
  ),
  pkgs = c("dplyr", "MASS"),
  export = list(
    generate_X_dist = generate_X_dist,
    clip_ps = clip_ps,
    gen_data = gen_data,
    SL.xgb = SL.xgb,
    predict.SL.xgb = predict.SL.xgb,
    make_xgb_learner = make_xgb_learner,
    define_leaner = define_leaner,
    fdml = fdml,
    ftmle = ftmle,
    smdEss = smdEss,
    foracle = foracle,
    Gestm_onetime = Gestm_onetime,
    bootm = bootm,
    Gestm = Gestm,
    psw_onetime_cbps = psw_onetime_cbps,
    psw_onetime_glmnet = psw_onetime_glmnet,
    psw_onetime_superlearner = psw_onetime_superlearner,
    psw = psw,
    aipw = aipw,
    aipw_onetime_superlearner = aipw_onetime_superlearner
  )
)

saveRDS(sim_out, file = result_path)
