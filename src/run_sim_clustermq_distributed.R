### Distributed prognostic-signal sensitivity simulation

library(clustermq)
library(dplyr)
library(SuperLearner)
options(clustermq.scheduler = "lsf")
here::i_am("src/run_sim_clustermq_distributed.R")

lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

seed_batches <- list(1:250, 251:500)
n1_values <- c(20, 40, 60, 100)
diff_values <- c(0, 0.5, 1.5)
trt_effects <- c(0, 0.5, 1.0)

methods_full <- c(
  "dml-superlearner",
  "tmle-superlearner-prescreen",
  "aipw-superlearner",
  "oracle",
  "G-superlearner",
  "psw-superlearner"
)

design_args <- list(
  p = 30,
  nlats = 3,
  imbalance_type = "latent_shift",
  shift_latent = 1,
  lcor = 0.30,
  lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
  nfolds = 3,
  hetero = FALSE,
  hetero_var = "X3",
  hetero_eff = 0.5,
  methods_full = methods_full
)

## These variables are continuous manifestations of all three latent factors.
## X13-X30 remain independent noise covariates in the adjustment set.
signal_vars <- c("X3", "X4", paste0("X", 7:12))

calibration_X <- generate_X_dist(
  n = 200000,
  p = design_args$p,
  nlats = design_args$nlats,
  lambda = design_args$lambda,
  lcor = design_args$lcor,
  imbalance_type = "none"
)

calibration_matrix <- as.matrix(calibration_X[signal_vars])
linear_raw <- rowSums(calibration_matrix)
nonlinear_raw <- rowSums(sin(calibration_matrix))

## Match the approximate prognostic variances documented for the existing
## linear and nonlinear scenarios.
target_var <- c(linear = 2.27, nonlinear = 2.54)
signal_scale <- c(
  linear = sqrt(target_var[["linear"]] / var(linear_raw)),
  nonlinear = sqrt(target_var[["nonlinear"]] / var(nonlinear_raw))
)

signal_sum <- paste(signal_vars, collapse = " + ")
linear_prog <- sprintf(
  "%.10f*(%s)",
  signal_scale[["linear"]],
  signal_sum
)
nonlinear_sum <- paste(sprintf("sin(%s)", signal_vars), collapse = " + ")
nonlinear_prog <- sprintf(
  "%.10f*(%s)",
  signal_scale[["nonlinear"]],
  nonlinear_sum
)

run_distributed_scenario <- function(prog, oracle_vars, scenario, seeds) {
  params_changed <- expand.grid(
    seed = seeds,
    n1 = n1_values,
    diff_val = diff_values,
    trt_eff = trt_effects,
    stringsAsFactors = FALSE
  )
  batch_start <- min(seeds)
  output_file <- sprintf("result_distributed_%s_%d.rds", scenario, batch_start)
  job_name <- sprintf("run_sim_distributed_%s_%d", scenario, batch_start)

  sim_out <- Q_rows(
    fun = one_sim,
    df = params_changed,
    const = c(
      list(
        control_ratio = 2,
        diff_var = "X3",
        prog = prog,
        prog_var = oracle_vars
      ),
      design_args
    ),
    seed = 2025,
    fail_on_error = FALSE,
    n_jobs = max(nrow(params_changed), 1000),
    template = list(
      walltime = 480,
      cores = 1,
      job_name = job_name,
      log_file = paste0(job_name, ".txt")
    ),
    pkgs = c("dplyr", "MASS"),
    export = list(
      generate_X_dist = generate_X_dist,
      gen_data = gen_data,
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

  saveRDS(sim_out, file = here::here("data", output_file))
  invisible(sim_out)
}

for (seeds in seed_batches) {
  run_distributed_scenario(
    prog = linear_prog,
    oracle_vars = signal_vars,
    scenario = "scenario1",
    seeds = seeds
  )

  run_distributed_scenario(
    prog = nonlinear_prog,
    oracle_vars = paste0("sin(", signal_vars, ")"),
    scenario = "scenario2",
    seeds = seeds
  )
}