### Revised simulation using clustermq
### Main updates from SimulationDesign.html:
### - fixed 30 covariates
### - X1-X6 generated from latent factors
### - fixed treated:control ratio = 1:2
### - sample sizes vary by treated n1
### - 2 imbalance levels
### - null / medium / strong treatment effects
### - heterogeneity implemented but OFF in main factorial design initially

library(clustermq)
library(dplyr)
library(SuperLearner)
options(clustermq.scheduler = "lsf")
here::i_am("src/run_sim_clustermq_nonlinear.R")

lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

## Main design.
## n1 is the treated sample size; n0 = 2*n1 is enforced in one_sim().
## I skip n1=80 initially, consistent with the HTML note that 80 and 100
## may not add much distinction. Add 80 back if desired.
params_changed <- expand.grid(
  seed = 1:100,
  n1 = c(20, 40, 60, 100),   #c(20, 40, 60, 100)
  diff_val = c(0, 0.5, 1.5),      # no / moderate / high latent imbalance
  trt_eff = c(0, 0.5, 1.0),    # null / medium / strong; (0, 0.3, 0.6) standardized effect
  stringsAsFactors = FALSE
)

# method <- c("dml-superlearner")
# Potentially restore other methods after validating the revised DGM:
# methods_full <- c("dml-superlearner",
#              "tmle-superlearner-prescreen",
#              "aipw-superlearner",
#              "oracle",
#              "G-superlearner",
#              "psw-superlearner")
methods_full <- c("tmle-superlearner-prescreen")


sim_out <- Q_rows(
  fun = one_sim,
  df = params_changed,
  const = list(
    control_ratio = 2,             # treated:control = 1:2
    diff_var = "X3",              # prognostic continuous covariate
    p = 30,
    nlats = 3,                     # later HTML thought: use 3 factors as in example
    imbalance_type = "latent_shift",
    shift_latent = 1,
    lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    nfolds = 3,
    
    ## two prognostic scenrios, X2 terms contributes to ~ 30% total prognostic variance
    # # Linear / easier functional form
    # prog_linear <- "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9"
    # # Nonlinear / misspecified for a model using linear X2
    # prog_log <- "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9"

    prog = "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9",
    prog_var = c("X1", "log(X2)", "X3", "X4", "X9"),
    
    ## Heterogeneity is supported in gen_data/one_sim but not included
    ## in the first full factorial run. Validate homogeneous results first.
    hetero = FALSE,
    hetero_var = "X3",
    hetero_eff = 0.5,
    
    methods_full = methods_full
  ),
  seed = 2025,
  fail_on_error = FALSE,
  n_jobs = max(nrow(params_changed), 1000),
  template = list(
    walltime = 480,
    cores = 1,
    job_name = "run_sim_latent",
    log_file = "run_sim_latent.txt"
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

saveRDS(sim_out, file = here::here("data/result_latent_nonlinear_tmle_0930.rds"))
