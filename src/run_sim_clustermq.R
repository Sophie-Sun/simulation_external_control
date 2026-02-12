### simulation using clustermq
library(clustermq)
library(dplyr)
library(SuperLearner)
options(clustermq.scheduler = "lsf")
here::i_am("src/run_sim_clustermq.R")

# surpress messages from mlr3 package during fitting
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/gen_data.R"))
source(here::here("src/funs_method.R"))

## parameterrs need to be changed
# params_changed <- expand.grid(seed = 1,
#                               diff_val = c(0, 1),
#                               trt_eff = c(0, 2),
#                               stringsAsFactors = FALSE)
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1, 2),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)

# methods <- c("dml", "tmle", "oracle", 
# "G-ext", "G-superlearner", "G-glmnet",
# "psw-cbps", "psw-glmnet", "psw-superlearner", "aipw-superlearner")

methods <- c("dml-superlearner", "dml-glmnet",
             "tmle-superlearner", "tmle-glmnet",
             "tmle-superlearner-prescreen", "tmle-glmnet-prescreen",
             "oracle",
             "G-superlearner", "G-glmnet",
             "psw-glmnet", "psw-superlearner")

sim_out <- Q_rows(fun = one_sim,
                  df = params_changed,
                  const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
                               nfolds = 5,
                               prog = "(X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
                               prog_var = c("X1", "X2", "X3", "X4", "X9"),
                               methods = methods),
                  seed = 2025,
                  fail_on_error = FALSE,
                  n_jobs = nrow(params_changed),
                  template = list(
                    walltime = 480,
                    cores = 4,
                    job_name = "run_sim1",
                    log_file = "run_sim1.txt"),
                  #### package names
                  pkgs = c( "dplyr"),
                  export = list(
                    generate_X_dist = generate_X_dist,
                    gen_data = gen_data,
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
                  ))

saveRDS(sim_out, file = here::here("data/result_20260209_X2.rds"))

