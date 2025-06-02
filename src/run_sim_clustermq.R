### simulation using clustermq
library(clustermq)
library(dplyr)
options(clustermq.scheduler = "lsf")
here::i_am("src/run_sim_clustermq.R")

# surpress messages from mlr3 package during fitting
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/gen_data.R"))
source(here::here("src/funs_method.R"))

## parameterrs need to be changed
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 0.5, 1),
                              y_form = c("1*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                                         "2*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                                         "3*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9"),
                              stringsAsFactors = FALSE)


sim_out <- Q_rows(fun = one_sim,
                  df = params_changed,
                  const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
                               nfolds = 3),
                  seed = 2025,
                  fail_on_error = FALSE,
                  n_jobs = nrow(params_changed),
                  template = list(
                    walltime = 480,
                    cores = 4,
                    job_name = "run_sim",
                    log_file = "run_sim.txt"),
                  #### package names
                  pkgs = c( "dplyr"),
                  export = list(
                    generate_X_dist = generate_X_dist,
                    gen_data = gen_data,
                    define_leaner = define_leaner,
                    fdml = fdml,
                    ftmle = ftmle,
                    smdEss = smdEss
                  ))

saveRDS(sim_out, file = here::here("data/result_20250601.rds"))

