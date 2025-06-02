library(DoubleML, lib.loc = here::here("rlib"))
library(mlr3, lib.loc = here::here("rlib"))
library(mlr3learners, lib.loc = here::here("rlib"))
library(mlr3tuning, lib.loc = here::here("rlib"))
library(mlr3pipelines, lib.loc = here::here("rlib"))
library(mlr3extralearners, lib.loc = here::here("rlib"))
library(dplyr)
library(clustermq)

# surpress messages from mlr3 package during fitting
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/gen_data.R"))
source(here::here("src/funs_method.R"))

nrep <- 1
out_sim <- vector("list", nrep)
for(seed in 1:nrep){
  out_sim[[seed]] <- one_sim(n = 150, n0 = 100,
                             diff_var = c("X3"),
                             diff_val = c(1),
                             y_form = "2*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                  p = 30,
                  rho = 0.8, 
                  nfolds = 3, seed = seed)
}

out_sim

