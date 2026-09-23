library(DoubleML, lib.loc = here::here("rlib"))
library(mlr3, lib.loc = here::here("rlib"))
library(mlr3learners, lib.loc = here::here("rlib"))
library(mlr3tuning, lib.loc = here::here("rlib"))
library(mlr3pipelines, lib.loc = here::here("rlib"))
library(mlr3extralearners, lib.loc = here::here("rlib"))
library(dplyr)
library(clustermq)
library(CBPS)
library(glmnet)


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
                             diff_val = c(0),
                             trt_eff = 2,
                             prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                             prog_var = c("X1", "X2", "X3", "X4", "X9"),
                  p = 30,
                  rho = 0.8, 
                  nfolds = 3, seed =  2,
                  # c("dml-superlearner", "dml-glmnet",
                  #   "tmle-superlearner", "tmle-glmnet", 
                  #   "tmle-superlearner-prescreen", "tmle-glmnet-prescreen", 
                  #   "oracle", 
                  #   "G-superlearner", "G-glmnet",
                  #   "psw-glmnet", "psw-superlearner"),
                  c("tmle-superlearner", "tmle-glmnet", 
                    "tmle-superlearner-prescreen", "tmle-glmnet-prescreen"))
}
out_sim




