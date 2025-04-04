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

source(here::here("src/generate_X_dist.R"))
source(here::here("src/gen_data.R"))
source(here::here("src/funs_method.R"))

nrep <- 5
out_sim <- vector("list", nrep)
for(seed in 1:nrep){
  out_sim[[seed]] <- one_sim(n = 150, n0 = 100,
                  diff_var = c("X2", "X3", "X4"), diff_val = c(0.5, 0.1, -0.2),
                  y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
                  p = 30,
                  rho = 0.8, 
                  g_model = c("cv_glmnet"), 
                  m_model = c("cv_glmnet"),
                  nfolds = 3, seed = seed)
}

lapply(out_sim, function(xx) xx$est) %>%
  bind_rows() %>% group_by(method) %>% summarise(mean_est = mean(est),
                                                 sd_est = sd(est))

lapply(out_sim, function(xx) xx$ps) %>%
  bind_rows() %>% group_by(method) %>% summarise(mean_ess = mean(ess),
                                                 mean_smd = mean(smd),
                                                 mean_ks = mean(ks))


