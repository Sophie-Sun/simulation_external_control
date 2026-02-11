### implementing different methods
library(dplyr)
library(tidyr)
rlib_path <- "/home/sunhud/Projects/simulation_external_control/rlib"
library(DoubleML, lib.loc = rlib_path)
library(mlr3, lib.loc = rlib_path)
library(mlr3learners, lib.loc = rlib_path)
library(mlr3tuning, lib.loc = rlib_path)
library(mlr3pipelines, lib.loc = rlib_path)
library(mlr3extralearners, lib.loc = rlib_path)
library(tmle, lib.loc = rlib_path)
library(CBPS)
library(glmnet)
library(SuperLearner)

here::i_am("case_study/02_preprocessing_vars.R")
source(here::here("src/funs_method.R"))
adat <- readRDS(file = "data/analysis_imputed.rds")

W <- adat %>% dplyr::select(-ACRN, -TRT01P)
Y <- adat$ACRN
A <- 1.0*(adat$TRT01P == "AIN457 300 mg")

set.seed(2025)
result_psw <- psw(Y, A, W, method = c("superlearner"), R = 100)
result_G <- Gestm(Y, A, W, method = c("superlearner"))
result_aipw <- aipw(Y, A, W, method = c("superlearner"), R = 100)
result_dml <- fdml(Y, A, W)
result_tmle <- ftmle(Y, A, W)
