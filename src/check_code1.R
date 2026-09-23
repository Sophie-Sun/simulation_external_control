### check to make sure if simulation function runs
## ============================================================
## Smoke test for simulation code
## ============================================================

here::i_am("src/check_code.R")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

library(dplyr)

set.seed(2026)

## ------------------------------------------------------------
## 1. Check generate_X_dist()
## ------------------------------------------------------------

n0_test <- 40
n1_test <- 20
n_test  <- n0_test + n1_test

A_test <- c(
  rep(0, n0_test),
  rep(1, n1_test)
)

X_test <- generate_X_dist(
  n = n_test,
  p = 30,
  nlats = 2,
  lambda = c(
    0.5, 0.6, 0.7,
    0.5, 0.6, 0.7
  ),
  lcor = 0.30,
  trt = A_test,
  imbalance_type = "latent_shift",
  shift_latent = 1,
  diff_val = 0
)

dim(X_test)
head(X_test[, 1:10])

table(X_test$X1)
table(X_test$X5)
table(X_test$X6)

attr(X_test, "factor_id")
dim(attr(X_test, "latent_Z"))
dim(attr(X_test, "L"))

## ------------------------------------------------------------
## 2. Check gen_data()
## ------------------------------------------------------------

prog_test <- paste0(
  "0.4*(X1 == 'Y') + ",
  "0.4*log1p(X2) + ",
  "0.4*X3 + ",
  "0.4*X4 + ",
  "0.4*(X5 == 'Y') + ",
  "0.3*X9 + ",
  "0.3*X10"
)

prog_var_test <- c(
  "X1", "X2", "X3",
  "X4", "X5",
  "X9", "X10"
)

dat_test <- gen_data(
  n = n_test,
  n0 = n0_test,
  p = 30,
  
  nlats = 2,
  lambda = c(
    0.5, 0.6, 0.7,
    0.5, 0.6, 0.7
  ),
  lcor = 0.30,
  
  imbalance_type = "latent_shift",
  shift_latent = 1,
  diff_val = 0.5,
  
  trt_eff = 2,
  
  prog = prog_test,
  prog_var = prog_var_test
)

dim(dat_test)
head(dat_test)

table(dat_test$trt)
summary(dat_test$Y)

prog_lp_test <- with(
  dat_test,
  eval(parse(text = prog_test))
)

summary(prog_lp_test)
sd(prog_lp_test)

## ------------------------------------------------------------
## 3. Objects for estimator tests
## ------------------------------------------------------------

Y <- dat_test$Y
A <- dat_test$trt
xnames_raw <- dat_test %>% dplyr::select(starts_with("X")) %>% colnames()
form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
W <- model.matrix(lm(form, data = dat_test))[, -1]
X <- dat_test %>%
  dplyr::select(starts_with("X"))

dim(W)
length(Y)
length(A)
table(A)

true_att <- attr(dat_test, "true_att")

## ------------------------------------------------------------
## 4a. Check DML
## ------------------------------------------------------------

set.seed(1001)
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

res_dml <- fdml(
  Y = Y,
  A = A,
  W = W,
  nfolds = 2,
  resamp.folds1 = 2,
  resamp.folds2 = 2,
  learners = c(
    "rpart",
    "cv_glmnet", "ranger"
  )
)

res_dml$est
summary(res_dml$ps)


## ------------------------------------------------------------
## 4b. Check TMLE
## ------------------------------------------------------------

set.seed(1002)

res_tmle <- ftmle(
  Y = Y,
  A = A,
  W = W,
  
  nfolds1 = 2,
  nfolds2 = 2,
  
  SL.learners = c(
    "SL.glmnet",
    "SL.rpart"
  ),
  
  prescreen = TRUE
)

res_tmle$est
summary(res_tmle$ps)


## ------------------------------------------------------------
## 5. Check one_sim()
## ------------------------------------------------------------

set.seed(123)

res_one <- one_sim(
  n1 = 20,
  control_ratio = 2,
  
  diff_var = "X3",
  diff_val = 0.5,
  
  trt_eff = 2,
  
  prog = prog_test,
  prog_var = prog_var_test,
  
  p = 30,
  
  nlats = 2,
  lambda = c(
    0.5, 0.6, 0.7,
    0.5, 0.6, 0.7
  ),
  lcor = 0.30,
  
  imbalance_type = "latent_shift",
  shift_latent = 1,
  
  nfolds = 2,
  
  seed = 123,
  
  methods = c(
    "dml-superlearner",
    "tmle-superlearner-prescreen",
    "G-superlearner",
    "psw-superlearner",
    "oracle",
    "aipw-superlearner"
  )
)

res_one
str(res_one)