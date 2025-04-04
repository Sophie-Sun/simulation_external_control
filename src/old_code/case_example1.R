### case example to check the function ess and smd
library(dplyr)
library(ggplot2)
library(cobalt)
library(mboost)
library(glmnet)
library(splitTools, lib.loc = here::here("rlib"))

here::i_am("src/case_example1.R")
source("src/generate_X_dist.R")
source("src/gen_data.R")
source("src/funs_pred.R")
source("src/funs_esssmd.R")
source("src/funs_dml.R")


### generate from pre-specified distribution
## this is a case with small overlap of propensity score < 50% for trt = 1, 
## since X2, X3, X4, X5 are highly correlated
adat <- gen_data(n = 150, n0 = 100,
                 diff_var = c("X2", "X3", "X4"), diff_val = c(1, 1, 1),
                 y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + X9",
                 p = 30,
                 rho = 0.8)

X <- adat %>% select(starts_with("X"))
trt <- adat$trt
y <- adat$Y
prediction <- predGlmnet(X = X, y = trt, X_test = X, y_type = c("binary"))
result_ps <- smdEss(X = X, trt = trt, ps = prediction)
smd <- result_ps$smd
ess <- result_ps$ess

m_rep <- 2
ids <- splitTools::create_folds(y = as.factor(trt), k = 5L, m_rep = 2L, seed = 2025)

result <- dml(X = X, trt = trt, y = y, ids = ids[1:5], ps_model = "predGlmnet", m0_model = "predGlmnet")
result$theta
result <- dml(X = X, trt = trt, y = y, ids = ids[1:5], ps_model = "predGlmboost", m0_model = "predGlmboost")
result$theta
result <- dml(X = X, trt = trt, y = y, ids = ids[1:5], ps_model = "predGamboost", m0_model = "predGamboost")
result$theta
result_ps <- smdEss(X = X, trt = trt, ps = result$ps)
smd <- result_ps$smd
ess <- result_ps$ess
smd
ess
