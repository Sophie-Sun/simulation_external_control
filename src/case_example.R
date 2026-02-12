## an example of generating data

library(dplyr)
library(ggplot2)
library(boot)

here::i_am("src/case_example.R")
source("src/generate_X_dist.R")
source("src/gen_data.R")
source("src/funs_method.R")

### generate from pre-specified distribution
## this is a case with small overlap of propensity score < 50% for trt = 1, 
## since X2, X3, X4, X5 are highly correlated
set.seed(2025)
adat <- gen_data(n = 150, n0 = 100,
                 diff_var = c("X3"),
                 diff_val = c(1),
                 trt_eff = 2,
                 prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                 prog_var = c("X1", "X2", "X3", "X4", "X9"))

xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
## transform X into matrix from data.frame
form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
W <- model.matrix(lm(form, data = adat))[, -1]
Y <- adat$Y
A <- adat$trt
X <- adat %>% dplyr::select(starts_with("X"))

Gestm(Y, A, W)
psw(Y, A, W, method = c("cbps"), R = 2)
psw(Y, A, W, method = c("glmnet"), R = 10)
psw(Y, A, W, method = c("superlearner"), R = 2)

aipw(Y, A, W, method = c("superlearner"), R = 2)

one_sim(n = 150, n0 = 100, diff_var = c("X3"),
        diff_val = c(1),
        trt_eff = 2,
        prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
        prog_var = c("X1", "X2", "X3", "X4", "X9"),
        p = 30,
        rho = 0.8, 
        nfolds = 5, seed = 123456,
        methods = c("tmle-superlearner"))
                    


## change X2 to X7 with overlap < 80%, good separate
## for "X7 = 4" will lead to complete separation
adat <- gen_data(n = 150, n0 = 100,
                 diff_var = "X7", diff_val = 2,
                 y_form = "0.5*trt + (X1 == 'N') + 4*X7 + 0.5*X3")

adat <- gen_data(n = 150, n0 = 100,
                 diff_var = "X7", diff_val = -2,
                 y_form = "0.05*trt + 1*(X1 == 'N') + 0.02*X7 + 0.5*X3",
                 p = 30)

### overlap of ps score calculation if consider all covariates
## propensity score weighting
covars_base <- adat %>% select(starts_with("X")) %>% colnames()
#Generating propensity score weights for the ATT
W.out <- WeightIt::weightit(as.formula(paste0("trt ~ ", paste0(covars_base, collapse = "+"))),
                            data = adat,
                            method = "glm",
                            estimand = "ATT")
cobalt::love.plot(W.out, binary = "std", thresholds = c(m = .1))

## propensity score overlap
cobalt::bal.plot(W.out, var.name = "prop.score",
                 which = "unadjusted", mirror = TRUE,
                 type = "histogram", colors = c("white", "black"))

## check outcome model
o_m <- glm(Y ~ ., data = adat)
summary(o_m)

## looks like overall the outcome model all runs very well?

