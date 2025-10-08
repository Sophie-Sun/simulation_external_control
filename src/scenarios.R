### scenarios cases and set up
## tmle, input X matrix is the one hot encoder W
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 0.5, 1),
                              y_form = c("1*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                                         "2*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                                         "3*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9"),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3)
## result saved in "data/result_20250601.rds"

#############################################
## tmle, input X matrix is the one hot encoder W
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)

const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"))
## result saved in "data/result_20250630_X2.rds"

#############################################
## tmle, input X matrix is the one hot encoder W
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)

const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"))
## result saved in "data/result_20250630_logX2.rds"

## parameterrs need to be changed
## tmle, input X matrix is the original X, change V.g and V.Q into 3 folds
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)

const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"))
## result saved in "data/result_20250631_logX2.rds"

## parameterrs need to be changed
## tmle, input X matrix is the original X, change V.g and V.Q into 3 folds
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)

const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"))
## result saved in "data/result_20250631_X2.rds"


######################################
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1, 2),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "((X1 == 'N')*1.0 - 0.5)*((X5 == 'Y')*1.0 - 0.5) + X2 + 0.5*X3 + (X1 == 'N')*1.0",
             prog_var = c("X1", "X2", "X3", "X5"))
## result saved in "data/result_20250631_inter.rds"


### added G-computation based on glmnet
### add propensity score weighting based on cbps and glmnet (bootstrap to get CI base on 50 boots)
### run 3 scenarios:
### interaction:
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1, 2),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "((X1 == 'N')*1.0 - 0.5)*((X5 == 'Y')*1.0 - 0.5) + X2 + 0.5*X3 + (X1 == 'N')*1.0",
             prog_var = c("X1", "X2", "X3", "X5"))
## result saved in ""data/result_20250721_inter.rds" (not run?)


params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)

const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"))
## result saved in "data/result_20250721_X2.rds"

params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)

const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"))
## result saved in "data/result_20250721_logX2.rds"

### 08/13/2025: added G-estimation based on only external data, 
### both external and internal data, 
### added 3 methods, G-ext, G-superlearner, G-glmnet
### only run for these 3 methods
params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"),
             methods = c("G-ext", "G-superlearner", "G-glmnet"))
## result saved in "data/result_20250813_logX2.rds"

params_changed <- expand.grid(seed = 1:100,
                              diff_val = c(0, 1),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 3,
             prog = "(X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"),
             methods = c("G-ext", "G-superlearner", "G-glmnet"))
## result saved in "data/result_20250813_X2.rds"

#################################################
### 09/15/2025, added psw-superlearner,
### changed all superlearner folds back to 5
params_changed <- expand.grid(seed = 1:500,
                              diff_val = c(0, 1, 2),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 5,
             prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"),
             methods = c("dml", "tmle", "oracle", 
                         "G-ext", "G-superlearner", "G-glmnet",
                         "psw-cbps", "psw-glmnet", "psw-superlearner"))
## result saved in "data/result_202509015_logX2.rds"

params_changed <- expand.grid(seed = 1:500,
                              diff_val = c(0, 1, 2),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 5,
             prog = "(X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"),
             methods = c("dml", "tmle", "oracle", 
                         "G-ext", "G-superlearner", "G-glmnet",
                         "psw-cbps", "psw-glmnet", "psw-superlearner"))
## result saved in "data/result_20250915_X2.rds"


#################################################
### 10/07/2025, added psw-superlearner,
### added aipw simulation
params_changed <- expand.grid(seed = 1:500,
                              diff_val = c(0, 1, 2),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 5,
             prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"),
             methods = c("aipw-superlearner"))
## result saved in "data/result_20251007_logX2_aipw.rds"

params_changed <- expand.grid(seed = 1:500,
                              diff_val = c(0, 1, 2),
                              trt_eff = c(0, 2, 10),
                              stringsAsFactors = FALSE)
const = list(n = 150, n0 = 100, diff_var = "X3", p = 30, rho = 0.8,
             nfolds = 5,
             prog = "(X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
             prog_var = c("X1", "X2", "X3", "X4", "X9"),
             methods = c("aipw-superlearner"))
## result saved in "data/result_20251007_X2_aipw.rds"
