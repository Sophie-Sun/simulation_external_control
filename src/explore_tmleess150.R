### explore the cases when tmle has ps = 1/3
source(here::here("src/generate_X_dist.R"))
source(here::here("src/gen_data.R"))
source(here::here("src/funs_method.R"))
source(here::here("src/source_tmle.R"))

n = 150 
n0 = 100
diff_var = c("X3")
diff_val = c(1)
trt_eff = 2
prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9"
prog_var = c("X1", "X2", "X3", "X4", "X9")
p = 30
rho = 0.8
nfolds = 3 
seed =  2

set.seed(12345 + seed)
adat <- gen_data(n = n, n0 = n0,
                 diff_var = diff_var, diff_val = diff_val,
                 trt_eff = trt_eff,
                 prog = prog,
                 prog_var = prog_var,
                 p = p,
                 rho = rho)

xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
## transform X into matrix from data.frame
form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
W <- model.matrix(lm(form, data = adat))[, -1]
Y <- adat$Y
A <- adat$trt
X <- adat %>% dplyr::select(starts_with("X"))

tmle_wide <- 
  tmle1(Y = Y, A = A, W = W, 
       family = "gaussian", fluctuation = "logistic",
       Q.SL.library = c("SL.glmnet", "SL.gam", "SL.rpart"),
       g.SL.library = c("SL.glmnet", "SL.gam", "SL.rpart"),
       prescreenW.g = T,
       V.Q = nfolds, V.g = nfolds)

tmle_orig <- 
  tmle(Y = Y, A = A, W = X, 
       family = "gaussian", fluctuation = "logistic",
       Q.SL.library = c("SL.glmnet", "SL.gam", "SL.rpart"),
       g.SL.library = c("SL.glmnet", "SL.gam", "SL.rpart"),
       prescreenW.g = T)

tmle_wide$g$g1W
tmle_orig$g$g1W
