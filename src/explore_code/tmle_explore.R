set.seed(2024+1000)
adat <- gen_data(n = 150, n0 = 100,
                 diff_var = c("X2", "X3", "X4"), diff_val = c(0, 0, 0),
                 y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + X9",
                 p = 30,
                 rho = 0.8)

W <- adat %>% select(starts_with("X")) 
A <- adat$trt
Y <- adat$Y

m1 <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       Q.SL.library = c("SL.glm", "tmle.SL.dbarts2", "SL.glmnet"), 
       g.SL.library = c("SL.glm", "tmle.SL.dbarts.k.5"), 
       V.Q = 3, V.g = 3, 
       prescreenW.g = FALSE)



m2 <- tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
           # Q.SL.library = c("SL.glmnet"), 
           # g.SL.library = c("SL.glmnet"), 
           Q.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
           g.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
           V.Q = 3, V.g = 3, 
           prescreenW.g = FALSE)



