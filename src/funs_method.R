fdml <- function(Y, A, W, nfolds = 3){
  ##create ensemble learners with 4 learners
  graph_ensemble_regr = gunion(list(
    po("learner", lrn("regr.cv_glmnet", s = "lambda.min")),
    po("learner", lrn("regr.gam")),
    po("learner", lrn("regr.xgboost")),
    po("learner", lrn("regr.randomForest"))
  )) %>>%
    po("regravg", 4)
  
  # For classification (nuisance part ml_m)
  graph_ensemble_classif = gunion(list(
    po("learner", lrn("classif.cv_glmnet", s = "lambda.min")),
    po("learner", lrn("classif.gam")),
    po("learner", lrn("classif.xgboost")),
    po("learner", lrn("classif.randomForest"))
  )) %>>%
    po("classifavg", 4)
  
  ##create new instance graph learner
  ensemble_pipe_regr = as_learner(graph_ensemble_regr)
  ensemble_pipe_classif = as_learner(graph_ensemble_classif)
  rdat <- cbind(Y = Y, A = A, W) %>% as.data.frame()
  dml_data <- double_ml_data_from_data_frame(rdat, y_col = "Y", 
                                             d_cols = "A", 
                                             x_cols = colnames(W))
  m_dml <- DoubleMLIRM$new(dml_data, 
                           ml_g = ensemble_pipe_regr,
                           ml_m = ensemble_pipe_classif,  
                           n_folds = nfolds, 
                           score = "ATTE")
  m_dml$fit(store_predictions = TRUE, store_models = TRUE)
  
  return(list(est = data.frame(method = "dml", est = m_dml$coef, se = m_dml$all_se),
              ps = m_dml$predictions$ml_m[, , 1]))
}


ftmle <- function(Y, A, W, nfolds = 3){
  # browser()
  ## feed into tmle model
  tmle_out <- 
    tmle(Y = Y, A = A, W = W, 
         family = "gaussian", fluctuation = "logistic",
         Q.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
         g.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
         # Q.SL.library = c("SL.glmnet"), 
         # g.SL.library = c("SL.glmnet"), 
         # V.Q = nfolds, V.g = nfolds, 
         ## if prescreenW.g set to False, model 
         prescreenW.g = T)
  return(list(est = data.frame(method = "tmle", 
                    est = tmle_out$estimate$ATT$psi, 
                    se = sqrt(tmle_out$estimate$ATT$var.psi)),
              ps = tmle_out$g$g1W))
         
}

#' Calculate Effective Sample Size and Standardized Mean Differences
smdEss <- function(X, trt, ps, weights) {
  if(missing(ps) & missing(weights)){
    stop("need either propensity score or weights")
  } else if(missing(weights)){
    ## weights for ATT
    weights <- 1.0*(trt == 1) + (trt == 0)*ps/(1 - ps)
  }
  adat <- cbind(X, trt = trt, weights = weights)
  result <- cobalt::bal.tab(as.formula(paste0("trt ~", paste0(colnames(X), collapse = "+"))), 
                            stats = c("m", "ks"), data = adat,
                            s.d.denom = "treated",
                            weights = weights)
  
  return(data.frame(ess = sum(result$Observations["Adjusted",]),
              smd = mean(abs(result$Balance[, "Diff.Adj"])),
              ks = mean(result$Balance[, "KS.Adj"])))
}

one_sim <- function(n = 150, n0 = 100,
                    diff_var = c("X2", "X3", "X4"), diff_val = c(1, 1, 1),
                    y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
                    p = 30,
                    rho = 0.8, 
                    nfolds = 3, seed = 123456){
  # library(DoubleML, lib.loc = here::here("rlib"))
  # library(mlr3, lib.loc = here::here("rlib"))
  # library(mlr3learners, lib.loc = here::here("rlib"))
  # library(mlr3tuning, lib.loc = here::here("rlib"))
  # library(mlr3pipelines, lib.loc = here::here("rlib"))
  # library(mlr3extralearners, lib.loc = here::here("rlib"))
  # library(dplyr)
  
  set.seed(123456 + seed)
  adat <- gen_data(n = n, n0 = n0,
                   diff_var = diff_var, diff_val = diff_val,
                   y_form = y_form,
                   p = p,
                   rho = rho)
  xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
  ## transform X into matrix from data.frame
  form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
  W <- model.matrix(lm(form, data = adat))[, -1]
  Y <- adat$Y
  A <- adat$trt
  
  out_dml_list <- fdml(Y, A, W, nfolds = nfolds)
  out_tmle_list <- ftmle(Y, A, W, nfolds = nfolds)
  ps_dml <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                   trt = A, ps = out_dml_list$ps) 
  ps_tmle <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                    trt = A, ps = out_tmle_list$ps) 
  result <- rbind(out_dml_list$est, out_tmle_list$est) %>% cbind(rbind(ps_dml, ps_tmle))
  return(result %>% mutate(y_form = y_form, 
                           diff_var = paste0(diff_var, collapse = ","),
                           diff_val = paste0(diff_val, collapse = ","),
                           seed = seed))
}
