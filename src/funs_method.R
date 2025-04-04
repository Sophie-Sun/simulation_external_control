fdml <- function(Y, A, W, lrn_g, lrn_m, nfolds = 3){
  rdat <- cbind(Y = Y, A = A, W) %>% as.data.frame()
  dml_data <- double_ml_data_from_data_frame(rdat, y_col = "Y", 
                                             d_cols = "A", 
                                             x_cols = colnames(W))
  # lrn_m <- lrn(alg_m, predict_type = "prob")
  # lrn_g <- lrn(alg_g)
  m_dml <- DoubleMLIRM$new(dml_data, lrn_g, lrn_m, n_folds = nfolds, score = "ATTE")
  m_dml$fit()
  return(list(est = data.frame(method = "dml", est = m_dml$coef, se = m_dml$all_se)))
}


ftmle <- function(Y, A, W, lrn_g, lrn_m, nfolds = 3){
  rdat <- cbind(Y = Y, A = A, W) %>% as.data.frame()
  ml_g_task <- as_task_regr(rdat, target = "Y")
  ml_m_task <- as_task_classif(rdat[, -1], target = "A")
  cvn <- rsmp("cv", folds = nfolds)
  cvn$instantiate(ml_m_task)
  outcome_pred <- vector("list", nfolds)
  ps_pred <- vector("list", nfolds)
  for(ii in 1:nfolds){
    lrn_g$train(ml_g_task, row_ids = cvn$train_set(ii))
    lrn_m$train(ml_m_task, row_ids = cvn$train_set(ii))
    ## ids for predictions
    row_ids <- cvn$test_set(ii)
    outcome_pred0 <- lrn_g$predict_newdata(rdat[row_ids, ] %>% 
                                             mutate(A = 0))$response
    outcome_pred1 <- lrn_g$predict_newdata(rdat[row_ids, ] %>% 
                                             mutate(A = 1))$response
    outcome_pred[[ii]] <- data.frame(row_ids = row_ids,
                                     pred0 = outcome_pred0,
                                     pred1 = outcome_pred1)
    ps_pred[[ii]] <- data.frame(row_ids = row_ids,
                                ps = lrn_m$predict(ml_m_task,
                                                   row_ids = row_ids)$prob[,"1"])
  }
  pred_outcome <- outcome_pred %>% bind_rows() %>% arrange(row_ids)
  colnames(pred_outcome) <- c("row_ids", "Q0W", "Q1W")
  pred_ps <- ps_pred %>% bind_rows() %>% arrange(row_ids)
  ## feed into tmle model
  tmle_out <- 
    tmle(Y = Y, A = A, W = W, 
         family = "gaussian", fluctuation = "logistic",
         cvQinit = FALSE,
         Q = pred_outcome[, -1], 
         g1W = pred_ps[, 2])
  return(list(est = data.frame(method = "tmle", 
                    est = tmle_out$estimate$ATT$psi, 
                    se = sqrt(tmle_out$estimate$ATT$var.psi)),
              ps = pred_ps[, 2]))
         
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
                    g_model = c("gam", "cv_glmnet", "xgboost", "randomForest"), 
                    m_model = c("gam", "cv_glmnet", "xgboost", "randomForest"),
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
  
  lrn_g <- lrn(paste0("regr.", g_model))
  lrn_m <- lrn(paste0("classif.", g_model), predict_type = "prob")
  
  out_dml <- fdml(Y, A, W, lrn_g, lrn_m, nfolds = 3)$est
  out_tmle_list <- ftmle(Y, A, W, lrn_g, lrn_m, nfolds = 3)
  ps <- out_tmle_list$ps
  out_ps <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                   trt = A, ps = ps)
  return(list(ps = cbind(method = m_model, out_ps), 
              est = rbind(out_dml, out_tmle_list$est) %>% mutate(seed = seed)))
}
