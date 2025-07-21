define_leaner <- function(learners = c("rpart", "cv_glmnet", "gam"), 
                          predict_type = "response",
                          resamp.folds = 5){
  if(predict_type == "response"){
    m_string <- paste0("regr.", learners)
    lrn_avg <- LearnerRegrAvg$new(id = "avg")
  }else if(predict_type == "prob"){
    m_string <- paste0("classif.", learners)
    lrn_avg <- LearnerClassifAvg$new(id = "avg")
  }
  lrn_avg$predict_type <- predict_type
  pipe_learners <- vector(mode = "list", length = length(learners))
  for(ii in 1:length(learners)){
    m_lrn <- lrn(m_string[ii], predict_type = predict_type)
    pipe_learners[[ii]] <- PipeOpLearnerCV$new(m_lrn, id = paste0("m", ii), 
                                               param_vals = list(resampling.folds = resamp.folds))
  }
  m_l0 <- gunion(pipe_learners)
  # Combine level 0 and "averager" learner
  m_l1 <- m_l0 %>>%
    PipeOpFeatureUnion$new(length(learners), id = "class1") %>>%
    lrn_avg
  # Turn into learner
  lrn_final <- GraphLearner$new(m_l1)
  ## define it as the learner to be used for the propensity score (m) for DoubleMLfit
  ml_m <- lrn_final$clone()
  return(ml_m)
}

fdml <- function(Y, A, W, nfolds = 3, resamp.folds = 5){
  ensemble_pipe_regr <- define_leaner(learners = c("rpart", "cv_glmnet", "gam"), 
                          predict_type = "response", resamp.folds = 2)
  ensemble_pipe_classif <- define_leaner(learners = c("rpart", "cv_glmnet", "gam"), 
                          predict_type = "prob", resamp.folds = 3)
  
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
  # browser()
  return(list(est = data.frame(method = "dml", est = m_dml$coef, se = m_dml$all_se),
              ps = m_dml$predictions$ml_m[, , 1]))
}


ftmle <- function(Y, A, W, nfolds = 3){
  # browser()
  ## feed into tmle model
  tmle_out <- 
    tmle(Y = Y, A = A, W = W, 
         family = "gaussian", fluctuation = "logistic",
         Q.SL.library = c("SL.glmnet", "SL.gam", "SL.rpart"),
         g.SL.library = c("SL.glmnet", "SL.gam", "SL.rpart"),
         prescreenW.g = F, V.Q = 2, V.g = 3)
  return(list(est = data.frame(method = "tmle", 
                    est = tmle_out$estimate$ATT$psi, 
                    se = sqrt(tmle_out$estimate$ATT$var.psi)),
              ps = tmle_out$g$g1W))
         
}


Gestm_onetime <- function(data){
  # browser()
  id_0 <- which(data[, "A"] == 0)
  id_1 <- which(data[, "A"] == 1)
  X_0 <- data %>% dplyr::select(-A, -Y) %>% slice(id_0)
  X_1 <- data %>% dplyr::select(-A, -Y) %>% slice(id_1)
  Y_0 <- data[id_0, "Y"]
  Y_1 <- data[id_1, "Y"]
  m_0 <- cv.glmnet(as.matrix(X_0), Y_0, family = "gaussian")
  Y_10 <- predict(m_0, newx = as.matrix(X_1), s = "lambda.1se")
  return(mean(Y_1) - mean(Y_10))
}

bootm <- function(data, func, R = 100){
  id_0 <- which(data[, "A"] == 0)
  id_1 <- which(data[, "A"] == 1)
  rboot <- rep(0, R)
  for(ii in 1:R){
    resamp_id <- c(sample(id_0, size = length(id_0), replace = T),
                   sample(id_1, size = length(id_1), replace = T))
    dat_new <- data %>% slice(resamp_id)
    rboot[ii] <- do.call(func, list(data = dat_new))
  }
  result <- list(t0 = do.call(func, list(data = data)),
                 t = rboot)
  return(result)
}

Gestm <- function(Y, A, W){
  adat <- cbind(Y, A, W) %>% as.data.frame()
  out_boot <- bootm(adat, Gestm_onetime, R = 100)
  return(list(est = data.frame(method = "G-model", 
                               est = out_boot$t0, 
                               se = sd(out_boot$t)),
              ps = rep(0.5, length(Y))))
  
}

psw_onetime_cbps <- function(data){
  fit <- npCBPS(A ~ ., data = data %>% dplyr::select(-Y) %>% mutate(A = factor(A)),
                ATT = 1)
  weights <- fit$weights
  return(coef(lm(Y ~ A, data = data, weights = weights))["A"])
}

psw_onetime_glmnet <- function(data){
  X <- data %>% dplyr::select(-A, -Y)
  fit <- cv.glmnet(as.matrix(X), data[, "A"], family = "binomial")
  ps <- predict(fit, newx = as.matrix(X), s = "lambda.1se", type = "response")
  ## weights for ATT
  weights <- 1.0*(data[, "A"] == 1) + (data[, "A"] == 0)*ps/(1 - ps)
  return(coef(lm(Y ~ A, data = data, weights = weights))["A"])
}

psw <- function(Y, A, W, method = c("cbps", "glmnet"), R = 100){
  adat <- cbind(Y, A, W) %>% as.data.frame()
  if(method == "cbps"){
    out_boot <- bootm(adat, psw_onetime_cbps, R = R)
    fit <- npCBPS(A ~ ., data = adat %>% dplyr::select(-Y) %>% mutate(A = factor(A)),
                  ATT = 1)
    weights <- fit$weights
    method <- "psw_cbps"
  }else{
    out_boot <- bootm(adat, psw_onetime_glmnet , R = R)
    X <- adat%>% dplyr::select(-A, -Y)
    fit <- cv.glmnet(as.matrix(X), adat[, "A"], family = "binomial")
    ps <- predict(fit, newx = as.matrix(X), s = "lambda.1se", type = "response")
    ## weights for ATT
    weights <- 1.0*(adat[, "A"] == 1) + (adat[, "A"] == 0)*ps/(1 - ps)
    method <- "psw_glmnet"
  }
  
  return(list(est = data.frame(method = method, 
                               est = out_boot$t0, 
                               se = sd(out_boot$t)),
              weights = weights))
  
}

foracle <- function(Y, A, W, prog_var){
  rdat <- cbind(Y = Y, A = A, W) %>% as.data.frame()
  forml <- paste("Y ~ ", paste(prog_var, collapse = "+"))
  m0 <- lm(as.formula(forml), data = rdat %>% filter(A == 0))
  adat1 <- rdat %>% dplyr::filter(A == 1)
  ## predicted outcome for treated patient if they take placebo
  Y0star <- predict(m0, newdata = adat1)
  mn <- mean(rdat$Y[rdat$A == 1]) - mean(Y0star)
  # browser()
  return(list(est = data.frame(method = "oracle", est = mn, se = 0),
              ps = rep(0.5, length(Y))))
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
  result <- cobalt::bal.tab(as.formula(paste0("trt ~", paste0(colnames(X), 
                                                              collapse = "+"))), 
                            stats = c("m", "ks"), data = adat,
                            s.d.denom = "treated",
                            weights = weights)
  n0 <- sum(trt == 0)
  n1 <- sum(trt == 1)
  if(missing(ps)){
    ps_diff <- NA
    sd_diff <- NA
    smd_ps <- NA
    ks_ps <- NA
  }else{
    ps_diff <- mean(ps[which(trt == 1)]) - mean(ps[which(trt == 0)])
    s0 <- sd(ps[which(trt == 0)])
    s1 <- sd(ps[which(trt == 1)])
    sd_diff <- sqrt((s0^2*(n0 -1) + s1^2*(n1 - 1))/(n0 + n1 - 2))
    smd_ps <- abs(ps_diff/sd_diff)
    ks_ps <- ks.test(ps[which(trt == 1)], 
                    ps[which(trt == 0)])$statistic
  }
  
  return(data.frame(ess = sum(result$Observations["Adjusted",]),
              smd_m = mean(abs(result$Balance[, "Diff.Adj"])),
              smd_max = max(abs(result$Balance[, "Diff.Adj"])),
              smd_ps = smd_ps,
              ks_m = mean(result$Balance[, "KS.Adj"]),
              ks_max = max(result$Balance[, "KS.Adj"]),
              ### ks for propensity score
              ks_ps = ks_ps))
}

one_sim <- function(n = 150, n0 = 100,
                    diff_var = c("X2", "X3", "X4"), diff_val = c(1, 1, 1),
                    trt_eff = 2,
                    prog = "(X1 == 'N') + X2*2 + 0.5*X3",
                    prog_var = c("X1", "X2", "X3"),
                    p = 30,
                    rho = 0.8, 
                    nfolds = 3, seed = 123456){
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
  
  lgr::get_logger("mlr3")$set_threshold("warn")
  lgr::get_logger("bbotk")$set_threshold("warn")
  
  set.seed(12345 + seed)
  adat <- gen_data(n = n, n0 = n0,
                   diff_var = diff_var, diff_val = diff_val,
                   trt_eff = trt_eff,
                   prog = prog,
                   prog_var = prog_var,
                   p = p,
                   rho = rho)
  # browser()
  xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
  ## transform X into matrix from data.frame
  form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
  W <- model.matrix(lm(form, data = adat))[, -1]
  Y <- adat$Y
  A <- adat$trt
  X <- adat %>% dplyr::select(starts_with("X"))
  
  out_dml_list <- fdml(Y, A, W, nfolds = nfolds)
  out_tmle_list <- tryCatch({
    ftmle(Y, A, W = X, nfolds = nfolds)
    # ftmle(Y, A, W, nfolds = nfolds)
  }, 
  error = function(cond){
    return(list(est = data.frame(method = "tmle", 
                                 est = NA, 
                                 se = NA),
                ps = NULL))
  })
  out_oracle_list <- foracle(Y, A, W = adat %>% dplyr::select(starts_with("X")), prog_var)
  out_gm_list <- Gestm(Y, A, W)
  out_psc_list <- psw(Y, A, W, method = c("cbps"), R = 50)
  out_psg_list <- psw(Y, A, W, method = c("glmnet"), R = 50)
  ps_dml <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                   trt = A, ps = out_dml_list$ps) 
  if(is.null(out_tmle_list$ps)){
    ps_tmle <- data.frame(ess = NA, smd_m = NA, smd_max = NA, smd_ps = NA, 
                          ks_m = NA, ks_max = NA, ks_ps = NA)
  }else{
    ps_tmle <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                      trt = A, ps = out_tmle_list$ps) 
  }
  ps_oracle <- data.frame(ess = NA, smd_m = NA, smd_max = NA, smd_ps = NA, 
                        ks_m = NA, ks_max = NA, ks_ps = NA)
  ps_gm <- data.frame(ess = NA, smd_m = NA, smd_max = NA, smd_ps = NA, 
                      ks_m = NA, ks_max = NA, ks_ps = NA)
  ps_psc <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                    trt = A, weights = out_psc_list$weights)
  ps_psg <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                    trt = A, weights = out_psg_list$weights)
  
  ## in result part, also add the smd, ks for raw data 
  ## add naive estimation, marginal difference, with CI from t distribution
  result <- rbind(out_dml_list$est, out_tmle_list$est, out_oracle_list$est,
                  out_gm_list$est, out_psc_list$est, out_psg_list$est) %>% 
    cbind(rbind(ps_dml, ps_tmle, ps_oracle, ps_gm, ps_psc, ps_psg))
  return(result %>% mutate(trt_eff = trt_eff,
                           prog = prog,
                           diff_var = paste0(diff_var, collapse = ","),
                           diff_val = paste0(diff_val, collapse = ","),
                           seed = seed))
}
