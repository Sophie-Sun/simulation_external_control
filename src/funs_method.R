
## xgboost via xgb.train (stable across xgboost versions); keep hyperparameters in sync with define_leaner()
## Hyperparameters chosen by src/tune_xgb_hyperparameters.R (reports/xgb_tuning/)
SL.xgb <- function(Y, X, newX, family, obsWeights = rep(1, length(Y)),
                   nrounds = 200, max_depth = 1, eta = 0.05, min_child_weight = 5,
                   subsample = 0.8, ...){
  x <- model.matrix(~ . - 1, data = as.data.frame(X))
  newx <- model.matrix(~ . - 1, data = as.data.frame(newX))[, colnames(x), drop = FALSE]
  objective <- if(family$family == "binomial") "binary:logistic" else "reg:squarederror"
  dtrain <- xgboost::xgb.DMatrix(x, label = Y, weight = obsWeights)
  fit <- xgboost::xgb.train(params = list(objective = objective, max_depth = max_depth,
                                          eta = eta, min_child_weight = min_child_weight,
                                          subsample = subsample, nthread = 1),
                            data = dtrain, nrounds = nrounds, verbose = 0)
  pred <- predict(fit, xgboost::xgb.DMatrix(newx))
  out_fit <- list(object = fit, names = colnames(x))
  class(out_fit) <- "SL.xgb"
  return(list(pred = pred, fit = out_fit))
}

predict.SL.xgb <- function(object, newdata, family, ...){
  newx <- model.matrix(~ . - 1, data = as.data.frame(newdata))[, object$names, drop = FALSE]
  predict(object$object, xgboost::xgb.DMatrix(newx))
}

## mlr3 xgboost learner that stores the booster as raw bytes. DoubleML/mlr3 always store models
## and copy them with data.table::copy, which fails on xgboost >= 3 boosters (ALTREP:
## "ALTLIST classes must provide a Set_elt method"). Works with xgboost 1.7 and 3.x.
make_xgb_learner <- function(task_type = c("regr", "classif"), nrounds = 200, max_depth = 1,
                             eta = 0.05, min_child_weight = 5, subsample = 0.8){
  task_type <- match.arg(task_type)
  xgb_params <- list(max_depth = max_depth, eta = eta, min_child_weight = min_child_weight,
                     subsample = subsample, nthread = 1)
  load_raw <- function(raw){
    if("as_booster" %in% names(formals(xgboost::xgb.load.raw))){
      xgboost::xgb.load.raw(raw, as_booster = TRUE)
    }else{
      xgboost::xgb.load.raw(raw)
    }
  }
  is_classif <- task_type == "classif"
  cls <- R6::R6Class(
    paste0(if(is_classif) "Classif" else "Regr", "XgbRaw"),
    inherit = if(is_classif) mlr3::LearnerClassif else mlr3::LearnerRegr,
    public = list(
      initialize = function(){
        super$initialize(
          id = paste0(task_type, ".xgboost"),
          param_set = paradox::ps(),
          feature_types = c("logical", "integer", "numeric"),
          predict_types = if(is_classif) c("response", "prob") else "response",
          properties = if(is_classif) "twoclass" else character(0),
          packages = "xgboost"
        )
      }
    ),
    private = list(
      .train = function(task){
        x <- as.matrix(task$data(cols = task$feature_names))
        if(is_classif){
          y <- as.integer(task$truth() == task$positive)
          objective <- "binary:logistic"
        }else{
          y <- task$truth()
          objective <- "reg:squarederror"
        }
        fit <- xgboost::xgb.train(params = c(list(objective = objective), xgb_params),
                                  data = xgboost::xgb.DMatrix(x, label = y),
                                  nrounds = nrounds, verbose = 0)
        list(raw = xgboost::xgb.save.raw(fit), features = task$feature_names)
      },
      .predict = function(task){
        fit <- load_raw(self$model$raw)
        x <- as.matrix(task$data(cols = self$model$features))
        p <- predict(fit, xgboost::xgb.DMatrix(x))
        if(!is_classif) return(list(response = p))
        prob <- cbind(p, 1 - p)
        colnames(prob) <- c(task$positive, task$negative)
        if(self$predict_type == "prob") list(prob = prob)
        else list(response = ifelse(p >= 0.5, task$positive, task$negative))
      }
    )
  )
  lrn_xgb <- cls$new()
  if(is_classif) lrn_xgb$predict_type <- "prob"
  lrn_xgb
}

define_leaner <- function(learners = c("rpart", "cv_glmnet", "xgboost"), 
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
    if(learners[ii] == "xgboost"){
      m_lrn <- make_xgb_learner(if(predict_type == "prob") "classif" else "regr",
                                nrounds = 200, max_depth = 1, eta = 0.05,
                                min_child_weight = 5, subsample = 0.8)
      m_lrn$predict_type <- predict_type
    }else{
      m_lrn <- lrn(m_string[ii], predict_type = predict_type)
    }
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
  
  if (predict_type == "response"){
    fallback = lrn("regr.featureless" )
  }
  if (predict_type == "prob"){
    fallback = lrn("classif.featureless" , predict_type="prob")
  }
  
  lrn_final$encapsulate("try", fallback = fallback)
  ## default_fallback( lrn_final, lrn("glmnet", predict_type=predict_type))
  
  ## define it as the learner to be used for the propensity score (m) for DoubleMLfit
  ml_m <- lrn_final$clone()
  return(ml_m)
}

## Clip estimated propensity scores to [bound, 1 - bound]; bound = NULL leaves them unchanged.
clip_ps <- function(ps, bound = NULL){
  if(is.null(bound)) return(ps)
  pmin(pmax(ps, bound), 1 - bound)
}

fdml <- function(Y, A, W, nfolds = 3, resamp.folds1 = 5, resamp.folds2 = 5, 
                 learners = c("rpart", "cv_glmnet", "xgboost"),
                 B = 100,
                 boot_method = "normal",
                 trimming_threshold = 1e-12,
                 diagnostics = FALSE){
  ensemble_pipe_regr <- define_leaner(learners = learners, 
                                      predict_type = "response", resamp.folds = resamp.folds1)
  ensemble_pipe_classif <- define_leaner(learners = learners, 
                                         predict_type = "prob", resamp.folds = resamp.folds2)
  
  rdat <- cbind(Y = Y, A = A, W) %>% as.data.frame()
  dml_data <- double_ml_data_from_data_frame(rdat, y_col = "Y", 
                                             d_cols = "A", 
                                             x_cols = colnames(W))
  m_dml <- DoubleMLIRM$new(dml_data, 
                           ml_g = ensemble_pipe_regr,
                           ml_m = ensemble_pipe_classif,  
                           n_folds = nfolds, 
                           score = "ATTE",
                           ## propensity clipped to [thr, 1 - thr]; the DoubleML default (1e-12)
                           ## lets a pure rpart leaf (p = 1) give a control weight of ~1e12
                           trimming_threshold = trimming_threshold)
  
  # Fit DML
  m_dml$fit(store_predictions = TRUE, store_models = TRUE)
  
  # Multiplier bootstrap
  m_dml$bootstrap(method = boot_method, n_rep_boot = B)
  crit <- quantile(abs(m_dml$boot_t_stat), .95)
  
  out <- list(
    est = data.frame(
      method = "dml",
      est = m_dml$coef,
      se = m_dml$all_se,
      lower = m_dml$coef - crit * m_dml$se,
      upper = m_dml$coef + crit * m_dml$se
    ),
    ## clipped as in the DML score
    ps = clip_ps(m_dml$predictions$ml_m[, , 1], trimming_threshold),
    # boot_t = m_dml$boot_t_stat,
    n_method = length(learners)
  )
  if (diagnostics) out$dml_model <- m_dml
  return(out)
}


## g.SL.learners defaults to the Q library; pass a different set to fit the
## propensity score (g) with another library, e.g. without SL.xgb
ftmle <- function(Y, A, W, nfolds1 = 5, nfolds2 = 5, 
                  SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart"), 
                  g.SL.learners = SL.learners,
                  prescreen = T, B = 100, gbound = 1e-12){
  # browser()
  ## feed into tmle model
  tmle_out <- 
    tmle(Y = Y, A = A, W = W, 
         family = "gaussian", 
         fluctuation = "logistic",
         Q.SL.library = SL.learners,
         g.SL.library = g.SL.learners,  
         gbound = gbound, 
         prescreenW.g = prescreen, V.Q = nfolds1, V.g = nfolds2, B = B)
  att <- tmle_out$estimate$ATT
  return(list(est = data.frame(method = "tmle", 
                               est = att$psi, 
                               ## SE from CI
                               se_CI = sqrt(att$var.psi),
                               # targeted-bootstrap inference
                               se = sqrt(att$bs.var),
                               lower = att$bs.CI.twosided[1],
                               upper = att$bs.CI.twosided[2],
                               gbound_used = if(is.null(tmle_out$g$bound.ATT)) NA_real_ else
                                 min(tmle_out$g$bound.ATT)),
              ## clipped as in tmle's ATT estimation (bound.ATT = [gbound, 1 - gbound])
              ps = clip_ps(tmle_out$g$g1W, gbound),
              prescreen = prescreen,
              n_method = length(SL.learners)))
  
}


Gestm_onetime <- function(data, method = c("ext", "superlearner", "glmnet"), SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart")){
  # browser()
  id_0 <- which(data[, "A"] == 0)
  id_1 <- which(data[, "A"] == 1)
  X_0 <- data %>% dplyr::select(-A, -Y) %>% slice(id_0)
  X_1 <- data %>% dplyr::select(-A, -Y) %>% slice(id_1)
  Y_0 <- data[id_0, "Y"]
  Y_1 <- data[id_1, "Y"]
  if(method %in% c("ext", "glmnet")){
    m_0 <- cv.glmnet(as.matrix(X_0), Y_0, family = "gaussian")
    Y_10 <- predict(m_0, newx = as.matrix(X_1), s = "lambda.1se")
    m_diff <- mean(Y_1) - mean(Y_10)
  }else if(method == "useall"){
    m_all <- cv.glmnet(as.matrix(data %>% dplyr::select(-Y)), data[, "Y"], 
                       family = "gaussian")
    Y_1_0 <- predict(m_all, newx = as.matrix(cbind(A = rep(0, length(Y_1)), X_1)),
                     s = "lambda.1se")
    Y_1_1 <- predict(m_all, newx = as.matrix(cbind(A = rep(1, length(Y_1)), X_1)),
                     s = "lambda.1se")
    m_diff <- mean(Y_1_1) - mean(Y_1_0)
  }else if(method == "superlearner"){
    m_0 <- SuperLearner::SuperLearner(
      Y = Y_0,
      X = X_0,
      SL.library = SL.learners, family = "gaussian",
      cvControl = list(V = 5),
      verbose = FALSE
    )
    Y_1_0  <- predict(m_0, newdata = cbind(A = rep(0, length(Y_1)), X_1))$pred
    # Y_1_1 <- predict(m_0, newdata = cbind(A = rep(1, length(Y_1)), X_1))$pred
    m_diff <- mean(Y_1) - mean(Y_1_0)
  }
  
  return(m_diff)
}

## extra arguments in ... (e.g. ps_bound) are passed on to func
bootm <- function(data, func, R = 100, method, SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart"), ...){
  extra_args <- list(...)
  id_0 <- which(data[, "A"] == 0)
  id_1 <- which(data[, "A"] == 1)
  rboot <- rep(0, R)
  # browser()
  for(ii in 1:R){
    resamp_id <- c(sample(id_0, size = length(id_0), replace = T),
                   sample(id_1, size = length(id_1), replace = T))
    dat_new <- data %>% slice(resamp_id)
    #rboot[ii] <- do.call(func, list(data = dat_new, method = method))
    rboot[ii] <- tryCatch({
      do.call(func, c(list(data = dat_new, method = method, SL.learners = SL.learners),
                      extra_args))
    }, error = function(e) {
      NA  # Return NA if there's an error
    })
    
  }
  result <- list(t0 = do.call(func, c(list(data = data, method = method, SL.learners = SL.learners),
                                      extra_args)),
                 t = rboot)
  return(result)
}

Gestm <- function(Y, A, W, method, SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart"), R = 100){
  adat <- cbind(Y, A, W) %>% as.data.frame()
  out_boot <- bootm(adat, "Gestm_onetime", R = R, method = method, SL.learners = SL.learners)
  return(list(est = data.frame(method = paste0("G-", method), 
                               est = out_boot$t0, 
                               se = sd(out_boot$t, na.rm = T),
                               lower = quantile(out_boot$t, 0.025, na.rm = T),
                               upper = quantile(out_boot$t, 0.975, na.rm = T)),
              ps = rep(0.5, length(Y)),
              n_method = length(SL.learners)))
  
}

### method of AIPW
aipw <- function(Y, A, W, method = c("superlearner"), R = 100, SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart"),
                 ps_bound = NULL){
  adat <- cbind(Y, A, W) %>% as.data.frame()
  # browser()
  out_boot <- bootm(adat, "aipw_onetime_superlearner", R = R, method = method, SL.learners = SL.learners,
                    ps_bound = ps_bound)
  X <- adat %>% dplyr::select(-A, -Y)
  Y <- adat$Y
  A <- adat$A
  index0 <- which(adat$A == 0)
  fit_ps <- SuperLearner::SuperLearner(
    Y = adat[, "A"],
    X = X,
    SL.library = SL.learners, family = "binomial",
    cvControl = list(V = 5),
    verbose = F
  )
  ps <- clip_ps(predict(fit_ps, newdata = X, type = "response")$pred, ps_bound)
  fit_outcome <- SuperLearner::SuperLearner(
    Y = adat[index0, "Y"],
    X = adat[index0, ] %>% dplyr::select(-Y),
    SL.library = SL.learners, family = "gaussian",
    cvControl = list(V = 5),
    verbose = FALSE
  )
  Y_0  <- predict(fit_outcome, newdata = cbind(A = rep(0, nrow(X)), X))$pred
  Y_1 <- predict(fit_outcome, newdata = cbind(A = rep(1, nrow(X)), X))$pred
  Y_pred <- predict(fit_outcome, newdata = adat[index0, ] %>% dplyr::select(-Y))$pred
  diff <- 1/sum(A)*sum(Y*A - (Y*(1 - A)*ps + Y_0*(A - ps))/(1 - ps))
  ## weights for ATT
  weights <- 1.0*(adat[, "A"] == 1) + (adat[, "A"] == 0)*ps/(1 - ps)
  method <- "aipw-superlearner"
  return(list(est = data.frame(method = method, 
                               est = out_boot$t0, 
                               se = sd(out_boot$t, na.rm = T),
                               lower = quantile(out_boot$t, 0.025, na.rm = T),
                               upper = quantile(out_boot$t, 0.975, na.rm = T)),
              ps = ps,
              n_method = length(SL.learners)))
}

aipw_onetime_superlearner <- function(data, method = "superlearner", SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart"),
                                      ps_bound = NULL){
  X <- data %>% dplyr::select(-A, -Y)
  Y <- data$Y
  A <- data$A
  index0 <- which(data$A == 0)
  fit_ps <- SuperLearner::SuperLearner(
    Y = data[, "A"],
    X = X,
    SL.library = SL.learners, family = "binomial",
    cvControl = list(V = 5),
    verbose = F
  )
  ps <- clip_ps(predict(fit_ps, newdata = X, type = "response")$pred, ps_bound)
  fit_outcome <- SuperLearner::SuperLearner(
    Y = data[index0, "Y"],
    X = data[index0, ] %>% dplyr::select(-Y),
    SL.library = SL.learners, family = "gaussian",
    cvControl = list(V = 5),
    verbose = FALSE
  )
  Y_0  <- predict(fit_outcome, newdata = cbind(A = rep(0, nrow(X)), X))$pred
  Y_1 <- predict(fit_outcome, newdata = cbind(A = rep(1, nrow(X)), X))$pred
  Y_pred <- predict(fit_outcome, newdata = data[index0, ] %>% dplyr::select(-Y))$pred
  ### need to double check this
  diff <- 1/sum(A)*sum(Y*A - (Y*(1 - A)*ps + Y_0*(A - ps))/(1 - ps))
  return(diff)
}

psw_onetime_cbps <- function(data, method = "cbps", ...){
  fit <- npCBPS(A ~ ., data = data %>% dplyr::select(-Y) %>% mutate(A = factor(A)),
                ATT = 1)
  weights <- fit$weights
  return(coef(lm(Y ~ A, data = data, weights = weights))["A"])
}

psw_onetime_glmnet <- function(data, method = "glmnet", ps_bound = NULL, ...){
  X <- data %>% dplyr::select(-A, -Y)
  fit <- cv.glmnet(as.matrix(X), data[, "A"], family = "binomial")
  ps <- clip_ps(predict(fit, newx = as.matrix(X), s = "lambda.1se", type = "response"), ps_bound)
  ## weights for ATT
  weights <- 1.0*(data[, "A"] == 1) + (data[, "A"] == 0)*ps/(1 - ps)
  return(coef(lm(Y ~ A, data = data, weights = weights))["A"])
}

psw_onetime_superlearner <- function(data, method = "superlearner", SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart"),
                                     ps_bound = NULL){
  X <- data %>% dplyr::select(-Y, -A)
  fit <- SuperLearner::SuperLearner(
    Y = data[, "A"],
    X = X,
    SL.library = SL.learners, family = binomial(),
    cvControl = list(V = 5),
    verbose = FALSE
  )
  # browser()
  ps <- clip_ps(predict(fit, newdata = X, type = "response")$pred, ps_bound)
  ## weights for ATT
  weights <- 1.0*(data[, "A"] == 1) + (data[, "A"] == 0)*ps/(1 - ps)
  return(coef(lm(Y ~ A, data = data, weights = weights))["A"])
}

## ps_bound applies to the glmnet and superlearner propensity models (CBPS returns weights directly)
psw <- function(Y, A, W, method = c("cbps", "glmnet", "superlearner"), R = 100, SL.learners = c("SL.glmnet", "SL.xgb", "SL.rpart"),
                ps_bound = NULL){
  adat <- cbind(Y, A, W) %>% as.data.frame()
  if(method == "cbps"){
    out_boot <- bootm(adat, "psw_onetime_cbps", R = R, method = method)
    fit <- npCBPS(A ~ ., data = adat %>% dplyr::select(-Y) %>% mutate(A = factor(A)),
                  ATT = 1)
    weights <- fit$weights
    method <- "psw-cbps"
  }else if(method == "glmnet"){
    out_boot <- bootm(adat, "psw_onetime_glmnet", R = R, method = method, ps_bound = ps_bound)
    X <- adat %>% dplyr::select(-A, -Y)
    fit <- cv.glmnet(as.matrix(X), adat[, "A"], family = "binomial")
    ps <- clip_ps(predict(fit, newx = as.matrix(X), s = "lambda.1se", type = "response"), ps_bound)
    ## weights for ATT
    weights <- 1.0*(adat[, "A"] == 1) + (adat[, "A"] == 0)*ps/(1 - ps)
    method <- "psw-glmnet"
  }else if(method == "superlearner"){
    # browser()
    out_boot <- bootm(adat, "psw_onetime_superlearner", R = R, method = method, SL.learners = SL.learners,
                      ps_bound = ps_bound)
    X <- adat %>% dplyr::select(-A, -Y)
    fit <- SuperLearner::SuperLearner(
      Y = adat[, "A"],
      X = X,
      SL.library = SL.learners, family = "binomial",
      cvControl = list(V = 5),
      verbose = F
    )
    ps <- clip_ps(predict(fit, newdata = X, type = "response")$pred, ps_bound)
    ## weights for ATT
    weights <- 1.0*(adat[, "A"] == 1) + (adat[, "A"] == 0)*ps/(1 - ps)
    method <- "psw-superlearner"
  }
  
  return(list(est = data.frame(method = method, 
                               est = out_boot$t0, 
                               se = sd(out_boot$t, na.rm = T),
                               lower = quantile(out_boot$t, 0.025, na.rm = T),
                               upper = quantile(out_boot$t, 0.975, na.rm = T)),
              weights = weights,
              n_method = length(SL.learners)))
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
  return(list(est = data.frame(method = "oracle", est = mn, se = 0, 
                               lower = mn, upper = mn),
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

one_sim <- function(n1 = 50, control_ratio = 2,
                    imbalance_type = "x_shift",
                    shift_latent = 1,
                    diff_var = "X3", diff_val = 1,
                    trt_eff = 2,
                    prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
                    prog_var = c("X1", "X2", "X3", "X4", "X9"),
                    p = 30,
                    nlats = 3,
                    lcor = 0.30,
                    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
                    hetero = FALSE,
                    hetero_var = "X3",
                    hetero_eff = 0.5,
                    nfolds = 5, seed = 123456, B = 100,
                    tmle_gbound = NULL,
                    dml_trim = 1e-12,
                    ## common propensity bound [ps_bound, 1 - ps_bound] for DML, TMLE, AIPW and PSW;
                    ## when set it overrides tmle_gbound and dml_trim. NULL keeps the old behaviour.
                    ps_bound = NULL,
                    ## method = c("dml", "tmle", "oracle", 
                    ## "G-ext", "G-superlearner", "G-glmnet",
                    ## "psw-cbps", "psw-glmnet", "psw-superlearner")
                    methods_full = c("dml-superlearner", "dml-glmnet",
                                "tmle-superlearner", "tmle-glmnet", 
                                "tmle-superlearner-prescreen", "tmle-glmnet-prescreen", 
                                "oracle", 
                                "G-superlearner", "G-glmnet",
                                "psw-glmnet", "psw-superlearner")){
  rlib_path <- Sys.getenv("SIM_R_LIB", file.path(getwd(), "rlib"))
  rlib_paths <- if (dir.exists(rlib_path)) c(rlib_path, .libPaths()) else .libPaths()
  if(!is.null(ps_bound)){
    tmle_gbound <- ps_bound
    dml_trim <- ps_bound
  }
  library(DoubleML, lib.loc = rlib_paths)
  library(mlr3, lib.loc = rlib_paths)
  library(mlr3learners, lib.loc = rlib_paths)
  library(mlr3tuning, lib.loc = rlib_paths)
  library(mlr3pipelines, lib.loc = rlib_paths)
  library(mlr3extralearners, lib.loc = rlib_paths)
  library(tmle, lib.loc = rlib_paths)
  library(CBPS)
  library(glmnet)
  library(SuperLearner)
  
  lgr::get_logger("mlr3")$set_threshold("warn")
  lgr::get_logger("bbotk")$set_threshold("warn")
  
  set.seed(12345 + seed)
  ## Fixed treated:external-control ratio. For control_ratio=2, n0=2*n1.
  n0 <- as.integer(control_ratio * n1)
  n <- n0 + n1
  
  adat <- gen_data(n = n, n0 = n0,
                   p = p,
                   nlats = nlats,
                   lcor = lcor,
                   lambda = lambda,
                   imbalance_type = imbalance_type,
                   shift_latent = shift_latent,
                   diff_var = diff_var, diff_val = diff_val,
                   trt_eff = trt_eff,
                   prog = prog,
                   prog_var = prog_var,
                   hetero = hetero,
                   hetero_var = hetero_var,
                   hetero_eff = hetero_eff)
  true_att <- attr(adat, "true_att")
  # browser()
  xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
  ## transform X into matrix from data.frame
  form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
  W <- model.matrix(lm(form, data = adat))[, -1]
  Y <- adat$Y
  A <- adat$trt
  X <- adat %>% dplyr::select(starts_with("X"))
  
  result_list <- vector("list", length(methods_full))
  ps_list <- vector("list", length(methods_full))
  for(ii in 1:length(methods_full)){
    # browser()
    if(methods_full[ii] %in% c("dml-superlearner", "dml-glmnet")){
      if(methods_full[ii] == c("dml-superlearner")){
        learners <- c("rpart", "cv_glmnet", "xgboost")
      }else{
        learners <- c("cv_glmnet")
      }
      result_list[[ii]] <- fdml(Y, A, W, nfolds = nfolds, resamp.folds1 = 5,
                                resamp.folds2 = 5, learners = learners,
                                trimming_threshold = dml_trim)
      ps_list[[ii]] <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                              trt = A, ps = result_list[[ii]]$ps) 
    }else if(methods_full[ii] %in% c("tmle-superlearner", "tmle-glmnet", 
                                "tmle-superlearner-prescreen", "tmle-glmnet-prescreen",
                                "tmle-superlearner-gnoxgb", "tmle-superlearner-prescreen-gnoxgb")){
      ## "-gnoxgb": Q uses the full library, g (propensity) drops SL.xgb
      tmle_str <-  strsplit(methods_full[ii], split = "-")[[1]]
      prescreen <- "prescreen" %in% tmle_str
      if(tmle_str[2] == "superlearner"){
        SL.learners <- c("SL.glmnet", "SL.xgb", "SL.rpart")
      }else{
        SL.learners <- c("SL.glmnet")
      }
      g.SL.learners <- if("gnoxgb" %in% tmle_str) setdiff(SL.learners, "SL.xgb") else SL.learners
      
      result_list[[ii]] <- tryCatch({
        ftmle(Y, A, W = X, nfolds1 = 5, nfolds2 = 5, SL.learners = SL.learners,
              g.SL.learners = g.SL.learners, prescreen = prescreen, B = B,
              gbound = tmle_gbound)
      }, 
      error = function(cond){
        # print the error while running
        message("TMLE error: ", conditionMessage(cond))
        return(list(est = data.frame(method = "tmle", 
                                     est = NA, 
                                     se = NA,
                                     error_msg = conditionMessage(cond)),
                    ps = NULL))
      })
      if(is.null(result_list[[ii]]$ps)){
        ps_list[[ii]] <- data.frame(ess = NA, smd_m = NA, smd_max = NA, smd_ps = NA, 
                                    ks_m = NA, ks_max = NA, ks_ps = NA)
      }else{
        ps_list[[ii]] <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                                trt = A, ps = result_list[[ii]]$ps) 
      }
    }else if(methods_full[ii] == "oracle"){
      result_list[[ii]] <- foracle(Y, A, W = adat %>% dplyr::select(starts_with("X")), prog_var)
      ps_list[[ii]] <- data.frame(ess = NA, smd_m = NA, smd_max = NA, smd_ps = NA, 
                                  ks_m = NA, ks_max = NA, ks_ps = NA)
    }else if(methods_full[ii] %in% c("G-ext", "G-superlearner", "G-glmnet")){
      method <- strsplit(methods_full[ii], split = "-")[[1]][2]
      result_list[[ii]] <- Gestm(Y, A, W, method = method, R = B)
      ps_list[[ii]] <- data.frame(ess = NA, smd_m = NA, smd_max = NA, smd_ps = NA, 
                                  ks_m = NA, ks_max = NA, ks_ps = NA)
    }else if(methods_full[ii] %in% c("psw-cbps", "psw-glmnet", "psw-superlearner")){
      SL.learners <- c("SL.glmnet", "SL.xgb", "SL.rpart")
      method <- strsplit(methods_full[ii], split = "-")[[1]][2]
      result_list[[ii]] <- psw(Y, A, W, method = method, R = B, SL.learners = SL.learners,
                               ps_bound = ps_bound)
      ps_list[[ii]] <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                              trt = A, weights = result_list[[ii]]$weights)
    }else if(methods_full[ii] %in% c("G-superlearner", "G-glmnet")){
      method <- strsplit(methods_full[ii], split = "-")[[1]][2]
      result_list[[ii]] <- aipw(Y, A, W, method = method, R = B, SL.learners = SL.learners,
                                ps_bound = ps_bound)
      ps_list[[ii]] <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                              trt = A, ps = result_list[[ii]]$ps)
    }else if(methods_full[ii] %in% c("aipw-superlearner")){
      method <- strsplit(methods_full[ii], split = "-")[[1]][2]
      result_list[[ii]] <- aipw(Y, A, W, method = method, R = B, ps_bound = ps_bound)
      ps_list[[ii]] <- smdEss(X = adat %>% dplyr::select(starts_with("X")),
                              trt = A, ps = result_list[[ii]]$ps)
    }
  }
  
  result <- lapply(result_list, function(xx) xx$est) %>% bind_rows() %>%
    cbind(ps_list %>% bind_rows()) %>%
    mutate(trt_eff = trt_eff,
           true_att = true_att,
           n1 = n1,
           n0 = n0,
           control_ratio = control_ratio,
           nlats = nlats,
           lcor = lcor,
           hetero = hetero,
           hetero_var = hetero_var,
           hetero_eff = hetero_eff,
           prog = prog,
           diff_var = paste0(diff_var, collapse = ","),
           diff_val = paste0(diff_val, collapse = ","),
           seed = seed)
  result$method <- methods_full
  # saveRDS(result, file = paste0(rlib_path, "../data/", 
  #                               sprintf("result_logX2_%d_%d_%d.rds", diff_val, trt_eff, seed)))
  return(result)
}
