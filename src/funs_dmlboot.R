### bootstrap for DML, maybe use it later

fdml_fit <- function(
    Y, A, W,
    nfolds = 3,
    resamp.folds1 = 5,
    resamp.folds2 = 5,
    learners = c("rpart", "cv_glmnet", "gam")
){
  
  ensemble_pipe_regr <- define_leaner(
    learners = learners,
    predict_type = "response",
    resamp.folds = resamp.folds1
  )
  
  ensemble_pipe_classif <- define_leaner(
    learners = learners,
    predict_type = "prob",
    resamp.folds = resamp.folds2
  )
  
  rdat <- cbind(
    Y = Y,
    A = A,
    W
  ) %>%
    as.data.frame()
  
  dml_data <- double_ml_data_from_data_frame(
    rdat,
    y_col = "Y",
    d_cols = "A",
    x_cols = colnames(W)
  )
  
  m_dml <- DoubleMLIRM$new(
    dml_data,
    ml_g = ensemble_pipe_regr,
    ml_m = ensemble_pipe_classif,
    n_folds = nfolds,
    score = "ATTE"
  )
  
  m_dml$fit(
    store_predictions = TRUE,
    store_models = TRUE
  )
  
  list(
    fit = m_dml,
    est = as.numeric(m_dml$coef),
    se_approx = as.numeric(m_dml$all_se),
    ps = m_dml$predictions$ml_m[, , 1]
  )
}

fdml <- function(
    Y, A, W,
    nfolds = 3,
    resamp.folds1 = 5,
    resamp.folds2 = 5,
    learners = c("rpart", "cv_glmnet", "gam"),
    R_boot = 0,
    se_type = c("approx", "bootstrap"),
    boot_seed = NULL
){
  
  se_type <- match.arg(se_type)
  
  ## original fit
  fit0 <- fdml_fit(
    Y = Y,
    A = A,
    W = W,
    nfolds = nfolds,
    resamp.folds1 = resamp.folds1,
    resamp.folds2 = resamp.folds2,
    learners = learners
  )
  
  est <- fit0$est
  se_approx <- fit0$se_approx
  
  ## bootstrap SE
  se_boot <- NA_real_
  n_boot_ok <- 0L
  
  if (R_boot > 0) {
    
    if (!is.null(boot_seed)) {
      set.seed(boot_seed)
    }
    
    id0 <- which(A == 0)
    id1 <- which(A == 1)
    
    boot_est <- rep(
      NA_real_,
      R_boot
    )
    
    for (b in seq_len(R_boot)) {
      
      boot_id <- c(
        sample(
          id0,
          length(id0),
          replace = TRUE
        ),
        sample(
          id1,
          length(id1),
          replace = TRUE
        )
      )
      
      ## optional: vary cross-fitting seed
      if (!is.null(boot_seed)) {
        set.seed(boot_seed + b)
      }
      
      boot_est[b] <- tryCatch({
        
        fit_b <- fdml_fit(
          Y = Y[boot_id],
          A = A[boot_id],
          W = W[boot_id, , drop = FALSE],
          nfolds = nfolds,
          resamp.folds1 = resamp.folds1,
          resamp.folds2 = resamp.folds2,
          learners = learners
        )
        
        fit_b$est
        
      }, error = function(e) {
        
        NA_real_
        
      })
    }
    
    n_boot_ok <- sum(
      !is.na(boot_est)
    )
    
    if (n_boot_ok >= 2) {
      se_boot <- sd(
        boot_est,
        na.rm = TRUE
      )
    }
  }
  
  ## choose SE used downstream
  if (
    se_type == "bootstrap" &&
    !is.na(se_boot)
  ) {
    se <- se_boot
  } else {
    se <- se_approx
  }
  
  list(
    est = data.frame(
      method = "dml",
      est = est,
      se = se,
      se_approx = se_approx,
      se_boot = se_boot,
      n_boot_ok = n_boot_ok,
      R_boot = R_boot,
      tval = as.numeric(
        fit0$fit$t_stat
      )
    ),
    ps = fit0$ps,
    n_method = length(learners)
  )
}