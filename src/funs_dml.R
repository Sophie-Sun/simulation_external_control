## ids are a list of ids with training index
dml <- function(X, trt, y, ids, ps_model, m0_model){
  sis <- vector("list", length = length(ids))
  ps_all <- rep(0, nrow(X))
  for(ii in 1:length(ids)){
    index_train <- ids[[ii]]
    index_test = setdiff(1:nrow(X), index_train)
    X_train <- X[index_train, ]
    X_test <- X[-index_train, ]
    trt_train <- trt[index_train]
    trt_test <- trt[-index_train]
    y_train <- y[index_train]
    y_test <- y[-index_train]
    ## propensity score model
    ps_param <- list(X = X_train, y = trt_train, X_test = X_test, y_type = "binary")
    ps <- do.call(ps_model, ps_param)
    ps_all[index_test] <- ps
    ## outcome model (build only on RW data)
    m0_param <- list(X = X_train[trt_train == 0, ], y = y_train[trt_train == 0], 
                     X_test = X_test, y_type = "continuous")
    m0 <- do.call(m0_model, m0_param)
    # browser()
    ## calcute si_a, si_b based on test data
    p <- mean(trt_test)
    sis[[ii]] <- data.frame(si_a = -trt_test/p,
                            si_b = trt_test*(y_test - m0)/p - (ps/(1 - ps))*((1 - trt_test)*(y_test - m0)/p),
                            test_fold = ii)
  }
  # browser()
  ## get theta and var from each imputation
  result_si <- sis %>% bind_rows()
  theta <- -mean(result_si$si_b)/mean(result_si$si_a)
  si <- result_si$si_a*theta + result_si$si_b
  j0 <- mean(result_si$si_a)
  var_theta <- mean(si^2)*(1/j0^2)*(1/length(si))
  # browser()
  return(list(ps = ps_all,
              theta = theta,
              var_theta = var_theta))
}
