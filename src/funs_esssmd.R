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
  
  return(list(ess = sum(result$Observations["Adjusted",]),
         smd = mean(abs(result$Balance[, "Diff.Adj"])),
         ks = mean(result$Balance[, "KS.Adj"]),
         weights = weights))
}
