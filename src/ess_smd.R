#' Calculate Effective Sample Size and Standardized Mean Differences

essCalc <- function(wt){
  ess <- (sum(wt)*sum(wt))/sum(wt*wt)
  return(ess)
  
}

smdCalc <- function(X, trt, ps, weighted = T) {
  if(weighted){
    weights <- 1.0*(trt == 1) + (trt == 0)*ps/(1 - ps)
  }else{
    weights <- rep(1, nrow(X))
  }
  adat <- cbind(X, trt = trt, ps = ps, weights = weights)
  result <- cobalt::bal.tab(as.formula(paste0("trt ~", paste0(colnames(X), collapse = "+"))), 
                         stats = "m", data = adat,
                         s.d.denom = "treated",
                         weights = weights)
  # Calculate standardized mean differences
  smd <- bal.tab(matchit_obj, un = TRUE, m.threshold = 0.1)$Balance
  
  return(smd)
}