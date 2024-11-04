solve_for_beta <- function(
    beta,
    ps_model_mat,
    n0 = 100,
    n1 = 30,
    prop_score_covariate_diff) {
  
  # Check that number of rows in ps_model_mat equals n0 + n1
  stopifnot(nrow(ps_model_mat) == n0 + n1)
  
  # Store n0 + n1 as N
  N <- n0 + n1
  
  # Fit propensity scores from expit (plogis) model
  propensity <- plogis(ps_model_mat %*% beta)
  
  # Get average propensity score, i.e., proportion of people expected
  # to be assigned to internal study
  mean_prop <- mean(propensity)    
  
  # Get expected mean difference in confounder between groups
  mean_diff <- 
    ((n0 + n1)^2 / (n0 * n1 * N)) * 
    sum(ps_model_mat[, 2] * (propensity - (n1 / (n0 + n1))))
  
  # Return differences 
  return(c(mean_prop - n1 / (n0 + n1),
           mean_diff - prop_score_covariate_diff))
}