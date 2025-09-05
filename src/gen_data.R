#' Generate a Dataset with Specified Outcome Model
#'
#' This function generates a dataset with specified characteristics and an outcome model.
#' It allows for the creation of an imbalanced dataset and evaluates a formula string to compute the outcome variable.
#'
#' @param n Integer. The total number of observations to generate.
#' @param n0 Integer. The number of observations in the external group.
#' @param diff_var Character. The name of the variable to introduce imbalance. Default is `"X2"`.
#' @param diff_val Numeric. The value to add to `diff_var` for the first `n0` observations. Default is `1`.
#' @param trt_eff true treatment effect
#' @param prog prognostic formula without treatment effect
#' @param prog_var prognostic variables
#' @param p number of covariates
#' @param rho correlation between X2-X6, see function `generate_X_dist`
#' @return A data frame containing the generated covariates, treatment assignment, and outcome variable.
#' @examples
#' # Generate a dataset with 100 observations, with 60 in the first group
#' data <- gen_data(100, 60)
#' print(data)
#' @export
gen_data <- function(n, 
                     n0, 
                     diff_var = "X2", 
                     diff_val = 1, 
                     trt_eff = 2,
                     prog = "(X1 == 'N') + X2*2 + 0.5*X3",
                     prog_var = c("X1", "X2", "X3"),
                     p = 10,
                     rho = 0.8) {
  n1 <- n - n0
  X <- generate_X_dist(n = n, p = p, rho = rho)
  trt <- c(rep(0, n0), rep(1, n1))
  X[1:n0, diff_var] <- X[1:n0, diff_var] + matrix(rep(diff_val, each = n0), nrow = n0)
  X_trt <- cbind(X, trt = trt)
  y_form <- paste0(trt_eff, "*trt + ", prog)
  Y <- with(X_trt, eval(parse(text = y_form))) + rnorm(n = nrow(X), mean = 0, sd = 1)
  return(data.frame(cbind(X, trt = trt, Y = Y)))
}
