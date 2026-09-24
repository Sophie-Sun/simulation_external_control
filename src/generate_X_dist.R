#' Generate covariates with a latent-factor correlation structure
#'
#' Generates a set of baseline covariates in which four observed variables
#' are driven by each latent factor. With the default of three factors, the
#' first 12 variables are latent-driven. Remaining covariates are generated
#' independently from standard normal distributions.
#'
#' The first six variables have different marginal distributions:
#' \itemize{
#'   \item X1: binary
#'   \item X2: exponential
#'   \item X3-X4: continuous normal
#'   \item X5: binary
#'   \item X6: four-level categorical
#'   \item X7-X12: continuous normal
#' }
#'
#' Dependence among the latent-driven covariates is induced through latent
#' Gaussian variables. Each observed variable loads on a single latent factor
#' according to \code{factor_id}, with four observed variables per factor.
#' With the default \code{nlats = 3}, X1-X4 depend on the first factor, X5-X8
#' on the second factor, and X9-X12 on the third factor.
#'
#' Population imbalance can be introduced in two ways:
#'
#' \itemize{
#'   \item \code{"x_shift"}: directly shifts one observed numeric covariate
#'   in the external control group after all covariates have been generated.
#'
#'   \item \code{"latent_shift"}: shifts one latent factor in the external
#'   control group before the observed covariates are generated. This induces
#'   imbalance simultaneously across all observed variables that load on that
#'   latent factor.
#'
#'   \item \code{"none"}: no systematic covariate imbalance is introduced.
#' }
#'
#' @param n Total number of subjects.
#' @param p Total number of observed baseline covariates. Must be at least
#'   \code{4 * nlats}.
#' @param nlats Number of latent factors. Each factor drives four covariates.
#' @param lambda Numeric vector containing the factor loadings for the
#'   latent-driven covariates. It is recycled to length \code{4 * nlats}.
#'   Each value must have absolute value less than 1.
#' @param lcor Pairwise correlation between latent factors. An equicorrelation
#'   structure is used.
#' @param trt Optional treatment/group indicator, where 0 denotes external
#'   control and 1 denotes treated subjects. Required when
#'   \code{imbalance_type} is \code{"x_shift"} or \code{"latent_shift"}.
#' @param imbalance_type Character string specifying how population imbalance
#'   is generated. One of \code{"none"}, \code{"x_shift"}, or
#'   \code{"latent_shift"}.
#' @param diff_var Name of the observed numeric covariate to shift when
#'   \code{imbalance_type = "x_shift"}. Default is \code{"X3"}.
#' @param shift_latent Integer identifying the latent factor to shift when
#'   \code{imbalance_type = "latent_shift"}.
#' @param diff_val Magnitude of the shift. For \code{"x_shift"}, this is an
#'   additive shift on the observed covariate scale. For
#'   \code{"latent_shift"}, this is an additive shift on the latent-factor
#'   scale.
#'
#' @details
#' For each of the first six covariates, an underlying continuous variable is
#' generated as
#'
#' \deqn{
#' L_j = \lambda_j Z_k + \sqrt{1-\lambda_j^2}\epsilon_j,
#' }
#'
#' where \eqn{Z_k} is the latent factor assigned to covariate \eqn{j} and
#' \eqn{\epsilon_j} is an independent standard normal error.
#'
#' When \code{imbalance_type = "latent_shift"}, the selected latent factor is
#' shifted in the external control group before generating \eqn{L_j}. Thus,
#' the resulting observed imbalance depends on both \code{diff_val} and the
#' corresponding factor loading.
#'
#' In contrast, when \code{imbalance_type = "x_shift"}, only the selected
#' observed covariate is shifted. Correlated variables are not automatically
#' shifted because the modification occurs after covariate generation.
#'
#' @return A data frame containing X1-Xp.
#'
#' The returned object also contains the following attributes:
#' \itemize{
#'   \item \code{"L"}: continuous latent manifestations underlying the first
#'   \code{4 * nlats} covariates.
#'   \item \code{"latent_Z"}: generated latent-factor values.
#'   \item \code{"factor_id"}: latent-factor assignment for the latent-driven
#'   covariates.
#' }
#'
#' @examples
#' trt <- c(rep(0, 200), rep(1, 100))
#'
#' # Direct shift of X3
#' X_xshift <- generate_X_dist(
#'   n = 300,
#'   p = 30,
#'   nlats = 3,
#'   trt = trt,
#'   imbalance_type = "x_shift",
#'   diff_var = "X3",
#'   diff_val = 0.5
#' )
#'
#' # Shift the first latent factor
#' X_latent <- generate_X_dist(
#'   n = 300,
#'   p = 30,
#'   nlats = 3,
#'   trt = trt,
#'   imbalance_type = "latent_shift",
#'   shift_latent = 1,
#'   diff_val = 0.5
#' )
#'
#' @export
generate_X_dist <- function(
    n,
    p = 30,
    nlats = 3,
    lambda = rep(c(0.5, 0.6, 0.7, 0.6), 3),
    lcor = 0.30,
    trt = NULL,
    imbalance_type = "none",
    diff_var = "X3",
    shift_latent = 1,
    diff_val = 0
) {
  if (length(nlats) != 1 || !is.finite(nlats) || nlats < 2 ||
      nlats != as.integer(nlats)) {
    stop("nlats must be a single integer of at least 2")
  }
  
  n_latent_covariates <- 4 * nlats
  
  if (p < n_latent_covariates) {
    stop("p must be at least 4 * nlats")
  }
  
  if (length(lambda) == 0 || any(!is.finite(lambda)) ||
      any(abs(lambda) >= 1)) {
    stop("lambda values must be finite and have absolute value less than 1")
  }
  
  lambda <- rep_len(lambda, n_latent_covariates)
  
  imbalance_type <- match.arg(
    imbalance_type,
    choices = c("none", "x_shift", "latent_shift")
  )
  
  ## latent variables
  Sigma_z <- matrix(
    lcor,
    nrow = nlats,
    ncol = nlats
  )
  diag(Sigma_z) <- 1
  
  Z <- MASS::mvrnorm(
    n = n,
    mu = rep(0, nlats),
    Sigma = Sigma_z
  )
  
  ## latent shift, before X is generated
  if (imbalance_type == "latent_shift") {
    
    if (is.null(trt)) {
      stop("trt must be supplied for latent_shift")
    }
    
    control_idx <- which(trt == 0)
    
    Z[control_idx, shift_latent] <-
      Z[control_idx, shift_latent] + diff_val
  }
  
  ## assign observed variables to latent factors
  factor_id <- rep(seq_len(nlats), each = 4)
  
  L <- matrix(
    NA_real_,
    nrow = n,
    ncol = n_latent_covariates
  )
  
  for (j in seq_len(n_latent_covariates)) {
    
    k <- factor_id[j]
    
    L[, j] <-
      lambda[j] * Z[, k] +
      sqrt(1 - lambda[j]^2) *
      stats::rnorm(n)
  }
  
  ## observed variables
  X1 <- factor(
    ifelse(L[, 1] > 0, "Y", "N"),
    levels = c("N", "Y")
  )
  
  U2 <- pmin(
    pmax(stats::pnorm(L[, 2]), 1e-8),
    1 - 1e-8
  )
  
  X2 <- stats::qexp(U2, rate = 1)
  
  X3 <- L[, 3]
  X4 <- L[, 4]
  
  X5 <- factor(
    ifelse(L[, 5] > 0, "Y", "N"),
    levels = c("N", "Y")
  )
  
  X6 <- cut(
    L[, 6],
    breaks = c(
      -Inf,
      stats::qnorm(c(0.25, 0.50, 0.75)),
      Inf
    ),
    labels = paste0("M", 1:4),
    include.lowest = TRUE
  )
  
  X <- data.frame(
    X1 = X1,
    X2 = X2,
    X3 = X3,
    X4 = X4,
    X5 = X5,
    X6 = X6
  )
  
  if (n_latent_covariates > 6) {
    X_latent_continuous <- as.data.frame(
      L[, 7:n_latent_covariates, drop = FALSE]
    )
    names(X_latent_continuous) <- paste0("X", 7:n_latent_covariates)
    X <- cbind(X, X_latent_continuous)
  }
  
  ## remaining independent covariates
  if (p > n_latent_covariates) {
    
    X_ind <- replicate(
      p - n_latent_covariates,
      stats::rnorm(n)
    )
    
    X_ind <- as.data.frame(X_ind)
    
    names(X_ind) <- paste0(
      "X",
      (n_latent_covariates + 1):p
    )
    
    X <- cbind(X, X_ind)
  }
  
  ## direct observed-X shift, after X is generated
  if (imbalance_type == "x_shift") {
    
    if (is.null(trt)) {
      stop("trt must be supplied for x_shift")
    }
    
    control_idx <- which(trt == 0)
    
    if (!is.numeric(X[[diff_var]])) {
      stop("x_shift currently requires a numeric diff_var")
    }
    
    X[control_idx, diff_var] <-
      X[control_idx, diff_var] + diff_val
  }
  
  attr(X, "L") <- L
  attr(X, "latent_Z") <- Z
  attr(X, "factor_id") <- factor_id
  
  return(X)
}