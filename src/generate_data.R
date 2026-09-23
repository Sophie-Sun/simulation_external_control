#' Generate simulated external-control study data
#'
#' Generates treated and external-control subjects together with baseline
#' covariates and a continuous outcome for simulation studies of external
#' control methods.
#'
#' Covariates are generated using \code{generate_X_dist()}, allowing
#' population differences to arise either through a direct shift in an
#' observed covariate or through a shift in an underlying latent factor.
#'
#' @param n Total sample size across treated and external-control subjects.
#' @param n0 Number of external-control subjects. The number of treated
#'   subjects is calculated as \code{n - n0}.
#' @param p Total number of baseline covariates.
#' @param nlats Number of latent factors used to generate the first six
#'   covariates.
#' @param lambda Numeric vector of length 6 containing factor loadings for
#'   X1-X6.
#' @param lcor Pairwise correlation between latent factors.
#' @param imbalance_type Character string specifying the mechanism used to
#'   generate population imbalance. One of \code{"none"},
#'   \code{"x_shift"}, or \code{"latent_shift"}.
#' @param diff_var Name of the observed numeric covariate to shift when
#'   \code{imbalance_type = "x_shift"}.
#' @param shift_latent Integer identifying the latent factor to shift when
#'   \code{imbalance_type = "latent_shift"}.
#' @param diff_val Magnitude of the population shift. Interpretation depends
#'   on \code{imbalance_type}: it is on the observed covariate scale for
#'   \code{"x_shift"} and on the latent-factor scale for
#'   \code{"latent_shift"}.
#' @param trt_eff Constant treatment effect added to treated subjects.
#' @param prog Character string specifying the prognostic component of the
#'   outcome model as an R expression involving the generated covariates.
#' @param prog_var Character vector identifying prognostic variables. This is
#'   retained for downstream simulation bookkeeping and method evaluation.
#' @param hetero Whether to include treatment-effect heterogeneity.
#' @param hetero_var Prognostic variable driving heterogeneity (continuous recommended).
#' @param hetero_eff Interaction coefficient for treatment x hetero_var.
#'
#' @details
#' Subjects are ordered with external controls first and treated subjects
#' second:
#'
#' \deqn{
#' trt_i =
#' \begin{cases}
#' 0, & i = 1,\ldots,n_0,\\
#' 1, & i = n_0+1,\ldots,n.
#' \end{cases}
#' }
#'
#' The continuous outcome is generated as
#'
#' \deqn{
#' Y_i = m(X_i) + \tau\,trt_i + \epsilon_i,
#' }
#'
#' where \eqn{m(X_i)} is the prognostic model specified by \code{prog},
#' \eqn{\tau} is \code{trt_eff}, and
#' \eqn{\epsilon_i \sim N(0,1)}.
#'
#' Under \code{imbalance_type = "x_shift"}, a selected observed covariate is
#' shifted only in the external-control population.
#'
#' Under \code{imbalance_type = "latent_shift"}, a selected latent factor is
#' shifted in the external-control population before X is generated. All
#' observed covariates loading on that factor can therefore become imbalanced.
#'
#' Note that the numerical value of \code{diff_val} is not directly comparable
#' across the two imbalance mechanisms. For a direct X shift, \code{diff_val}
#' operates on the observed covariate scale. For a latent shift, the observed
#' mean difference is attenuated according to the corresponding factor loading
#' and any nonlinear transformation used to construct the observed variable.
#'
#' @return A data frame containing baseline covariates X1-Xp, the group
#'   indicator \code{trt}, and the simulated continuous outcome \code{Y}, 
#'   and true individual treatment effect tau_i.
#'
#' @examples
#' # No population imbalance
#' dat_none <- gen_data(
#'   n = 150,
#'   n0 = 100,
#'   imbalance_type = "none"
#' )
#'
#' # Direct observed-covariate imbalance
#' dat_x <- gen_data(
#'   n = 150,
#'   n0 = 100,
#'   imbalance_type = "x_shift",
#'   diff_var = "X3",
#'   diff_val = 0.5
#' )
#'
#' # Latent-factor imbalance
#' dat_latent <- gen_data(
#'   n = 150,
#'   n0 = 100,
#'   imbalance_type = "latent_shift",
#'   shift_latent = 1,
#'   diff_val = 0.5
#' )
#'
#' @seealso \code{\link{generate_X_dist}}
#'
#' @export
gen_data <- function(
    n,
    n0,
    p = 30,
    nlats = 2,
    lambda = c(0.5, 0.6, 0.7,
               0.5, 0.6, 0.7),
    lcor = 0.30,
    imbalance_type = "none",
    diff_var = "X3",
    shift_latent = 1,
    diff_val = 0,
    trt_eff = 2,
    prog = "(X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9",
    prog_var = c("X1", "X2", "X3", "X4", "X9"),
    hetero = FALSE,
    hetero_var = "X3",
    hetero_eff = 0.5
) {
  
  n1 <- n - n0
  
  trt <- c(
    rep(0, n0),
    rep(1, n1)
  )
  
  X <- generate_X_dist(
    n = n,
    p = p,
    nlats = nlats,
    lambda = lambda,
    lcor = lcor,
    trt = trt,
    imbalance_type = imbalance_type,
    diff_var = diff_var,
    shift_latent = shift_latent,
    diff_val = diff_val
  )
  
  X_trt <- cbind(
    X,
    trt = trt
  )
  
  prog_lp <- with(
    X_trt,
    eval(parse(text = prog))
  )
  
  ## Homogeneous or heterogeneous treatment effect.
  if (!hetero) {
    tau_i <- rep(trt_eff, n)
  } else {
    if (!hetero_var %in% names(X) || !is.numeric(X[[hetero_var]])) {
      stop("hetero_var must identify a numeric observed covariate")
    }
    tau_i <- trt_eff + hetero_eff * X[[hetero_var]]
  }
  
  Y <- prog_lp + trt * tau_i + stats::rnorm(n, mean = 0, sd = 1)
  
  out <- data.frame(X, trt = trt, Y = Y, tau_i = tau_i)
  attr(out, "true_att") <- mean(tau_i[trt == 1])
  attr(out, "prog_var") <- prog_var
  out
}
