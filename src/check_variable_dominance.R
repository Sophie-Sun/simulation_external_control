### calculate coefficient of X2

# ============================================================
# Calibrate beta for X2 to target a specified variance ratio
# ============================================================

calibrate_beta_x2 <- function(
    X,
    form = c("linear", "log"),
    target = 0.30,
    beta_grid = seq(0.4, 3, by = 0.1),
    beta_x9 = 0.5
) {
  
  form <- match.arg(form)
  
  # X2 transformation
  x2_term <- switch(
    form,
    linear = X$X2,
    log    = log(X$X2)
  )
  
  # Other prognostic terms
  other_lp <-
    as.numeric(X$X1 == "N") +
    0.5 * X$X3 +
    0.6 * X$X4 +
    beta_x9 * X$X9
  
  out <- lapply(beta_grid, function(beta) {
    
    term_x2 <- beta * x2_term
    lp <- other_lp + term_x2
    
    # Rough contribution of X2
    variance_ratio <- var(term_x2) / var(lp)
    
    data.frame(
      beta = beta,
      variance_ratio = variance_ratio,
      sd_x2_term = sd(term_x2),
      sd_lp = sd(lp),
      var_lp = var(lp),
      outcome_sd = sqrt(var(lp) + 1)
    )
  })
  
  out <- do.call(rbind, out)
  
  # Find beta closest to target
  best <- out[
    which.min(abs(out$variance_ratio - target)),
  ]
  
  list(
    best = best,
    all = out
  )
}

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))
# Generate a large reference population with NO imbalance
set.seed(123)

# Replace this with your actual generator call
X <- generate_X_dist(
  n = 100000,
  p = 30,
  nlats = 3,
  lcor = 0.3,
  lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7)
)

# Linear X2 scenario
cal_linear <- calibrate_beta_x2(
  X = X,
  form = "linear",
  target = 0.30
)

cal_linear$best


# Nonlinear log(X2) scenario
cal_log <- calibrate_beta_x2(
  X = X,
  form = "log",
  target = 0.30
)

cal_log$best

check_prog <- function(X, beta_x2, form, beta_x9 = 0.5) {
  
  if (form == "linear") {
    x2 <- beta_x2 * X$X2
  } else if (form == "log") {
    x2 <- beta_x2 * log(X$X2)
  }
  
  terms <- data.frame(
    X1 = as.numeric(X$X1 == "N"),
    X2 = x2,
    X3 = 0.5 * X$X3,
    X4 = 0.6 * X$X4,
    X9 = beta_x9 * X$X9
  )
  
  lp <- rowSums(terms)
  
  result <- data.frame(
    variable = names(terms),
    sd = sapply(terms, sd),
    variance = sapply(terms, var),
    variance_ratio = sapply(terms, var) / var(lp),
    cor_with_total = sapply(
      terms,
      function(z) cor(z, lp)
    )
  )
  
  cat("Prognostic score SD:", sd(lp), "\n")
  cat("Prognostic score variance:", var(lp), "\n")
  cat(
    "Approximate prognostic R2:",
    var(lp) / (var(lp) + 1),
    "\n"
  )
  cat(
    "Marginal outcome SD:",
    sqrt(var(lp) + 1),
    "\n\n"
  )
  
  result
}

linear_check <- check_prog(
  X,
  beta_x2 = 0.7,
  form = "linear"
)

linear_check


log_check <- check_prog(
  X,
  beta_x2 = 0.6,
  form = "log"
)

log_check

cal_linear$best$var_lp
cal_log$best$var_lp

cal_linear$best$outcome_sd
cal_log$best$outcome_sd
