### check for model coefficient

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

set.seed(2026)

prog_test <- paste0(
  "0.4*(X1 == 'Y') + ",
  "0.4*log10(X2) + ",
  "0.4*X3 + ",
  "0.4*X4 + ",
  "0.4*(X5 == 'Y') + ",
  "0.3*X9 + ",
  "0.3*X10"
)

prog_var_test <- c(
  "X1", "X2", "X3",
  "X4", "X5", 
  "X9", "X10"
)

dat_prog <- gen_data(
  n = 10000,
  n0 = 5000,
  p = 30,
  
  nlats = 2,
  lambda = c(
    0.5, 0.6, 0.7,
    0.5, 0.6, 0.7
  ),
  lcor = 0.30,
  
  imbalance_type = "none",
  diff_val = 0,
  
  trt_eff = 2,
  
  prog = prog_test,
  prog_var = prog_var_test
)

prog_lp <- with(
  dat_prog,
  eval(parse(text = prog_test))
)

summary(prog_lp)
sd(prog_lp)
var(prog_lp)

prog_var <- var(prog_lp)
prog_R2 <- prog_var / (prog_var + 1)
prog_R2

prog_contrib <- dat_prog %>%
  transmute(
    X1  = 0.4 * (X1 == "Y"),
    X2  = 0.4 * log1p(X2),
    X3  = 0.4 * X3,
    X4  = 0.4 * X4,
    X5  = 0.4 * (X5 == "Y"),
    X9  = 0.3 * X9,
    X10 = 0.3 * X10
  )

contrib_sd <- sapply(
  prog_contrib,
  sd
)

round(contrib_sd, 3)
round(
  contrib_sd / sd(prog_lp),
  3
)


prog_summary <- data.frame(
  variable = names(prog_contrib),
  coefficient_contribution_sd = sapply(
    prog_contrib,
    sd
  ),
  variance_ratio = sapply(
    prog_contrib,
    var
  ) / var(prog_lp),
  correlation_with_prog = sapply(
    prog_contrib,
    function(x) cor(
      x,
      prog_lp
    )
  )
)

prog_summary <- prog_summary %>%
  arrange(
    desc(variance_ratio)
  )

prog_summary
