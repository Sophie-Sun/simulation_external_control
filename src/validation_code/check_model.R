check_prog <- function(
    dat,
    prog,
    contrib
) {
  
  prog_lp <- with(
    dat,
    eval(parse(text = prog))
  )
  
  contrib_sd <- sapply(
    contrib,
    sd
  )
  
  contrib_var <- sapply(
    contrib,
    var
  )
  
  out <- data.frame(
    variable = names(contrib),
    contribution_sd = contrib_sd,
    sd_relative_to_total =
      contrib_sd / sd(prog_lp),
    variance_relative_to_total =
      contrib_var / var(prog_lp),
    cor_with_total = sapply(
      contrib,
      function(x) {
        cor(x, prog_lp)
      }
    )
  )
  
  cat(
    "\nOverall prognostic score:\n"
  )
  
  print(
    c(
      mean = mean(prog_lp),
      sd = sd(prog_lp),
      variance = var(prog_lp),
      prognostic_R2 =
        var(prog_lp) /
        (var(prog_lp) + 1)
    )
  )
  
  cat(
    "\nIndividual contributions:\n"
  )
  
  out %>%
    arrange(
      desc(variance_relative_to_total)
    )
}

prog_test <- paste0(
  "0.4*(X1 == 'Y') + ",
  "0.4*log1p(X2) + ",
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


contrib <- with(
  dat_prog,
  list(
    X1  = 0.4 * (X1 == "Y"),
    X2  = 0.4 * log1p(X2),   #0.15*X2
    X3  = 0.4 * X3,
    X4  = 0.4 * X4,
    X5  = 0.4 * (X5 == "Y"),
    X9  = 0.3 * X9,
    X10 = 0.3 * X10
  )
)

check_prog(
  dat = dat_prog,
  prog = prog_test,
  contrib = contrib
)
