### debug TMLE result

# ============================================================
# Diagnose TMLE bias
# ============================================================

tmle_debug <- result %>%
  filter(
    grepl("tmle", method, ignore.case = TRUE)
  ) %>%
  group_by(
    outcome_scenario,
    diff_val,
    trt_eff,
    n1
  ) %>%
  summarise(
    n_success = sum(!is.na(est)),
    
    true_att = first(true_att),
    
    mean_est = mean(est, na.rm = TRUE),
    
    bias = mean(est - true_att, na.rm = TRUE),
    
    # Ratio can reveal whether estimate is scaling
    # incorrectly with the true effect
    est_over_truth = ifelse(
      first(true_att) != 0,
      mean(est, na.rm = TRUE) / first(true_att),
      NA_real_
    ),
    
    empirical_sd = sd(est, na.rm = TRUE),
    avg_se = mean(se, na.rm = TRUE),
    
    .groups = "drop"
  )

tmle_debug %>% filter(diff_val == 0, outcome_scenario == "Linear")


#### debug tmle

# ============================================================
# Debug the exact dataset that fails
# ============================================================

set.seed(1)

# Generate exactly the same dataset using your existing
# simulation code for:
#
# n1 = 100
# n0 = 200
# diff_val = 0
# treatment effect = [same value as failed scenario]
#
# Then define:
# Y <- ...
# A <- ...
# W <- ...

adat <- gen_data(
  n = 300,
  n0 = 200,
  p = 30,
  nlats = 3,
  lcor = 0.3,
  lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
  
  imbalance_type = "latent_shift",
  diff_val = 0,
  
  prog = "(X1 == 'N') + 0.7*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
  trt_eff = 0
)

xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
## transform X into matrix from data.frame
form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
W <- model.matrix(lm(form, data = adat))[, -1]
Y <- adat$Y
A <- adat$trt
X <- adat %>% dplyr::select(starts_with("X"))

# ------------------------------------------------------------
# TEST 1: simplest possible TMLE
# ------------------------------------------------------------

fit1 <- tmle(
  Y = Y,
  A = A,
  W = W,
  family = "gaussian",
  Q.SL.library = c("SL.glm"),
  g.SL.library = c("SL.glm"),
  B = 100
)


# ------------------------------------------------------------
# TEST 2: glmnet only
# ------------------------------------------------------------

fit2 <- tmle(
  Y = Y,
  A = A,
  W = W,
  family = "gaussian",
  Q.SL.library = c("SL.glmnet"),
  g.SL.library = c("SL.glmnet"),
  B = 100
)


# ------------------------------------------------------------
# TEST 3: your full SuperLearner library
# but NO prescreening
# ------------------------------------------------------------

fit3 <- tmle(
  Y = Y,
  A = A,
  W = W,
  family = "gaussian",
  Q.SL.library =
    c("SL.glmnet", "SL.ranger", "SL.rpart"),
  g.SL.library =
    c("SL.glmnet", "SL.ranger", "SL.rpart"),
  prescreenW.g = FALSE,
  V.Q = 5,
  V.g = 5,
  B = 100
)


# ------------------------------------------------------------
# TEST 4: full specification currently used
# ------------------------------------------------------------

fit4 <- tmle(
  Y = Y,
  A = A,
  W = W,
  family = "gaussian",
  fluctuation = "logistic",
  Q.SL.library =
    c("SL.glmnet", "SL.ranger", "SL.rpart"),
  g.SL.library =
    c("SL.glmnet", "SL.ranger", "SL.rpart"),
  prescreenW.g = TRUE,
  V.Q = 5,
  V.g = 5,
  B = 100
)
