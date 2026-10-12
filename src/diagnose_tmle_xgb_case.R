### Diagnose one extreme TMLE-xgboost replicate (linear, seed 48, n1 = 60, diff_val = 1.5, trt_eff = 0):
### TMLE estimate ~ -11.3 under both gbound = 1e-12 and the default bound.
### Run interactively from the project root, section by section.

library(dplyr)
rlib_path <- if (dir.exists("rlib")) "rlib" else "/home/sunhud/Projects/simulation_external_control/rlib"
.libPaths(c(rlib_path, .libPaths()))
library(SuperLearner)
library(tmle)

source("src/generate_X_dist.R")
source("src/generate_data.R")
source("src/funs_method.R")   # SL.xgb / predict.SL.xgb

# ------------------------------------------------------------
# 1. Rebuild the simulated dataset exactly as in one_sim()
# ------------------------------------------------------------

case <- list(seed = 48, n1 = 60, diff_val = 1.5, trt_eff = 0,
             prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9")
gbound <- 1e-12   # NULL -> tmle default bound

set.seed(12345 + case$seed)
n0 <- 2L * case$n1
adat <- gen_data(n = n0 + case$n1, n0 = n0, p = 30, nlats = 3, lcor = 0.30,
                 lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
                 imbalance_type = "latent_shift", shift_latent = 1,
                 diff_var = "X3", diff_val = case$diff_val, trt_eff = case$trt_eff,
                 prog = case$prog, prog_var = c("X1", "X2", "X3", "X4", "X9"))
true_att <- attr(adat, "true_att")
Y <- adat$Y
A <- adat$trt
X <- dplyr::select(adat, starts_with("X"))
m_true <- with(adat, eval(parse(text = case$prog)))   # true E[Y(0) | X]

summary(Y)
tapply(Y, A, summary)
# Naive difference in means vs truth
c(naive = mean(Y[A == 1]) - mean(Y[A == 0]), true_att = true_att)

# ------------------------------------------------------------
# 2. TMLE with different Q / g learner combinations
# ------------------------------------------------------------

libs <- list(
  xgb    = c("SL.glmnet", "SL.xgb", "SL.rpart"),
  ranger = c("SL.glmnet", "SL.ranger", "SL.rpart"),
  glmnet = c("SL.glmnet")
)
combos <- data.frame(
  Q = c("xgb", "xgb",    "ranger", "ranger", "glmnet"),
  g = c("xgb", "ranger", "xgb",    "ranger", "glmnet")
)

run_tmle <- function(Q, g) {
  set.seed(2025)
  tmle(Y = Y, A = A, W = X, family = "gaussian", fluctuation = "logistic",
       Q.SL.library = libs[[Q]], g.SL.library = libs[[g]],
       gbound = gbound, prescreenW.g = TRUE, V.Q = 5, V.g = 5, B = 100)
}

fits <- lapply(seq_len(nrow(combos)), function(i) run_tmle(combos$Q[i], combos$g[i]))
names(fits) <- paste0("Q=", combos$Q, " / g=", combos$g)

tmle_table <- bind_rows(lapply(names(fits), function(nm) {
  att <- fits[[nm]]$estimate$ATT
  g1W <- fits[[nm]]$g$g1W
  data.frame(combo = nm, est = att$psi, se_bs = sqrt(att$bs.var),
             g_min_ctrl = min(g1W[A == 0]), g_max_ctrl = max(g1W[A == 0]),
             max_ctrl_weight = max(g1W[A == 0] / (1 - g1W[A == 0])))
}))
print(tmle_table, digits = 3)

# SuperLearner weights for Q and g in each combo
lapply(fits, function(f) list(Q = f$Qinit$coef, g = f$g$coef))

# ------------------------------------------------------------
# 3. Outcome model on its own: are counterfactual predictions sensible?
# ------------------------------------------------------------
# For the ATT, Q0W among the treated drives the estimate; truth is m_true.

fit_Q <- function(lib) {
  set.seed(2025)
  newX <- rbind(data.frame(X, A = 1), data.frame(X, A = 0))
  sl <- SuperLearner(Y = Y, X = data.frame(X, A = A), newX = newX,
                     family = gaussian(), SL.library = lib,
                     cvControl = list(V = 5))
  n <- length(Y)
  list(sl = sl,
       Q1 = sl$SL.predict[1:n], Q0 = sl$SL.predict[n + 1:n],
       Q1_lib = sl$library.predict[1:n, , drop = FALSE],
       Q0_lib = sl$library.predict[n + 1:n, , drop = FALSE])
}

Q_fits <- lapply(libs, fit_Q)

Q_table <- bind_rows(lapply(names(Q_fits), function(nm) {
  q <- Q_fits[[nm]]
  data.frame(Q_library = nm,
             plugin_att = mean(q$Q1[A == 1] - q$Q0[A == 1]),
             rmse_Q0_treated = sqrt(mean((q$Q0[A == 1] - m_true[A == 1])^2)),
             range_Q0_treated = paste(round(range(q$Q0[A == 1]), 2), collapse = " to "))
}))
print(Q_table, digits = 3)

# Per-learner plug-in ATT and SL weights (which learner drives the bias?)
lapply(Q_fits, function(q) rbind(
  weight = q$sl$coef,
  plugin_att = colMeans(q$Q1_lib[A == 1, , drop = FALSE] - q$Q0_lib[A == 1, , drop = FALSE])
))

# ------------------------------------------------------------
# 4. Plots: predicted vs true Y(0) among treated, and control weights
# ------------------------------------------------------------

op <- par(mfrow = c(1, 2))
plot(m_true[A == 1], Q_fits$xgb$Q0[A == 1], pch = 19, col = "#0072B2",
     xlab = "True E[Y(0) | X], treated", ylab = "Predicted Q0W, treated",
     main = "Outcome model: xgb vs ranger library")
points(m_true[A == 1], Q_fits$ranger$Q0[A == 1], pch = 1, col = "#D55E00")
abline(0, 1, lty = 2)
legend("topleft", c("xgb", "ranger"), pch = c(19, 1), col = c("#0072B2", "#D55E00"), bty = "n")

g_xgb <- fits[["Q=xgb / g=xgb"]]$g$g1W
g_rgr <- fits[["Q=ranger / g=ranger"]]$g$g1W
plot(g_rgr[A == 0], g_xgb[A == 0], pch = 19, xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Propensity score (ranger library), controls",
     ylab = "Propensity score (xgb library), controls",
     main = "Propensity score among controls")
abline(0, 1, lty = 2)
par(op)
