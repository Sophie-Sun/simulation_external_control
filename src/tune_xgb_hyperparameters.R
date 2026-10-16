### Choose fixed xgboost hyperparameters for the small-sample simulation.
###
### For every simulation cell (prognostic scenario x n1 x latent diff_val) we
### draw `n_rep` training sets from the DGM and one large independent test set,
### fit xgboost over a hyperparameter grid, and record the true out-of-sample
### loss of the two nuisance models used by TMLE/AIPW/DML:
###   - Q (outcome) model, Y ~ A + X: MSE against the true conditional mean
###     m(X) + tau * A (excess risk, no irreducible noise)
###   - g (propensity) model, A ~ X: test-set log loss
### cv.glmnet is fitted on the same data as a reference.
###
### Training uses `train_frac` of each simulated sample to mimic the size of
### the SuperLearner training folds (5-fold CV -> 80%). Seeds are offset from
### the simulation seeds so the tuning data are independent of the evaluation
### data.
###
### Configurations are ranked by the loss relative to the best configuration in
### each cell, averaged over cells (each cell weighted equally).
###
### Usage (from the project root):
###   Rscript src/tune_xgb_hyperparameters.R [n_rep] [n_cores]
###   e.g. Rscript src/tune_xgb_hyperparameters.R 20 8

library(dplyr)
library(ggplot2)
library(glmnet)
library(xgboost)

source(file.path("src", "generate_X_dist.R"))
source(file.path("src", "generate_data.R"))

args <- commandArgs(trailingOnly = TRUE)
n_rep <- if(length(args) >= 1) as.integer(args[1]) else 20L
n_cores <- if(length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)
out_dir <- file.path("reports", "xgb_tuning")

## ---- simulation design (same as run_sim_clustermq_xgb_final.R) ----
prog_settings <- list(
  linear = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
  nonlinear = "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9"
)
n1_grid <- c(20, 40, 60, 100)
diff_grid <- c(0, 1, 2)
trt_eff <- 0.5
control_ratio <- 2
train_frac <- 0.8
n1_test <- 2000
seed_offset <- 900000

## ---- hyperparameter grid ----
## nrounds is evaluated at checkpoints of a single fit (iterationrange)
hp_grid <- expand.grid(
  max_depth = c(1, 2, 3, 4),
  eta = c(0.01, 0.05, 0.1, 0.3),
  min_child_weight = c(1, 5, 10),
  subsample = c(0.8, 1),
  stringsAsFactors = FALSE
)
nrounds_grid <- c(25, 50, 100, 200, 500, 1000)
## previous simulation setting, kept as the reference row in the output
current_cfg <- list(max_depth = 3, eta = 0.1, min_child_weight = 1,
                    subsample = 1, nrounds = 200)

sim_data <- function(n1, diff_val, prog) {
  gen_data(
    n = n1 * (1 + control_ratio), n0 = n1 * control_ratio,
    p = 30, nlats = 3, lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    imbalance_type = "latent_shift", shift_latent = 1,
    diff_val = diff_val, trt_eff = trt_eff, prog = prog
  )
}

## design matrices built as in SL.xgb(); Q also gets the treatment column
make_x <- function(dat, with_trt) {
  X <- dat %>% dplyr::select(starts_with("X"))
  if (with_trt) X <- cbind(A = dat$trt, X)
  model.matrix(~ . - 1, data = X)
}

true_mean <- function(dat, prog) {
  with(dat, eval(parse(text = prog))) + dat$trt * dat$tau_i
}

logloss <- function(y, p) {
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  -mean(y * log(p) + (1 - y) * log(1 - p))
}

## iterationrange is half-open in xgboost < 2.0 and inclusive from 2.0 onward
iter_range <- if (packageVersion("xgboost") >= "2.0.0") function(k) c(1, k) else function(k) c(1, k + 1)

xgb_path_loss <- function(x, y, x_test, target, objective, hp) {
  fit <- xgboost::xgb.train(
    params = list(objective = objective, max_depth = hp$max_depth, eta = hp$eta,
                  min_child_weight = hp$min_child_weight, subsample = hp$subsample,
                  nthread = 1),
    data = xgboost::xgb.DMatrix(x, label = y),
    nrounds = max(nrounds_grid), verbose = 0
  )
  dtest <- xgboost::xgb.DMatrix(x_test)
  vapply(nrounds_grid, function(k) {
    pred <- predict(fit, dtest, iterationrange = iter_range(k))
    if (objective == "binary:logistic") logloss(target, pred) else mean((target - pred)^2)
  }, numeric(1))
}

one_cell_rep <- function(task) {
  prog <- prog_settings[[task$scenario]]

  set.seed(seed_offset + 1000 * task$cell_id)
  test <- sim_data(n1_test, task$diff_val, prog)
  set.seed(seed_offset + 1000 * task$cell_id + task$rep)
  train <- sim_data(task$n1, task$diff_val, prog)
  ## stratified subsample mimicking a SuperLearner training fold
  idx <- unlist(lapply(split(seq_len(nrow(train)), train$trt), function(i)
    sample(i, round(train_frac * length(i)))))
  train <- train[sort(idx), ]

  xq <- make_x(train, TRUE);  xq_test <- make_x(test, TRUE)
  xg <- make_x(train, FALSE); xg_test <- make_x(test, FALSE)
  mu_test <- true_mean(test, prog)

  res <- vector("list", nrow(hp_grid))
  for (h in seq_len(nrow(hp_grid))) {
    hp <- hp_grid[h, ]
    lq <- xgb_path_loss(xq, train$Y, xq_test, mu_test, "reg:squarederror", hp)
    lg <- xgb_path_loss(xg, train$trt, xg_test, test$trt, "binary:logistic", hp)
    res[[h]] <- data.frame(hp[rep(1, length(nrounds_grid)), ], nrounds = nrounds_grid,
                           loss_Q = lq, loss_g = lg, row.names = NULL)
  }
  res <- bind_rows(res)

  ## cv.glmnet reference (lambda.min, as in SL.glmnet)
  fq <- cv.glmnet(xq, train$Y, family = "gaussian", nfolds = 5)
  fg <- cv.glmnet(xg, train$trt, family = "binomial", nfolds = 5)
  glm_Q <- mean((mu_test - as.numeric(predict(fq, xq_test, s = "lambda.min")))^2)
  glm_g <- logloss(test$trt, as.numeric(predict(fg, xg_test, s = "lambda.min", type = "response")))

  res %>% mutate(scenario = task$scenario, n1 = task$n1, diff_val = task$diff_val,
                 rep = task$rep, glmnet_Q = glm_Q, glmnet_g = glm_g)
}

cells <- expand.grid(scenario = names(prog_settings), n1 = n1_grid,
                     diff_val = diff_grid, stringsAsFactors = FALSE)
cells$cell_id <- seq_len(nrow(cells))
tasks <- merge(cells, data.frame(rep = seq_len(n_rep)))
tasks <- split(tasks, seq_len(nrow(tasks)))

## sanity check: a truncated prediction at k rounds equals a model trained for k rounds
local({
  set.seed(1)
  x <- matrix(rnorm(400), 80); y <- rnorm(80); k <- 7
  pr <- list(objective = "reg:squarederror", max_depth = 2, eta = 0.3, nthread = 1)
  f_long <- xgboost::xgb.train(pr, xgboost::xgb.DMatrix(x, label = y), nrounds = 20, verbose = 0)
  f_k <- xgboost::xgb.train(pr, xgboost::xgb.DMatrix(x, label = y), nrounds = k, verbose = 0)
  stopifnot(isTRUE(all.equal(predict(f_long, xgboost::xgb.DMatrix(x), iterationrange = iter_range(k)),
                             predict(f_k, xgboost::xgb.DMatrix(x)), tolerance = 1e-6)))
})

cat(sprintf("%d cells x %d reps = %d datasets, %d hp configs x %d nrounds, %d cores\n",
            nrow(cells), n_rep, length(tasks), nrow(hp_grid), length(nrounds_grid), n_cores))
t0 <- Sys.time()
raw <- parallel::mclapply(tasks, one_cell_rep, mc.cores = n_cores, mc.set.seed = FALSE)
failed <- vapply(raw, inherits, logical(1), "try-error")
if (all(failed)) stop("all datasets failed: ", as.character(raw[[1]]))
if (any(failed)) warning(sum(failed), " datasets failed: ", as.character(raw[[which(failed)[1]]]))
raw <- bind_rows(raw[!failed])
cat("Elapsed:", format(Sys.time() - t0), "\n")

## ---- aggregate ----
hp_cols <- c("max_depth", "eta", "min_child_weight", "subsample", "nrounds")
cell_cols <- c("scenario", "n1", "diff_val")

cell_mean <- raw %>%
  group_by(across(all_of(c(cell_cols, hp_cols)))) %>%
  summarise(loss_Q = mean(loss_Q), loss_g = mean(loss_g),
            glmnet_Q = mean(glmnet_Q), glmnet_g = mean(glmnet_g), .groups = "drop") %>%
  group_by(across(all_of(cell_cols))) %>%
  mutate(rel_Q = loss_Q / min(loss_Q), rel_g = loss_g / min(loss_g)) %>%
  ungroup()

rank_cfg <- function(dat) {
  dat %>%
    group_by(across(all_of(hp_cols))) %>%
    summarise(worst_rel_Q = max(rel_Q), worst_rel_g = max(rel_g),
              rel_Q = mean(rel_Q), rel_g = mean(rel_g),
              Q_vs_glmnet = mean(loss_Q / glmnet_Q),
              g_vs_glmnet = mean(loss_g / glmnet_g), .groups = "drop") %>%
    mutate(rel_combined = (rel_Q + rel_g) / 2) %>%
    arrange(rel_combined)
}

ranking <- rank_cfg(cell_mean)
ranking_by_n1 <- cell_mean %>% group_by(n1) %>% group_modify(~ rank_cfg(.x)) %>% ungroup()

is_cfg <- function(d, cfg) Reduce(`&`, Map(function(k, v) d[[k]] == v, names(cfg), cfg))
best <- list(
  combined = ranking %>% slice_min(rel_combined, n = 1, with_ties = FALSE),
  Q_only = ranking %>% slice_min(rel_Q, n = 1, with_ties = FALSE),
  g_only = ranking %>% slice_min(rel_g, n = 1, with_ties = FALSE),
  current = ranking %>% filter(is_cfg(ranking, current_cfg))
)
best_tab <- bind_rows(best, .id = "criterion")
best_by_n1 <- ranking_by_n1 %>% group_by(n1) %>% slice_min(rel_combined, n = 1, with_ties = FALSE)

options(width = 200)
cat("\n== Top 10 configurations (equal weight over all cells) ==\n")
print(as.data.frame(head(ranking, 10)), digits = 3)
cat("\n== Best per criterion vs current setting ==\n")
print(as.data.frame(best_tab), digits = 3)
cat("\n== Best combined configuration by n1 ==\n")
print(as.data.frame(best_by_n1), digits = 3)

## ---- outputs ----
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(ranking, file.path(out_dir, "xgb_tuning_ranking.csv"), row.names = FALSE)
write.csv(ranking_by_n1, file.path(out_dir, "xgb_tuning_ranking_by_n1.csv"), row.names = FALSE)
write.csv(best_tab, file.path(out_dir, "xgb_tuning_best.csv"), row.names = FALSE)
write.csv(cell_mean, file.path(out_dir, "xgb_tuning_cell_means.csv"), row.names = FALSE)

## relative loss along the boosting path, best min_child_weight/subsample per panel
plot_dat <- ranking %>%
  group_by(max_depth, eta, nrounds) %>%
  summarise(rel_Q = min(rel_Q), rel_g = min(rel_g), .groups = "drop")
plot_dat <- bind_rows(
  plot_dat %>% transmute(max_depth, eta, nrounds, model = "Outcome model (Q)", rel_loss = rel_Q),
  plot_dat %>% transmute(max_depth, eta, nrounds, model = "Propensity model (g)", rel_loss = rel_g)
)
p <- ggplot(plot_dat, aes(nrounds, rel_loss, colour = factor(max_depth))) +
  geom_line() + geom_point(size = 1) +
  facet_grid(model ~ paste("eta =", eta), scales = "free_y") +
  scale_x_log10() +
  labs(x = "nrounds", y = "Mean loss relative to best config in cell",
       colour = "max_depth") +
  theme_bw(base_size = 13) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "xgb_tuning_path.pdf"), p, width = 12, height = 6.5)
