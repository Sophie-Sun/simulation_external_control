library(dplyr)
library(glmnet)

source(here::here("src/generate_X_dist.R"))
source(here::here("src/gen_data.R"))

#--------------------------------------------------
# 1. Simulate data
#--------------------------------------------------
get_sim_data <- function(
    n = 150,
    n0 = 100,
    diff_var = c("X2", "X3", "X4"),
    diff_val = c(1, 1, 1),
    trt_eff = 2,
    prog = "(X1 == 'N') + 2*X2 + 0.5*X3 + 0.6*X4 + X9",
    prog_var = c("X1", "X2", "X3", "X4", "X9"),
    p = 30,
    rho = 0.8,
    seed = 12345
) {
  set.seed(12345 + seed)
  
  adat <- gen_data(
    n = n,
    n0 = n0,
    diff_var = diff_var,
    diff_val = diff_val,
    trt_eff = trt_eff,
    prog = prog,
    prog_var = prog_var,
    p = p,
    rho = rho
  )
  
  x_names <- names(adat)[grepl("^X", names(adat))]
  x_formula <- as.formula(paste("~", paste(x_names, collapse = " + ")))
  X_mat <- model.matrix(x_formula, data = adat)[, -1, drop = FALSE]
  
  list(
    adat = adat,
    X_mat = X_mat,
    x_names = x_names
  )
}

#--------------------------------------------------
# 2. Logistic helper for propensity score
#--------------------------------------------------
expit <- function(eta) {
  1 / (1 + exp(-eta))
}

#--------------------------------------------------
# 3. Run one example
#--------------------------------------------------
pss <- vector("list", 2)
for(ii in 1:2){
  sim_obj <- get_sim_data(
    seed = 2026,
    diff_val = ii,
    trt_eff = 1,
    diff_var = "X3",
    prog = "(X1 == 'N') + 2*X2 + 0.5*X3 + 0.6*X4 + X9",
    prog_var = c("X1", "X2", "X3", "X4", "X9")
  )
  
  adat <- sim_obj$adat
  X_mat <- sim_obj$X_mat
  covars_base <- adat %>% select(starts_with("X")) %>% colnames()
  ps_fit <- cv.glmnet(X_mat, adat$trt, 
                      family="binomial")
 pss[[ii]] <- data.frame(ps = predict(ps_fit, newx = X_mat, type = "response"),
             diff_val = ii,
             trt = adat$trt)
}

ps_plot <- pss %>% bind_rows() %>%
  mutate(trt_group = factor(trt, levels = c(0, 1),
                            labels = c("external", "internal")),
         imbalance = factor(diff_val, levels = c(1, 2),
                            labels = c("imbalance: moderate", "imbalance: high"))) %>%
  ggplot(aes(x = lambda.1se, fill = trt_group, color = trt_group)) +
  geom_density(alpha = 0.3, linewidth = 1) +
  geom_rug(alpha = 0.15) +
  facet_grid(~imbalance) +
  labs(
    title = "",
    x = "Estimated Propensity Score",
    y = "Density",
    fill = "Group",
    color = "Group"
  ) +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(filename = "reports/ps_overlap.pdf", ps_plot, width = 8, height = 4)

