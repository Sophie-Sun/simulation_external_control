## an example of generating data

library(dplyr)
library(ggplot2)

here::i_am("src/case_example.R")
source("src/generate_X_dist.R")
source("src/generate_X_syn.R")
source("src/generate_y.R")
source("src/generate_trt.R")
### generate from pre-specified distribution
n <- 150
X <- generate_X_dist(n = n, p = 10, rho = 0.5)

# # Data frame with columns for logistic regression propensity score model
# ps_model_mat <- model.matrix(~ X3, X)
# 
# # Solve for beta_0 and beta_1 of propensity score model.
# prop_score_beta <- 
#   nleqslv::nleqslv(c(0, 0),
#                    solve_for_beta,
#                    ps_model_mat = ps_model_mat,
#                    n0 = n*2/3,
#                    n1 = n*1/3,
#                    prop_score_covariate_diff = 0.5)$x
# prop_score_beta

# ## coefficient are chosen such that E(P(T=1|X)) = 0.33 
# ## and with E(X3|T=1) - E(X3|T=1) = 1.2 (< 50% overlap in ps score)
ps <- plogis(-1.087 + 1.822*X$X3)
trt <- stats::rbinom(n = n, size = 1, prob = ps)
mean(ps)
mean(trt)
data.frame(ps = ps, trt = as.character(trt), X3 = X$X3) %>%
  group_by(trt) %>% summarise(mean_X3 = mean(X3))

## 
data.frame(ps = ps, trt = as.character(trt), X3 = X$X3) %>%
  ggplot(aes(ps, group = trt, color = trt, fill = trt)) +
  geom_histogram(aes(y = ..density..), position = "identity", alpha = 0.5) +
  geom_density(alpha = 0.3) 

data.frame(ps = ps, trt = as.character(trt), X3 = X$X3) %>%
  ggplot(aes(X3, group = trt, color = trt, fill = trt)) +
  geom_histogram(aes(y = ..density..), position = "identity", alpha = 0.5) +
  geom_density(alpha = 0.3)

## generating outcome
fx <- with(X, 3+(X1 == "N") + 0.5*X3 + 0.5*(X5 == "Y") + trt)
y <- fx + rnorm(n)
adat <- cbind(X, trt = trt, y = y)

lm(y ~ X1 + X2 +X3 + X5 + trt, data = adat)
