library(dplyr)
library(ggplot2)
library(cobalt)

here::i_am("src/check_code.R")
source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method.R"))

set.seed(2026)

## -----------------------------
## 1. Generate a large X dataset
## -----------------------------

n_diag <- 4500
trt <- c(rep(0, 3000), rep(1, 1500))

X_diag <- generate_X_dist(
  n = n_diag,
  p = 30,
  nlats = 2,
  lambda = c(0.5, 0.6, 0.7,
             0.5, 0.6, 0.7),
  lcor = 0.40,
  trt = trt,
  imbalance_type = "x_shift",
  diff_var = "X3",
  diff_val = 1
)

str(X_diag)
summary(X_diag[, 1:6])

## -----------------------------
## 2. Correlations
## -----------------------------

continuous_vars <- c("X2", "X3", "X4")
round(
  cor(
    X_diag[, continuous_vars],
    use = "complete.obs"
  ),
  2
)

pairs(
  X_diag[, continuous_vars],
  main = "Observed continuous covariates"
)


L <- attr(X_diag, "L")
Z <- attr(X_diag, "latent_Z")

colnames(L) <- paste0("L", 1:6)
colnames(Z) <- paste0("Z", 1:2)

round(cor(L), 2)
round(cor(Z), 2)


#### check for imbalance
## -----------------------------
n1_diag <- 1500
n0_diag <- 3000
n_diag  <- n1_diag + n0_diag

## 4. Moderate imbalance
## -----------------------------

set.seed(2026)

dat_05 <- gen_data(
  n = n_diag,
  n0 = n0_diag,
  p = 30,
  nlats = 2,
  lambda = c(0.5, 0.6, 0.7,
             0.5, 0.6, 0.7),
  lcor = 0.30,
  imbalance_type = "x_shift",
  diff_var = "X3",
  diff_val = 0.5,
  trt_eff = 2
)

## -----------------------------
## 5. Strong imbalance
## -----------------------------

set.seed(2026)

dat_15 <- gen_data(
  n = n_diag,
  n0 = n0_diag,
  p = 30,
  nlats = 2,
  lambda = c(0.5, 0.6, 0.7,
             0.5, 0.6, 0.7),
  lcor = 0.30,
  imbalance_type = "x_shift",
  diff_var = "X3",
  diff_val = 1.5,
  trt_eff = 2
)

dat_05 %>%
  group_by(trt) %>%
  summarise(
    n = n(),
    mean_X3 = mean(X3),
    sd_X3 = sd(X3)
  )

dat_15 %>%
  group_by(trt) %>%
  summarise(
    n = n(),
    mean_X3 = mean(X3),
    sd_X3 = sd(X3)
  )

### raw SMD
calc_smd <- function(dat, var) {
  
  x0 <- dat[dat$trt == 0, var]
  x1 <- dat[dat$trt == 1, var]
  
  pooled_sd <- sqrt(
    (var(x0) + var(x1)) / 2
  )
  
  (mean(x1) - mean(x0)) / pooled_sd
}

calc_smd(dat_05, "X3")
calc_smd(dat_15, "X3")

### overlap
ggplot(
  dat_15,
  aes(
    x = X3,
    fill = factor(trt),
    color = factor(trt)
  )
) +
  geom_density(alpha = 0.20) +
  labs(
    title = "X3 overlap: diff_val = 1.5",
    fill = "Treatment",
    color = "Treatment"
  ) +
  theme_bw()
