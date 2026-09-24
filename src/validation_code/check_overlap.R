#### check overlap

diff_grid <- c(0, 0.5, 1, 1.5, 2)

diag_list <- lapply(diff_grid, function(d) {
  
  set.seed(2026)
  
  dat <- gen_data(
    n = n_diag,
    n0 = n0_diag,
    p = 30,
    nlats = 2,
    lambda = c(0.5, 0.6, 0.7,
               0.5, 0.6, 0.7),
    lcor = 0.40,
    imbalance_type = "latent_shift",
    shift_latent = 1,
    diff_val = d,
    trt_eff = 2
  )
  
  dat$diff_val <- d
  dat
})

diag_dat <- bind_rows(diag_list)

ggplot(
  diag_dat,
  aes(
    x = X4,
    color = factor(trt),
    fill = factor(trt)
  )
) +
  geom_density(alpha = 0.15) +
  facet_wrap(~ diff_val) +
  labs(
    title = "Overlap under different imbalance levels",
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw()

#### after shift of X3, check balance for all X1-X6
cobalt::bal.tab(
  trt ~ X1 + X2 + X3 + X4 + X5 + X6,
  data = diag_dat %>% filter(diff_val == 1.5),
  un = TRUE
)

### check propensity score overlap
dat_check <- diag_dat %>%
  filter(diff_val == 1.5)

## Estimate propensity score
ps_fit <- glm(
  trt ~ X1 + X2 + X3 + X4 + X5 + X6,
  data = dat_check,
  family = binomial()
)

## Add estimated propensity score
dat_check$ps <- predict(
  ps_fit,
  type = "response"
)

summary(dat_check$ps)
ggplot(
  dat_check,
  aes(
    x = ps,
    fill = factor(trt),
    color = factor(trt)
  )
) +
  geom_density(alpha = 0.2) +
  labs(
    x = "Estimated propensity score",
    y = "Density",
    fill = "Group",
    color = "Group",
    title = "Propensity score overlap"
  ) +
  theme_bw()

### check overlap
ps0 <- dat_check$ps[dat_check$trt == 0]
ps1 <- dat_check$ps[dat_check$trt == 1]

overlap_lower <- max(
  min(ps0),
  min(ps1)
)

overlap_upper <- min(
  max(ps0),
  max(ps1)
)

c(
  overlap_lower = overlap_lower,
  overlap_upper = overlap_upper
)

mean(
  dat_check$ps < overlap_lower |
    dat_check$ps > overlap_upper
)
