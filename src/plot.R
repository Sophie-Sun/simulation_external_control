### plot the result
library(dplyr)
library(ggplot2)

here::i_am("src/plot.R")

result <- readRDS(here::here("data/result_20250601.rds")) %>% bind_rows()
table(result$diff_val)
table(result$y_form)

## extract true treatment effect
result <- result %>% 
  mutate(trt_effect = case_when(y_form == "1*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9" ~ 1,
                                y_form == "2*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9" ~ 2,
                                y_form == "3*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9" ~ 3),
         bias = trt_effect - est) 

### bias of treatment effect
result %>% ggplot(aes(factor(trt_effect), bias, color = method)) +
  geom_boxplot() +
  facet_wrap(~ diff_val, 
             labeller = labeller(diff_val = c("0" = "imbalance: 0", 
                                               "0.5" = "imbalance: 0.5",
                                               "1" = "imbalance: 1"))) + 
  theme_bw() +
  xlab("True treatment effect") 
  

### bias mean and sd
result %>% 
  group_by(method, trt_effect, diff_val) %>%
  mutate(bias_m = mean(bias, na.rm = T),
         bias_se = sd(bias, na.rm = T)/sqrt(sum(!is.na(bias)))) %>%
  ggplot(aes(trt_effect, bias_m, color = method)) +
  geom_line() + geom_point() +
  geom_errorbar(aes(ymin = bias_m - bias_se,
                    ymax = bias_m + bias_se), width = 0.2) +
  facet_wrap(~ diff_val, 
             labeller = labeller(diff_val = c("0" = "imbalance: 0", 
                                              "0.5" = "imbalance: 0.5",
                                              "1" = "imbalance: 1"))) + 
  theme_bw() +
  xlab("True treatment effect") 

### effective sample size
result %>% 
  ggplot(aes(factor(diff_val), ess, color = method)) +
  geom_boxplot() +
  theme_bw() +
  xlab("Imbalance") 

### balance after ps adjustment
result %>% 
  ggplot(aes(factor(diff_val), ks_ps, color = method)) +
  geom_boxplot() +
  theme_bw() +
  xlab("Imbalance") 

