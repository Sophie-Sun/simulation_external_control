### plot the result
library(dplyr)
library(ggplot2)

here::i_am("src/plot_X2.R")

# 
# result_aipw <- lapply(readRDS(here::here("data/result_20260209_X2.rds")),
#                       function(xx){
#                         if(class(xx) == "data.frame"){xx
#                         }else{
#                           NULL
#                         }
#                       }) %>% bind_rows()

result <- lapply(readRDS(here::here("data/result_20260209_logX2.rds")),
                      function(xx){
                        if(class(xx) == "data.frame"){xx
                        }else{
                          NULL
                        }
                      }) %>% bind_rows()

methods_lev <- c("dml-superlearner", "dml-glmnet",
             "tmle-superlearner", "tmle-glmnet",
             "tmle-superlearner-prescreen", "tmle-glmnet-prescreen",
             "oracle",
             "G-superlearner", "G-glmnet",
             "psw-glmnet", "psw-superlearner")
result <- result %>% dplyr::select(-tval) %>%
  filter(method %in% methods_lev &
           diff_val %in% c(0, 1, 2)) %>%
  mutate(method = factor(method, levels = methods_lev))
table(result$diff_val)
table(result$trt_eff)
table(result$method)

### number of failed estimation
result %>% group_by(method, diff_val, trt_eff) %>%
  summarise(
    n_est = sum(!is.na(est)),
    .groups = "drop"
  ) %>% filter(n_est < 100)


## extract true treatment effect
result <- result %>% 
  mutate(bias = est - trt_eff) 

### bias of treatment effect

p_bias <- result %>% ggplot(aes(factor(trt_eff), bias, color = method)) +
  geom_boxplot() +
  facet_wrap(~ diff_val, scales = "free",
             labeller = labeller(diff_val = c("0" = "imbalance: 0", 
                                              "1" = "imbalance: 1",
                                              "2" = "imbalance: 2"))) + 
  theme_bw() + 
  #ggtitle(paste0("prog=", result$prog[1])) +
  # geom_hline(yintercept = c(0, 2, 10), linetype = "dashed", alpha = 0.5) + 
  xlab("True treatment effect") 
#+ ylim(c(-2.5, 2.5))
ggsave(filename = "reports/p1_bias.pdf", p_bias, width = 8, height = 4)


summary_bias <- result %>% 
  filter(!method %in% c("tmle-superlearner", "tmle-glmnet", "tmle-glmnet-prescreen")) %>%
  group_by(method, diff_val, trt_eff) %>%
  summarise(
    mean = mean(bias, na.rm = TRUE),
    sd   = sd(bias, na.rm = TRUE),
    .groups = "drop"
  )

pd <- position_dodge(width = 0.6)
ggplot(summary_bias, aes(x = factor(trt_eff), y = mean, color = method)) +
  geom_point(size = 3, position = pd) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                width = 0.15, linewidth = 0.8, position = pd) +
  facet_wrap(~ diff_val, scales = "free",
             labeller = labeller(diff_val = c("0" = "imbalance: 0", 
                                              "1" = "imbalance: 1",
                                              "2" = "imbalance: 2"))) + 
  labs(x = "True treatment effect", y = "Mean ± SD") +
  theme_bw() + theme(legend.position = "bottom") 

### coverage of truth, 95% CI include truth
result %>% 
  filter(!method %in% c("tmle-superlearner", "tmle-glmnet", "tmle-glmnet-prescreen", "oracle")) %>%
  mutate(lower = est - 1.96*se,
                  upper = est + 1.96*se,
                  coverage = (trt_eff >= lower) & (trt_eff <= upper)) %>% 
  group_by(method, diff_val, trt_eff) %>%
  summarise(
    pro_covergae = mean(coverage, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  ggplot(aes(x = trt_eff, y = pro_covergae, color = method)) +
  geom_line() + geom_point() +
  facet_wrap(~ diff_val, scales = "free",
             labeller = labeller(diff_val = c("0" = "imbalance: 0", 
                                              "1" = "imbalance: 1",
                                              "2" = "imbalance: 2"))) + 
  labs(x = "True treatment effect", y = "Coverage") +
  theme_bw() + theme(legend.position = "bottom") 



### compare se of each model
p_se <- result %>% ggplot(aes(factor(trt_eff), se, color = method)) +
  geom_boxplot() +
  facet_wrap(~ diff_val, scales = "free",
             labeller = labeller(diff_val = c("0" = "imbalance: 0", 
                                              "1" = "imbalance: 1",
                                              "2" = "imbalance: 2"))) + 
  theme_bw() + #ggtitle(paste0("prog=", result$prog[1])) +
  # geom_hline(yintercept = c(0, 2, 10), linetype = "dashed", alpha = 0.5) + 
  xlab("True treatment effect") +ylab("Standard error of the estimation")
#+ ylim(c(0, 0.1))
ggsave(filename = "reports/p1_se.pdf", p_se, width = 8, height = 4)


# ### bias mean and sd
# result %>% 
#   group_by(method, trt_eff, diff_val) %>%
#   mutate(bias_m = mean(bias, na.rm = T),
#          bias_se = sd(bias, na.rm = T)/sqrt(sum(!is.na(bias)))) %>%
#   ggplot(aes(trt_eff, bias_m, color = method)) +
#   geom_line() + geom_point() +
#   geom_errorbar(aes(ymin = bias_m - bias_se,
#                     ymax = bias_m + bias_se), width = 0.2) +
#   facet_wrap(~ diff_val, 
#              labeller = labeller(diff_val = c("0" = "imbalance: 0", 
#                                               "0.5" = "imbalance: 0.5",
#                                               "1" = "imbalance: 1"))) + 
#   theme_bw() +
#   xlab("True treatment effect") 

# ### effective sample size
# result %>% 
#   ggplot(aes(factor(diff_val), ess, color = method)) +
#   geom_boxplot() +
#   theme_bw() +
#   xlab("Imbalance") 
# 
# ### balance after ps adjustment: smd_m, smd_max, smd_ps, ks_m, ks_max, ks_ps
# result %>% 
#   ggplot(aes(factor(diff_val), ks_ps, color = method)) +
#   geom_boxplot() +
#   theme_bw() +
#   xlab("Imbalance") 
# 
