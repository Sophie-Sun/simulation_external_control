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

result_others <- lapply(readRDS(here::here("data/result_20260214_logX2.rds")),
                      function(xx){
                        if(class(xx) == "data.frame"){xx
                        }else{
                          NULL
                        }
                      }) %>% bind_rows()
result_dml <- lapply(readRDS(here::here("data/result_20260223_logX2_dmlnfolds3.rds")),
                     function(xx){
                       if(class(xx) == "data.frame"){xx
                       }else{
                         NULL
                       }
                     }) %>% bind_rows()

result <- result_others %>% filter(method != "dml-superlearner") %>%
  rbind(result_dml)

methods_lev <- c("dml-superlearner", "tmle-superlearner-prescreen", "aipw-superlearner",
             "G-superlearner",  "psw-superlearner", "oracle")
methods_lab <- c("DML", "TMLE", "AIPW", "G-estimation", "PSW", "ORACLE")
### color theme
methods_col <- c("#0a39f7",  "#459452","#37c261","#9937c2" ,
                 "#d44126", "#665950")

result <- result %>% dplyr::select(-tval) %>%
  filter(method %in% methods_lev &
           diff_val %in% c(0, 1, 2)) %>%
  mutate(method = factor(method, levels = methods_lev, label = methods_lab))
table(result$diff_val)
table(result$trt_eff)
table(result$method)

### number of failed estimation
result %>% group_by(method, diff_val, trt_eff) %>%
  summarise(
    n_est = sum(!is.na(est)),
    .groups = "drop"
  ) %>% filter(n_est < 500)


## extract true treatment effect
result <- result %>% 
  mutate(bias = est - trt_eff) 

### bias of treatment effect

# p_bias <- result %>% ggplot(aes(factor(trt_eff), bias, color = method)) +
#   geom_boxplot() +
#   facet_wrap(~ diff_val, scales = "free",
#              labeller = labeller(diff_val = c("0" = "imbalance: 0", 
#                                               "1" = "imbalance: 1",
#                                               "2" = "imbalance: 2"))) + 
#   theme_bw() + 
#   theme(strip.text = element_text(size = rel(1.2) ), legend.position = "bottom") +
#   #ggtitle(paste0("prog=", result$prog[1])) +
#   # geom_hline(yintercept = c(0, 2, 10), linetype = "dashed", alpha = 0.5) + 
#   xlab("True treatment effect") +
#   guides(colour=guide_legend(override.aes=list(linewidth=1)))
# # ggsave(filename = "reports/p1_bias.pdf", p_bias, width = 8, height = 4)

summary_bias <- result %>% 
  filter(!method %in% c("tmle-superlearner", "tmle-glmnet", "tmle-glmnet-prescreen")) %>%
  group_by(method, diff_val, trt_eff) %>%
  summarise(
    median = median(bias, na.rm = TRUE),
    Q1 = quantile(bias, 0.25, na.rm = T),
    Q3 = quantile(bias, 0.75, na.rm = T),
    .groups = "drop"
  )

pd <- position_dodge(width = 0.6)
p_bias <- ggplot(summary_bias, aes(x = factor(trt_eff), y = median, color = method)) +
  geom_point(size = 3, position = pd) +
  geom_errorbar(aes(ymin = Q1, ymax = Q3),
                width = 0.15, linewidth = 0.8, position = pd) +
  scale_color_manual(name="Method", values = methods_col) +
  facet_wrap(~ diff_val, scales = "free",
             labeller = labeller(diff_val = c("0" = "imbalance: 0", 
                                              "1" = "imbalance: 1",
                                              "2" = "imbalance: 2"))) + 
  labs(x = "True treatment effect", y = "Median(IQR)") +
  theme_bw() + 
  theme(strip.text = element_text(size = rel(1.2)), legend.position = "bottom") +
  guides(colour=guide_legend(override.aes=list(linewidth=1)))
ggsave(filename = "reports/p2_bias.pdf", p_bias, width = 8, height = 4)

### coverage of truth, 95% CI include truth
p_cov <- result %>% 
  filter(!method %in% c("ORACLE", "oracle")) %>%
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
  scale_color_manual(name="Method", values = methods_col) +
  labs(x = "True treatment effect", y = "Coverage") +
  theme_bw() + theme(legend.position = "bottom") 
ggsave(filename = "reports/p2_cov.pdf", p_cov, width = 8, height = 4)


# ### compare se of each model
# p_se <- result %>% ggplot(aes(factor(trt_eff), se, color = method)) +
#   geom_boxplot() +
#   facet_wrap(~ diff_val, scales = "free",
#              labeller = labeller(diff_val = c("0" = "imbalance: 0", 
#                                               "1" = "imbalance: 1",
#                                               "2" = "imbalance: 2"))) + 
#   theme_bw() + #ggtitle(paste0("prog=", result$prog[1])) +
#   # geom_hline(yintercept = c(0, 2, 10), linetype = "dashed", alpha = 0.5) + 
#   xlab("True treatment effect") +ylab("Standard error of the estimation")
# #+ ylim(c(0, 0.1))
# ggsave(filename = "reports/p1_se.pdf", p_se, width = 8, height = 4)
# 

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
