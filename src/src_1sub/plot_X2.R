### plot the result
library(dplyr)
library(ggplot2)

here::i_am("src/plot_X2.R")

result <- lapply(readRDS(here::here("data/result_20260214_X2.rds")),
                      function(xx){
                        if(class(xx) == "data.frame"){xx
                        }else{
                          NULL
                        }
                      }) %>% bind_rows()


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
p_bias <- result %>% ggplot(aes(factor(trt_eff), bias)) +
  #  geom_boxplot(aes(fill=method, outlier.fill=method)) +
  geom_violin(aes(fill = method), 
              draw_quantiles = c(0.25, 0.5, 0.75),
              alpha = 0.6,
              linewidth = 0.2, 
              color = "black") +
  coord_cartesian(ylim = c(-2.5, 2.5)) +
  facet_wrap(~diff_val,
    labeller = labeller(diff_val = c(
      "0" = "imbalance: none", 
      "1" = "imbalance: moderate",
      "2" = "imbalance: high"
    ))
  ) +
  scale_fill_manual(name = "Method", values = methods_col) +
  theme_bw() +
  theme(strip.text = element_text(size = rel(1.2)), legend.position = "bottom") +
  xlab("True treatment effect") +
  ylab("Bias") +
  guides(colour = guide_legend(override.aes = list(linewidth = 1)))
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
  geom_hline(yintercept = 0.95, linetype = "dashed", color = "black") +
  facet_wrap(~ diff_val,
             labeller = labeller(diff_val = c("0" = "imbalance: none", 
                                              "1" = "imbalance: moderate",
                                              "2" = "imbalance: high"))) + 
  scale_color_manual(name="Method", values = methods_col) +
  labs(x = "True treatment effect", y = "Coverage") +
  theme_bw() + theme(legend.position = "bottom") 
ggsave(filename = "reports/p1_cov.pdf", p_cov, width = 8, height = 4)

