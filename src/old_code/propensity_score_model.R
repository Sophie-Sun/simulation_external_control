library(haven)
library(tidyverse)
library(ggplot2)
library(stabs) ## required for using mboost
library(mboost)
library(mgcv)
library(cobalt)



calcWts <- function(ps, trt) ps/(trt*ps + (1 - trt)*(1 - ps))

calPs <- function(data, newdata, form, link = "logit", method, trt_var = "trt",
                  cov_vars = c("age", "sex", "timeDis", "transDep", "AAPNH",
                               "granCS", "hb0", "plats0", "neuts0")){
  set.seed(2023)
  if(method %in% c("glmboost")){
    fit <- glmboost(as.formula(form), data = data, offset = 0,
                    family = Binomial(link = link))
  }else if(method == "gamboost"){
    fit <- gamboost(as.formula(form), data = data, offset = 0,
                    family = Binomial(link = link))
  }else{
    fit <- do.call(method, list(formula = as.formula(form), data = data,
                                family = binomial(link = link)))
  }
  # browser()
  # fit <- do.call(method, list(formula = as.formula(form), data = data, family = link))
  ps <- unlist(predict(fit, newdata = newdata, type = "response"))
  return(ps)
}

pred_5fold <- function(data = adat, params, ids){
  ps_list <- vector("list", length = length(ids))
  for(ii in 1:length(ids)){
    index_test <- ids[[ii]]
    train <- data[-index_test, ]
    test <- data[index_test, ]
    ps <- calPs(data = train, newdata = test,
                form = params$form, method = params$method,
                trt_var = "cohort",
                cov_vars = adat %>% select(-cohort) %>% colnames())
    ps_list[[ii]] <- data.frame(id = index_test, ps = ps)
  }
  ps_all <- (bind_rows(ps_list) %>% arrange(id))[, "ps"]
  treat <- adat$cohort
  weights <- calcWts(ps = ps_all, trt = treat)
  call <- sprintf("%s using %s", params$form, params$method)
  out <- list(treat = treat,
              covs = data %>% select(-cohort),
              distance = ps_all,
              weights = weights,
              estimand = "ATT",
              call = call)
}


dir_data_der <- "/view/sunhud_view/vob/CLNP023N1/CLNP023N12002R/csr_1/analysis_data/"
adat_orig <- read_sas(paste0(dir_data_der, "adsl.sas7bdat")) %>%
  mutate(tran6un = case_when(is.na(tran6un) ~ 0,
                             TRUE ~ tran6un),
         symp = factor(symp),
         mavehis = factor(MAVEhis),
         ### combine aplastic_a 0 and 1 group (no or medical history)
         aplastic_a = factor(aplastic_a),
         cohort = case_when(cohort == "Real world cohort" ~ 0,
                            TRUE ~ 1)) %>%
  select(tran6un, basehgb, basereti, mavehis, aplastic_a, cohort)

# ## missing variables
# naniar::gg_miss_var(adat_orig, show_pct = TRUE)

## remove missing data
adat <- adat_orig %>% filter(!is.na(basereti))

### compare models
set.seed(2023)
ids <- caret::createFolds(y = adat$cohort, k = 5)

### models considered
params_all <- list(list(form = "cohort ~ tran6un + basehgb + basereti + mavehis + aplastic_a",
                        method = "glm"),
                   list(form = "cohort ~ tran6un + basehgb*aplastic_a + basereti + mavehis",
                        method = "glm"),
                   list(form = "cohort ~ tran6un + basehgb + basereti*aplastic_a + mavehis",
                        method = "glm"),
                   ### gam models
                   list(form = "cohort ~ s(tran6un) + s(basehgb) + s(basereti) + mavehis + aplastic_a",
                        method = "gam"),
                   list(form = "cohort ~ s(tran6un) + s(basehgb) + s(basehgb, by = aplastic_a) + s(basereti) + mavehis + aplastic_a",
                        method = "gam"),
                   list(form = "cohort ~ s(tran6un) + s(basehgb) + s(basereti, by = aplastic_a) + s(basereti) + mavehis + aplastic_a",
                        method = "gam"),
                   ### glmboost
                   list(form = "factor(cohort) ~ tran6un + basehgb + basereti + mavehis + aplastic_a",
                        method = "glmboost"),
                   list(form = "factor(cohort) ~ tran6un + basehgb*aplastic_a + basereti + mavehis",
                        method = "glmboost"),
                   list(form = "factor(cohort) ~ tran6un + basehgb + basereti*aplastic_a + mavehis",
                        method = "glmboost"),
                   ### gamboost
                   list(form = "factor(cohort) ~ bbs(tran6un) + bbs(basehgb) + bbs(basereti) + bols(mavehis) + bols(aplastic_a)",
                        method = "gamboost"),
                   list(form = "factor(cohort) ~ bbs(tran6un) + bbs(basehgb, by = aplastic_a, center = T) + bbs(basehgb) + bbs(basereti) + bols(mavehis) + bols(aplastic_a)",
                        method = "gamboost"),
                   list(form = "factor(cohort) ~ bbs(tran6un) + bbs(basehgb) + bbs(basereti, by = aplastic_a, center = T) + bbs(basereti) + bols(mavehis) + bols(aplastic_a)",
                        method = "gamboost")
)


model_list <- lapply(params_all, function(xx){
  pred_5fold(data = adat, params = xx, ids = ids)
})

model_names <- c(paste0("glm_", c("nointer", "aa_hgb", "aa_reti")),
                 paste0("gam_", c("nointer", "aa_hgb", "aa_reti")),
                 paste0("glmboost_", c("nointer", "aa_hgb", "aa_reti")),
                 paste0("gamboost_", c("nointer", "aa_hgb", "aa_reti")))

### print out ESS
ess_all <- lapply(model_list, function(xx) tapply(xx$weights, xx$treat, function(xxx) sum(xxx)^2/sum(xxx^2))) %>%
  bind_rows() %>% as.data.frame %>% mutate(model = model_names)
colnames(ess_all) <- c("control", "treat", "model")
ess_all

### select best models from each category
model_sel <- (ess_all %>% mutate(cat = c(1, rep(2, 2), rep(3, 3), rep(4, 6))) %>%
                arrange(cat, desc(control)) %>% group_by(cat) %>% slice(1))[, "model"] %>% unlist()

index_sel <- which(model_names %in% model_sel)

### propensity score overlap
p_plot <- list()
jj <- 1
for(ii in index_sel){
  p_plot[[jj]] <- cobalt::bal.plot(model_list[[ii]], var.name = "distance",
                                   which = "unadjusted", mirror = TRUE,
                                   type = "histogram", colors = c("white", "black")) +
    ggtitle(model_names[[ii]])
  jj <- jj + 1
}

ggpubr::ggarrange(p_plot[[1]], p_plot[[2]], p_plot[[3]], p_plot[[4]],
                  labels = c("A", "B", "C", "D"),
                  ncol = 2, nrow = 2)

### weight distribution
p_plot <- list()
jj <- 1
for(ii in index_sel){
  dat_weights <- data.frame(weights = model_list[[ii]]$weights[model_list[[ii]]$treat == 0])
  p_plot[[jj]] <- dat_weights %>%
    ggplot(aes(x = weights)) + geom_histogram() +
    ggtitle(model_names[[ii]]) + theme_bw()
  jj <- jj + 1
}

ggpubr::ggarrange(p_plot[[1]], p_plot[[2]], p_plot[[3]], p_plot[[4]],
                  labels = c("A", "B", "C", "D"),
                  ncol = 2, nrow = 2)

## K-S statistics and SMD
weight_list_txt <- paste0("list(",
                          paste0(model_names[index_sel], " = ",
                                 paste0("model_list[[", index_sel,"]]$weights"),
                                 collapse = ", "), ")")
weight_list <- eval(parse(text = weight_list_txt))

### get SMD, change stat <- "ks" to get K-S statistics
stats <- "m"
tmp <- cobalt::bal.tab(cohort ~ tran6un + basehgb + basereti + mavehis + aplastic_a,
                       stats = stats, data = adat,
                       s.d.denom = "pooled",
                       weights = append(list(unadjusted = rep(1, nrow(adat))),
                                        weight_list))
## use code below to get table with stats and sum of divergence
# rbind(tmp$Balance[, -c(1, 2)], sum_divergence = colSums(abs(tmp$Balance[, -c(1, 2)])))
tmp$Observations

## sum of divergence for each covariates
colSums(abs(tmp$Balance[, -c(1, 2)]))

pl <- love.plot(cohort ~ tran6un + basehgb + basereti + mavehis + aplastic_a,
                data = adat,
                weights = weight_list,
                stats = stats,
                s.d.denom = "pooled",
                threshold = c(m = .1, ks = .1),
                var.order = "unadjusted",
                binary = "std",
                colors = c("red","purple3","blue","darkgreen","salmon3"),
                shapes = c("circle","triangle","triangle","square","square"),
                abs = TRUE,
                line = TRUE)
pl


### model based on best methods
best_index <- which(ess_all$control == max(ess_all$control))
params <- params_all[[best_index]]

### print out best model form and method
params
ps <- calPs(data = adat, newdata = adat,
            form = params$form, method = params$method,
            trt_var = "cohort",
            cov_vars = adat %>% select(-cohort) %>% colnames())
treat <- adat$cohort
weights <- calcWts(ps = ps, trt = treat)
call <- sprintf("%s using %s", params$form, params$method)
model_best <- list(treat = treat,
                   covs = adat %>% select(-cohort),
                   distance = ps,
                   weights = weights,
                   estimand = "ATT",
                   call = call)

### propensity score overlap
cobalt::bal.plot(model_best, var.name = "distance",
                 which = "unadjusted", mirror = TRUE,
                 type = "histogram", colors = c("white", "black")) +
  ggtitle("Propensity score")

### weights
data.frame(weights = model_best$weights[model_best$treat == 0]) %>%
  ggplot(aes(x = weights)) + geom_histogram() +
  ggtitle("Weights distribution for real world cohort") + theme_bw()

### love plot and sum of absolute SMD
stats <- "m"    # stats = c("m", "ks")
tmp <- cobalt::bal.tab(cohort ~ tran6un + basehgb + basereti + mavehis + aplastic_a,
                       stats = stats, data = adat,
                       s.d.denom = "pooled",
                       weights = append(list(unadjusted = rep(1, nrow(adat))),
                                        list(ps_model = model_best$weights)))
## use code below to get table with stats and sum of divergence
rbind(tmp$Balance[, -c(1, 2)], sum_divergence = colSums(abs(tmp$Balance[, -c(1, 2)])))
tmp$Observations

## sum of divergence for each covariates
colSums(abs(tmp$Balance[, -c(1, 2)]))

pl <- love.plot(cohort ~ tran6un + basehgb + basereti + mavehis + aplastic_a,
                data = adat,
                weights = model_best$weights,
                stats = stats,
                s.d.denom = "pooled",
                threshold = c(m = .1, ks = .1),
                var.order = "unadjusted",
                binary = "std",
                colors = c("red","purple3"),
                shapes = c("circle","triangle"),
                abs = TRUE,
                line = TRUE)
pl

