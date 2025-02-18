################################################################
# Title:       nis_sud_142_1_5_qc.R
# Project:       CLNP023N12002R
# Date created:  16 May 2023
# Author:        Sophie Sun
# Version:       1.0
# Date modified:  By: GB
# Modifications:
#
# Description:  validate calculation of estimates contrasts
# Requires:
# Input:
# Output:
#################################################################

rm(list=ls())
user <- Sys.getenv("USER")
base <- paste("/view/", user, "_view/vob", sep="")

anlPath <- file.path(base,"CLNP023N1/CLNP023N12002R/csr_1/analysis_data")
uPath <- file.path(base,"CLNP023N1/CLNP023N12002R/csr_1/util")
aptPath <- file.path(base,"CLNP023C1/CLNP023C12301/csr_1/analysis_data")

library(dplyr)
library(tidyr)
library(haven)
library(mboost, lib.loc = "/home/sunhud/Projects/CLNP023/renv/library/R-4.1/x86_64-pc-linux-gnu")
##########

##########
##get appoint data 1 imputation to avoid NA*0 problem
# adldhmi <- read_sas(file.path(aptPath,"adldhmi.sas7bdat")) %>% rename_all(tolower)
# adretmi <- read_sas(file.path(aptPath,"adretmi.sas7bdat")) %>% rename_all(tolower)
adsl <- read_sas(file.path(anlPath,"adsl.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(rwfasfl == "Y" | trfasfl == "Y" ) %>%
  mutate(mavehis = factor(mavehis),
         aplastic_a = factor(aplastic_a),
         cohort = case_when(cohort == "Real world cohort" ~ 0,
                            TRUE ~ 1)) %>%
  dplyr::select(subjid, tran6un, basehgb, aplastic_a, basereti, mavehis, age, sex, cohort,
                baseldh)

### double ML calculation based on 1 imputation
# n_imp is the imputation number
# var_endpoint is the endpoint value "HGBCHG1"
# kf is the number of folds for cross-fitting
runImpDoubleML <- function(n_imp, var_endpoint = c("HGBCHG1", "hb>12", "rbc", "ldh", "ret"),
                           kf = 4){
  adat <- inner_join(adsl,
                     rbind(resp_rw, resp_trial %>% filter(impnum == n_imp) %>% select(-impnum)),
                     by = "subjid")

  ids <- caret::createFolds(y = adat$cohort, k = kf)
  sis <- vector("list", length = length(ids))
  for(ii in 1:length(ids)){
    index_test <- ids[[ii]]
    train <- adat[-index_test, ]
    test <- adat[index_test, ]
    ## propensity score model
    fit_ps <- glmboost(factor(cohort) ~ tran6un + basehgb + aplastic_a + basereti + mavehis + age + sex,
                       data = train, offset = 0, family = Binomial(link = "logit"))
    ps <- predict(fit_ps, newdata = test, type = "response")
    ## outcome model (build only on RW data)
    if(var_endpoint %in% c("HGBCHG1", "hb>12", "rbc")){
      fit_m0 <- glmboost(factor(y) ~ tran6un + basehgb + aplastic_a + basereti + age + sex,
                         data = train %>% filter(cohort == 0), offset = 0, family = Binomial())
    }else if(var_endpoint == "ldh"){
      fit_m0 <- lm(y ~ lbaseldh + age + sex,
                         data = train %>% filter(cohort == 0))
    }else{
      fit_m0 <- lm(y ~ basereti + aplastic_a + age + sex,
                         data = train %>% filter(cohort == 0))
    }

    m0 <- predict(fit_m0, newdata = test, type = "response")
    ## calcute si_a, si_b based on test data
    p <- mean(test$cohort)
    y <- test$y
    d <- test$cohort
    sis[[ii]] <- data.frame(si_a = -d/p,
                            si_b = d*(y - m0)/p - (ps/(1 - ps))*((1 - d)*(y - m0)/p),
                            test_fold = ii)
  }
  ## get theta and var from each imputation
  result_si <- sis %>% bind_rows()
  theta <- -mean(result_si$si_b)/mean(result_si$si_a)
  si <- result_si$si_a*theta + result_si$si_b
  j0 <- mean(result_si$si_a)
  var <- mean(si^2)*(1/j0^2)*(1/length(si))
  # browser()
  return(c(theta = theta, var = var))
}

## data include two column, first column is theta estimation, second column is variance from each imputation
combyrubin <- function(data){
  m <- nrow(data)
  est <- mean(data[, 1])
  mV <- mean(data[, 2])
  B <- var(data[, 1])
  var <- mV + (1 + 1/m)*B
  return(data.frame(est = est, var = var))
}


## endpoint "HGBCHG1" (primary endpoint)
var_endpoint <- "HGBCHG1"
resp_rw <- read_sas(file.path(anlPath,"adresp.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(parcat1n == 1 & paramcd == var_endpoint) %>%
  dplyr::select(subjid, y = aval)
resp_trial <- read_sas(file.path(aptPath,"adrespmi.sas7bdat")) %>% rename_all(tolower) %>%
  filter(fasfl == 'Y' & paramcd == var_endpoint) %>%
  dplyr::select(subjid, y = aval, impnum)

set.seed(137659)
result <- vector("list", 100)
for(n_imp in 1:100){
  result[[n_imp]] <- runImpDoubleML(n_imp = n_imp, var_endpoint = "HGBCHG1", kf = 4)
}
combyrubin(result %>% bind_rows() %>% as.data.frame()) %>%
  mutate(lb95 = est + qnorm(0.025)*sqrt(var),
         ub95 = est + qnorm(0.975)*sqrt(var))

#######################################
## endpoint endpoint Hb >= 12 g/dL
resp_rw <- read_sas(file.path(anlPath,"adresp.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(parcat1n == 1 & paramcd == "HGBLEV1") %>%
  dplyr::select(subjid, y = aval)
resp_trial <- read_sas(file.path(aptPath,"adrespmi.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(fasfl == 'Y' & paramcd == 'HGBABS1' ) %>%
  dplyr::select(subjid, y = aval, impnum)

set.seed(137659)
result <- vector("list", 100)
for(n_imp in 1:100){
  result[[n_imp]] <- runImpDoubleML(n_imp = n_imp, var_endpoint = "hb>12", kf = 4)
}
combyrubin(result %>% bind_rows() %>% as.data.frame()) %>%
  mutate(lb95 = est + qnorm(0.025)*sqrt(var),
         ub95 = est + qnorm(0.975)*sqrt(var))

#############################################3
# Absence of administration of RBC transfusions (\U0023)
resp_rw <- read_sas(file.path(anlPath,"adresp.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(parcat1n == 4 & paramcd == "TRANSIND") %>%
  dplyr::select(subjid, y = aval)
resp_trial <- read_sas(file.path(aptPath,"adrespmi.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(fasfl == 'Y' & paramcd == 'TRANAVD1' ) %>%
  dplyr::select(subjid, y = aval, impnum)

set.seed(137659)
result <- vector("list", 100)
for(n_imp in 1:100){
  result[[n_imp]] <- runImpDoubleML(n_imp = n_imp, var_endpoint = "rbc", kf = 4)
}
combyrubin(result %>% bind_rows() %>% as.data.frame()) %>%
  mutate(lb95 = est + qnorm(0.025)*sqrt(var),
         ub95 = est + qnorm(0.975)*sqrt(var))

##########################################################################
## Percent change from baseline in LDH levels (U/L)(#)
resp_rw <- read_sas(file.path(anlPath,"adresp.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(parcat1n == 4 & paramcd == "CHGLDH") %>%
  dplyr::select(subjid, y = aval)
resp_trial <- read_sas(file.path(aptPath,"adldhmi.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(fasfl == 'Y' & paramcd == 'LGSLDHS1' & avisitn %in% c(108,109,111,112)) %>%
  group_by(impnum, subjid) %>% summarise(y = mean(chg), .groups = "drop")

adsl$lbaseldh <- log(adsl$baseldh)

set.seed(137659)
result <- vector("list", 100)
for(n_imp in 1:100){
  result[[n_imp]] <- runImpDoubleML(n_imp = n_imp, var_endpoint = "ldh", kf = 4)
}
combyrubin(result %>% bind_rows() %>% as.data.frame()) %>%
  mutate(lb95 = est + qnorm(0.025)*sqrt(var),
         ub95 = est + qnorm(0.975)*sqrt(var)) %>%
  mutate(est = exp(est), lb95 = exp(lb95), ub95 = exp(ub95))

###############################################################################
resp_rw <- read_sas(file.path(anlPath,"adresp.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(parcat1n == 5 & paramcd == "CHGRETI") %>%
  dplyr::select(subjid, y = aval)
resp_trial <- read_sas(file.path(aptPath,"adretmi.sas7bdat")) %>% rename_all(tolower) %>%
  dplyr::filter(fasfl == 'Y' & paramcd == 'RETISI1' & avisitn %in% c(108,109,111,112)) %>%
  group_by(impnum, subjid) %>% summarise(y = mean(aval - base), .groups = "drop")

set.seed(137659)
result <- vector("list", 100)
for(n_imp in 1:100){
  result[[n_imp]] <- runImpDoubleML(n_imp = n_imp, var_endpoint = "ret", kf = 4)
}
combyrubin(result %>% bind_rows() %>% as.data.frame()) %>%
  mutate(lb95 = est + qnorm(0.025)*sqrt(var),
         ub95 = est + qnorm(0.975)*sqrt(var))
