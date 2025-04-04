library(DoubleML, lib.loc = here::here("rlib"))
library(mlr3, lib.loc = here::here("rlib"))
library(mlr3learners, lib.loc = here::here("rlib"))
library(mlr3tuning, lib.loc = here::here("rlib"))
library(mlr3pipelines, lib.loc = here::here("rlib"))
library(mlr3extralearners, lib.loc = here::here("rlib"))
library(dplyr)

# surpress messages from mlr3 package during fitting
lgr::get_logger("mlr3")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/gen_data.R"))

##eval ps case 1 (outcome sparse)
### generate from pre-specified distribution
## this is a case with small overlap of propensity score < 50% for trt = 1, 
## since X2, X3, X4, X5 are highly correlated --first case outcome model includes diff-vars
##set a global for number of xvariables
nxd <- 30
set.seed(13728)
adat1 <- gen_data(n = 150, n0 = 100,
                  diff_var = c("X2", "X3", "X4"), diff_val = c(1, 1, 1),
                  y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9",
                  p = nxd,
                  rho = 0.8)
cvx1 <- c("X1Y","X2","X3","X4","X9")

cvn <- function(dx){  dx %>%  select(starts_with("X")) %>% colnames()}
covars_base <- cvn(adat1)
form <- as.formula(paste("Y ~ ",paste(covars_base, collapse="+")))
rdat <- model.matrix(lm(form, data=adat1))
rdat <- cbind(data.frame(Y=adat1$Y, trt=adat1$trt),as.data.frame(rdat[,-1]))
new_covars <- cvn(rdat)
obj_dml_data =double_ml_data_from_data_frame(rdat,y_col="Y",
                                             d_cols="trt", x_cols=new_covars)
##second using cv to choose the lambda
learner_lasso2 = lrn("regr.cv_glmnet")
ml_g_lasso2=learner_lasso2$clone()
learner_classo2=lrn("classif.cv_glmnet", predict_type = "prob")
ml_m_classo2=learner_classo2$clone()
dml_irm_obj2=DoubleMLIRM$new(obj_dml_data,ml_g_lasso2,ml_m_classo2, n_folds=3, score="ATTE")

dml_irm_obj2r=DoubleMLIRM$new(obj_dml_data,ml_g_lasso2,ml_m_classo2, n_folds=3, n_rep=10,score="ATTE")

set.seed(8215432)
dml_irm_obj2$fit()
dml_irm_obj2
set.seed(8215432)
dml_irm_obj2r$fit()
dml_irm_obj2r

set.seed(8215432)
ml_g_task <- as_task_regr(rdat, target = "Y")
ml_m_task <- as_task_classif(rdat[, -1], target = "trt")
# three-fold CV
nfold <- 3
cv3 = rsmp("cv", folds = nfold)
## get propensity score estimation
ml_m <- resample(ml_m_task, learner_classo2, cv3)
ps_pred_unsort <- ml_m$prediction()
ps_pred <- ps_pred_unsort$response[order(ps_pred_unsort$row_ids)]

### predict outcome model under treatment and control
set.seed(8215432)
cv3$instantiate(ml_m_task)
outcome_pred <- vector("list", nfold)
ps_pred <- vector("list", nfold)
for(ii in 1:nfold){
  learner_lasso2$train(ml_g_task, row_ids = cv3$train_set(ii))
  learner_classo2$train(ml_m_task, row_ids = cv3$train_set(ii))
  ## ids for predictions
  row_ids <- cv3$test_set(ii)
  outcome_pred0 <- learner_lasso2$predict_newdata(rdat[row_ids, ] %>% 
                                                  mutate(trt = 0))$response
  outcome_pred1 <- learner_lasso2$predict_newdata(rdat[row_ids, ] %>% 
                                                  mutate(trt = 1))$response
  outcome_pred[[ii]] <- data.frame(row_ids = row_ids,
                                   pred0 = outcome_pred0,
                                   pred1 = outcome_pred1)
  ps_pred[[ii]] <- data.frame(row_ids = row_ids,
                              ps = learner_classo2$predict(ml_m_task, 
                                                           row_ids = row_ids)$prob[,"1"])
}
pred_outcome <- outcome_pred %>% bind_rows() %>% arrange(row_ids)
colnames(pred_outcome) <- c("row_ids", "Q0W", "Q1W")

pred_ps <- ps_pred %>% bind_rows() %>% arrange(row_ids)

tmle_out4 <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       cvQinit = FALSE,
       Q = tmle_out3$Qinit$Q, 
       Qform = "Y~A+X1N + X2 +X3 +X9", gform="A ~ X2 +X3 +X9",
       g1W = tmle_out3$g$g1W)


tmle_out4 <- 
  tmle(Y = rdat[, 1], A = rdat[, 2], W = rdat[, -c(1:2)], 
       family = "gaussian", fluctuation = "logistic",
       cvQinit = FALSE,
       Q = pred_outcome[, -1], 
       g1W = pred_ps[, 2])



