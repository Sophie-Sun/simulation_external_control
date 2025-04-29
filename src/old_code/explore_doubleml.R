library(DoubleML, lib.loc = here::here("rlib"))
library(mlr3, lib.loc = here::here("rlib"))
library(mlr3learners, lib.loc = here::here("rlib"))
library(mlr3tuning, lib.loc = here::here("rlib"))
library(mlr3pipelines, lib.loc = here::here("rlib"))
library(mlr3extralearners, lib.loc = here::here("rlib"))
library(dplyr)
library(clintools)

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
###first with fixed lambdas no replications
learner_lasso1 = lrn("regr.glmnet", s=0.39, standardize=FALSE)

ml_g_lasso1=learner_lasso1$clone()

learner_classo1=lrn("classif.glmnet", s=6.4, standardize=FALSE)
ml_m_classo1=learner_classo1$clone()

dml_irm_obj1=DoubleMLIRM$new(obj_dml_data,ml_g_lasso1,ml_m_classo1, n_folds=3, score="ATTE")

dml_irm_obj1r=DoubleMLIRM$new(obj_dml_data,ml_g_lasso1,ml_m_classo1, n_folds=3, n_rep=10,score="ATTE")

set.seed(8215432)
dml_irm_obj1$fit()
set.seed(8215432)
dml_irm_obj1r$fit()

##second using cv to choose the lambda
learner_lasso2 = lrn("regr.cv_glmnet",  standardize=FALSE)
ml_g_lasso2=learner_lasso2$clone()
learner_classo2=lrn("classif.cv_glmnet", standardize=FALSE)
ml_m_classo2=learner_classo2$clone()
dml_irm_obj2=DoubleMLIRM$new(obj_dml_data,ml_g_lasso2,ml_m_classo2, n_folds=3, score="ATTE")

dml_irm_obj2r=DoubleMLIRM$new(obj_dml_data,ml_g_lasso2,ml_m_classo2, n_folds=3, n_rep=10,score="ATTE")

set.seed(8215432)
dml_irm_obj2$fit()
set.seed(8215432)
dml_irm_obj2r$fit()


##create ensemble learners with 5 learners
graph_ensemble_regr = gunion(list(
  po("learner", lrn("regr.glm")),
  po("learner", lrn("regr.cv_glmnet", s = "lambda.min")),
  po("learner", lrn("regr.gam")),
  po("learner", lrn("regr.xgboost")),
  po("learner", lrn("regr.randomForest"))
)) %>>%
  po("regravg", 5)

# Class of ' graph_ensemble_regr'
class(graph_ensemble_regr)
graph_ensemble_regr$plot()

# For classification (nuisance part ml_m  )
graph_ensemble_classif = gunion(list(
  po("learner", lrn("classif.log_reg")),
  po("learner", lrn("classif.cv_glmnet", s = "lambda.min")),
  po("learner", lrn("classif.gam")),
  po("learner", lrn("classif.xgboost")),
  po("learner", lrn("classif.randomForest"))
)) %>>%
  po("classifavg", 5)

# Class of 'graph_ensemble_classif'
class(graph_ensemble_classif)
graph_ensemble_classif$plot()
##create new instance graph learner
ensemble_pipe_regr = as_learner(graph_ensemble_regr)
ensemble_pipe_classif = as_learner(graph_ensemble_classif)

# Initiate new DoubleML object and estimate with graph learner
set.seed(8215432)

obj_dml_irm_pipe_ensemble=DoubleMLIRM$new(obj_dml_data,
                                          ml_g=ensemble_pipe_regr,
                                          ml_m= ensemble_pipe_classif, 
                                          n_folds=3, score="ATTE")

obj_dml_irm_pipe_ensemble$fit(store_predictions=TRUE, store_models=TRUE)
### prediction for propensity score
obj_dml_irm_pipe_ensemble$predictions$ml_m[, , 1]

print(obj_dml_irm_pipe_ensemble)
set.seed(8215432)

obj_dml_irm_pipe_ensembler=DoubleMLIRM$new(obj_dml_data,
                                           ml_g=ensemble_pipe_regr,
                                           ml_m= ensemble_pipe_classif, 
                                           n_folds=3, n_rep=10, score="ATTE")

obj_dml_irm_pipe_ensembler$fit()

print(obj_dml_irm_pipe_ensembler)
###get rid
graph_ensemble_regr = gunion(list(
  
  po("learner", lrn("regr.cv_glmnet", s = "lambda.min")),
  po("learner", lrn("regr.gam")),
  
  po("learner", lrn("regr.lm"))
)) %>>%
  po("regravg", 3)

# Class of ' graph_ensemble_regr'
class(graph_ensemble_regr)
graph_ensemble_regr$plot()

# For classification (nuisance part ml_m  )
graph_ensemble_classif = gunion(list(
  
  po("learner", lrn("classif.cv_glmnet", s = "lambda.min")),
  po("learner", lrn("classif.gam")),
  po("learner", lrn("classif.xgboost"))
)) %>>%
  po("classifavg", 3)

class(graph_ensemble_regr)
graph_ensemble_regr$plot()
##create new instance graph learner
ensemble_pipe_regr = as_learner(graph_ensemble_regr)
ensemble_pipe_classif = as_learner(graph_ensemble_classif)

class(graph_ensemble_classif)
graph_ensemble_classif$plot()

class(graph_ensemble_regr)
graph_ensemble_regr$plot()

set.seed(8215432)

obj_dml_irm_pipe_ensemble=DoubleMLIRM$new(obj_dml_data,
                                          ml_g=ensemble_pipe_regr,
                                          ml_m= ensemble_pipe_classif , n_folds=3, score="ATTE")

obj_dml_irm_pipe_ensemble$fit()

print(obj_dml_irm_pipe_ensemble)

obj_dml_irm_pipe_ensembler=DoubleMLIRM$new(obj_dml_data,
                                           ml_g=ensemble_pipe_regr,
                                           ml_m= ensemble_pipe_classif , n_folds=3, n_rep=10,score="ATTE")

obj_dml_irm_pipe_ensembler$fit()

print(obj_dml_irm_pipe_ensembler)

##rerun with new learners
graph_ensemble_regr = gunion(list(
  
  po("learner", lrn("regr.cv_glmnet", s = "lambda.min")),
  po("learner", lrn("regr.gam")),
  
  po("learner", lrn("regr.glmboost" ))
)) %>>%
  po("regravg", 3)

# Class of ' graph_ensemble_regr'
class(graph_ensemble_regr)
graph_ensemble_regr$plot()

# For classification (nuisance part ml_m  )
graph_ensemble_classif = gunion(list(
  po("learner", lrn("classif.cv_glmnet", s = "lambda.min")),
  po("learner", lrn("classif.gam")),
  po("learner", lrn("classif.glmboost"))
)) %>>%
  po("classifavg", 3)

class(graph_ensemble_regr)
graph_ensemble_regr$plot()
##create new instance graph learner
ensemble_pipe_regr = as_learner(graph_ensemble_regr)
ensemble_pipe_classif = as_learner(graph_ensemble_classif)

class(graph_ensemble_classif)
graph_ensemble_classif$plot()

class(graph_ensemble_regr)
graph_ensemble_regr$plot()

set.seed(8215432)

obj_dml_irm_pipe_ensemble=DoubleMLIRM$new(obj_dml_data,
                                          ml_g=ensemble_pipe_regr,
                                          ml_m= ensemble_pipe_classif , n_folds=3, score="ATTE")

obj_dml_irm_pipe_ensemble$fit()

print(obj_dml_irm_pipe_ensemble)

obj_dml_irm_pipe_ensembler=DoubleMLIRM$new(obj_dml_data,
                                           ml_g=ensemble_pipe_regr,
                                           ml_m= ensemble_pipe_classif , n_folds=3, n_rep=10,score="ATTE")

obj_dml_irm_pipe_ensembler$fit()

print(obj_dml_irm_pipe_ensembler)
