 library(DoubleML)
 library(mlr3)
 library(mlr3learners)
 library(mlr3tuning)
 library(mlr3pipelines)
library(mlr3extralearners)
library(data.table)
 library(dplyr)
 library(clintools)
 library(here)
 efPath <- "d:/external_control/simulation_external_control-main/src"
source( file.path(efPath,"generate_X_dist.R"))
source(file.path(efPath,"gen_data.R"))
source(here("auxilFuns.R"))
##specify logger
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")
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

#### classification superlearner
rprt.classif = lrn("classif.rpart", predict_type = "prob")
glmn.classif = lrn("classif.cv_glmnet", predict_type = "prob")
gam.classif =  lrn("classif.gam", predict_type = "prob")
##set resampling folds
 
# Define level 0
level_0_classif=
  gunion(list(
    PipeOpLearnerCV$new(rprt.classif, id = "rpart.classif_cv_l1", param_vals=list(resampling.folds=5)),
    PipeOpLearnerCV$new(glmn.classif, id = "glmnt.classif_cv_l1", param_vals=list(resampling.folds=5) ),
    PipeOpLearnerCV$new(gam.classif, id = "gam.classif_cv_l1" , param_vals=list(resampling.folds=5)) 
  ))

# Create "averager" learner (and set predict type to "prob")
lrn_avg.classif <- LearnerClassifAvg$new( id = "classif.avg")
lrn_avg.classif$predict_type ="prob"

# Combine level 0 and "averager" learner
level_1_classif <- level_0_classif%>>%
  PipeOpFeatureUnion$new(3, id = "class1") %>>%
  lrn_avg.classif

# Show ensemble
level_1_classif$plot(html = FALSE)

# Turn into learner
lrn_classif= GraphLearner$new(level_1_classif)
##define it as the learner to be used for the propensity score (m) for DoubleMLfit
ml_m_c=lrn_classif$clone()
##now repeat for regression 
rprt.regr = lrn("regr.rpart", predict_type = "response")
glmn.regr = lrn("regr.cv_glmnet", predict_type = "response")
gam.regr =  lrn("regr.gam", predict_type = "response")
# Define level 0
level_0_regr=
  gunion(list(
    PipeOpLearnerCV$new(rprt.regr, id = "rpart.regr_cv_l1" , param_vals=list(resampling.folds=5)),
    PipeOpLearnerCV$new(glmn.regr, id = "glmnt.regr_cv_l1", param_vals=list(resampling.folds=5) ),
    PipeOpLearnerCV$new(gam.regr, id = "gam.regr_cv_l1", param_vals=list(resampling.folds=5) ) 
  ))

# Create "averager" learner (and set predict type to "response")
lrn_avg.regr <- LearnerRegrAvg$new( id = "regr.avg")
lrn_avg.regr$predict_type ="response"

# Combine level 0 and "averager" learner
level_1_regr <- level_0_regr%>>%
  PipeOpFeatureUnion$new(3, id = "r1") %>>%
  lrn_avg.regr

# Show ensemble
level_1_regr$plot(html = FALSE)

# Turn into learner
 lrn_regr= GraphLearner$new(level_1_regr)
##define it as the learner to be used for the outcome model (g) for DoubleMLfit
ml_g_r=lrn_regr$clone()
 
dml_irm_obj3 =DoubleMLIRM$new(obj_dml_data,ml_g_r,ml_m_c, n_folds=3, score="ATTE")

set.seed(8215432)
 dml_irm_obj3$fit(store_predictions=TRUE, store_models=TRUE)



