#################################################################
#### SCRIPT       - 1. Validation of propensity score model.R ###
#### PROGRAM      - LNPCLNP023N1/Iptacopan                    ###
#### TRIAL        - APPEX/CLNP023N12002R                      ###
#### OBJECTIVE    - Validation of propensity score model      ###
#### DEVELOPER    - Braja Gopal Sahoo                         ###
#### DATE         - 28th Feb'2023                             ###
#################################################################


#################################################################
####            Load data and libraries                    ######
#################################################################
library(haven)
library(dplyr)
library(caret)
library(mgcv)

# install.packages("mboost",lib="./Rlib_local",repos = "https://cran.r-project.org")
# install.packages("stabs",lib="./Rlib_local",repos = "https://cran.r-project.org")

library(stabs, lib.loc = "/home/sahoobr2/2023/4. LNP APEX validation/Rlib_local")
library(mboost, lib.loc = "/home/sahoobr2/2023/4. LNP APEX validation/Rlib_local")


# analysis_dt <- read.csv("/view/sahoobr2_view/vob/CLNP023N1/CLNP023N12002R/csr_1/analysis_data/qc_adsl.csv")

### Modified as per document update on 24th Feb'23
analysis_dt <- read_sas("/view/sahoobr2_view/vob/CLNP023N1/CLNP023N12002R/csr_1/analysis_data/adsl.sas7bdat")

#################################################################
#### Confounding variables and missing value check         ######
#################################################################

## tran6un - No missing observation
## basehgb - One subject with missing value from real world cohort, removed
## basereti - Five subjects with values, including one patient with "basehgb", 
##            removed additional 4 subjects from real world cohort
## MAVEhis - No missing observation
## aplastic_a - No missing observation

filtered_analysis_dt <- analysis_dt%>%
 dplyr::filter(!is.na(basehgb))%>%
 dplyr::filter(!is.na(basereti))

## Final 127 data points with 127 unique patients

#################################################################
####      Subset analysis data wrt confounding variables   ######      
####            and transform for analysis purpose         ######
#################################################################

final_analysis_dt<- filtered_analysis_dt%>%
 dplyr::select(usubjid,tran6un,basehgb,basereti,MAVEhis,aplastic_a,cohort)%>%
 dplyr::mutate(cohortN=case_when(
  # cohort == "Clinical trial" ~1,
  cohort == "Trial cohort" ~1, ### Modified as per document update on 24th Feb'23
  TRUE ~0
 ))%>%
 dplyr::rename("mavehis"="MAVEhis")%>% ### Modified as per document update on 24th Feb'23
 dplyr::mutate(cohortN=as.numeric(cohortN))

final_analysis_dt$aplastic_a <- as.factor(final_analysis_dt$aplastic_a)

#################################################################
####      Define some functions                            ######      
#################################################################

### Effective Sample Size (ESS) calculation function
ess_calc<- function(wt){
 ess = (sum(wt)*sum(wt))/sum(wt*wt)
 
 return(ess)
 
}

### Test the function
### Create a random weight(wt) vector
# wt<- seq(0.1,0.8,by=0.05)
# ess = ess_calc(wt)
# 
# ess<=length(wt)

### Model building function

build_model <- function(data,cv_id,formula,model_type="glm"){
 model_type_list <- c("glm","gam","glmboost","gamboost")
 if(!model_type%in%model_type_list){
  stop("Select appropriate model type")
 }
 
 final_pred_data <- data.frame()
 
 for(i in 1:length(cv_id)){
  train_data<- data[-cv_id[[i]],]
  test_data<- data[cv_id[[i]],]
  
  if(model_type=="glm"){
   model_obj <- stats::glm(formula = as.formula(formula),
                           data= train_data,
                           family = "binomial"
   )
  }else if(model_type=="gam"){
   model_obj = mgcv::gam(formula = as.formula(formula),
                         data= train_data,
                         family = "binomial"
   )
   
  }else if(model_type == "glmboost"){
   y<- trimws(strsplit(formula,"~")[[1]][1])
   train_data<- train_data%>%mutate(!!sym(y):= as.factor(.data[[y]]))
   
   model_obj <- mboost::glmboost(as.formula(formula), 
                                 data = as.list(train_data),
                                 offset = 0, 
                                 family = Binomial(link = "logit")
   )
  }else if(model_type == "gamboost"){
   y<- trimws(strsplit(formula,"~")[[1]][1])
   train_data<- train_data%>%mutate(!!sym(y):= as.factor(.data[[y]]))
   
   model_obj <- mboost::gamboost(as.formula(formula), 
                                 data = as.list(train_data),
                                 offset = 0, 
                                 family = Binomial(link = "logit")
   )
  }
  
  test_pred <- predict(model_obj,test_data, type = "response")
  
  test_data$PS<- test_pred
  final_pred_data<- dplyr::bind_rows(final_pred_data,test_data)
 }
 
 
 final_pred_data$wt<- ifelse(final_pred_data$cohortN==1,1,(final_pred_data$PS/(1-final_pred_data$PS)))
 
 ESS_table = tibble::tibble("Model" = paste0(model_type," -",strsplit(formula,"~")[[1]][2]),
                            "ESS"= ess_calc(final_pred_data$wt))
 
 return(list(Pred_data = final_pred_data, ESS = ESS_table ))
}



#################################################################
####    Develop model with different scenarios             ######      
#################################################################

### Split data into 5 fold ####
set.seed(2023)
ids <- caret::createFolds(y = final_analysis_dt$cohortN, k = 5)

#### Scenario 1: GLM Model without interaction  #####
glm_wo_interacttion <- build_model(data = final_analysis_dt,
                                   cv_id = ids,
                                   formula = "cohortN ~ tran6un + basehgb + basereti + mavehis + aplastic_a",
                                   model_type="glm")

#### Scenario 2: GLM Model with interaction   #####
glm_w_interacttion_a <- build_model(data = final_analysis_dt,
                                    cv_id = ids,
                                    formula = "cohortN ~ tran6un + basehgb*aplastic_a + basereti + mavehis",
                                    model_type="glm")

glm_w_interacttion_b <- build_model(data = final_analysis_dt,
                                    cv_id = ids,
                                    formula = "cohortN ~ tran6un + basehgb + basereti*aplastic_a + mavehis",
                                    model_type="glm")


#### Scenario 3: GAM Model       #####
gam_model_a <- build_model(data = final_analysis_dt,
                           cv_id = ids,
                           formula = "cohortN ~ s(tran6un) + s(basehgb) + s(basereti) + mavehis + aplastic_a",
                           model_type="gam")

### Modified as per document update on 24th Feb'23
gam_model_b <- build_model(data = final_analysis_dt,
                           cv_id = ids,
                           # formula = "cohortN ~ s(tran6un) + s(basehgb, by = aplastic_a) + s(basereti) + mavehis",
                           formula = "cohortN ~ s(tran6un) + s(basehgb) + s(basehgb, by = aplastic_a) + s(basereti) + mavehis + aplastic_a",
                           model_type="gam")

### Modified as per document update on 24th Feb'23
gam_model_c <- build_model(data = final_analysis_dt,
                           cv_id = ids,
                           # formula = "cohortN ~ s(tran6un) + s(basehgb) + s(basereti, by = aplastic_a) + mavehis",
                           formula = "cohortN ~ s(tran6un) + s(basehgb) + s(basereti, by = aplastic_a) + s(basereti) + mavehis + aplastic_a",
                           model_type="gam")

#### Scenario 4: GLM & GAM Model using "mboost"       #####
glm_boost_model_a <- build_model(data = final_analysis_dt,
                                 cv_id = ids,
                                 formula = "cohortN ~ tran6un + basehgb + basereti + mavehis + aplastic_a",
                                 model_type="glmboost")

glm_boost_model_b <- build_model(data = final_analysis_dt,
                                 cv_id = ids,
                                 formula = "cohortN ~ tran6un + basehgb*aplastic_a + basereti + mavehis",
                                 model_type="glmboost")

glm_boost_model_c <- build_model(data = final_analysis_dt,
                                 cv_id = ids,
                                 formula = "cohortN ~ tran6un + basehgb + basereti*aplastic_a + mavehis",
                                 model_type="glmboost")

gam_boost_model_d <- build_model(data = final_analysis_dt,
                                 cv_id = ids,
                                 formula = "cohortN ~ bbs(tran6un) + bbs(basehgb) + bbs(basereti) + bols(mavehis) + bols(aplastic_a)",
                                 model_type="gamboost")


### Modified as per document update on 24th Feb'23
gam_boost_model_e <- build_model(data = final_analysis_dt,
                                 cv_id = ids,
                                 # formula = "cohortN ~ bbs(tran6un) + bbs(basehgb, by = aplastic_a, center = T) + bbs(basereti) + bols(mavehis)",
                                 formula = "cohortN ~ bbs(tran6un) + bbs(basehgb, by = aplastic_a, center = T) + bbs(basehgb) + bbs(basereti) + bols(mavehis) + bols(aplastic_a)",
                                 model_type="gamboost")

### Modified as per document update on 24th Feb'23
gam_boost_model_f <- build_model(data = final_analysis_dt,
                                 cv_id = ids,
                                 # formula = "cohortN ~ bbs(tran6un) + bbs(basehgb) + bbs(basereti, by = aplastic_a, center = T) + bols(mavehis)",
                                 formula = "cohortN ~ bbs(tran6un) + bbs(basehgb) + bbs(basereti, by = aplastic_a, center = T) + bbs(basereti) + bols(mavehis) + bols(aplastic_a)",
                                 model_type="gamboost")

ESS_Summary_table<- bind_rows(glm_wo_interacttion$ESS,glm_w_interacttion_a$ESS,glm_w_interacttion_b$ESS,
                              gam_model_a$ESS,gam_model_b$ESS,gam_model_c$ESS,
                              glm_boost_model_a$ESS,glm_boost_model_b$ESS,glm_boost_model_c$ESS,
                              gam_boost_model_d$ESS,gam_boost_model_e$ESS,gam_boost_model_f$ESS)

# write.csv(ESS_Summary_table,"/view/sahoobr2_view/vob/CLNP023N1/CLNP023N12002R/csr_1/pgm/stats/ESS_summary_table.csv")

