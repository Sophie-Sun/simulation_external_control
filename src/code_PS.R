#data is called datz
##this was part of a function but for simplicity I just copy the relevant parts

cvn <- function(dx){  dx %>%  select(starts_with("X")) %>% colnames()}
    covars_base <- cvn(datz)
    form <- as.formula(paste0("trt ~ ", paste0(covars_base, collapse = "+")))
    ps_glm <- glm(form, data=datz, family=binomial)
    ##inputs to to others
    Tr <- datz$trt
    xmt <- model.matrix(ps_glm)[,-1]
                                        #lasso fit
    glmnet_cvfit<- cv.glmnet(xmt,Tr,alpha=1,
                             thresh = 1e-07,,standardize=FALSE,
                             family="binomial")
    
    p_lasso<- predict(glmnet_cvfit,newx=xmt, type="response", s="lambda.min")
    classo <- coef(glmnet_cvfit)
    ##hal fit
    hal_fit<- fit_hal(X=xmt,Y=Tr,smoothness_orders=2, max_degree=0,num_knots= 25, family="binomial")
    p_hal <- predict(hal_fit, new_data=xmt, type="response")
    chal <-hal_fit$coefs
    
    ## fit glmboost
    gb_form <- as.formula(paste0("factor(trt) ~ ", paste0(covars_base, collapse = "+")))
    glmb <- glmboost(gb_form, family=Binomial(), data=datz)
    ##use cross-validation to stop iterations
    cv10f <- cv(model.weights(glmb), type = "kfold")
    cvm <- cvrisk(glmb, folds = cv10f, papply = lapply)
    
    cv.glmb <- glmboost(gb_form, family=Binomial(), control=boost_control(mstop=mstop(cvm)),data=datz)
    p_glmb <- predict(cv.glmb, type="response")
    cglmb <- coef(cv.glmb)
###fit gamboost first get formula
    dind <- rep(0,nx)
    ##discrete  variables places
    nds <- c(1,5,6)
    dind[nds] <- 1
    gm_form <- gms(covars_base,dind,"factor(trt)")
    gamb <- gamboost(gm_form, family=Binomial(), data=datz)
    cv10f <- cv(model.weights(gamb), type = "kfold")
    cvam <- cvrisk(gamb, folds = cv10f, papply = lapply)
    cv.gamb <- gamboost(gm_form, family=Binomial(), control=boost_control(mstop=mstop(cvam)),data=datz)
 
p_gamb <- predict(cv.gamb, type="response")
##gamboost has very complicated formula for the smooth spline terms it uses, hence easier to use
##probability of selection to find out which variables were selected.
    cgamb <- summary(cv.gamb)$selprob
