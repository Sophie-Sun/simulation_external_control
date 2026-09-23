### functions for propensity score model and outcome model

predGlmnet <- function(X, y, X_test, y_type = c("continuous", "binary")){
  X_use_dummy <- caret::dummyVars(~., data = as.data.frame(rbind(X, X_test)), sep = ".", fullRank = TRUE)
  X_use <- predict(X_use_dummy, newdata = as.data.frame(X))
  X_use_test <- predict(X_use_dummy, newdata = as.data.frame(X_test))
  var_list <- colnames(X_use)
  
  if (y_type == "continuous") {
    family <- "gaussian"
  } else if (y_type == "binary") {
    family <- "binomial"
  } 
  cvfit <- cv.glmnet(as.matrix(X_use), y, family = family)
  
  prediction <- as.vector(predict(cvfit, newx = X_use_test, type = "response", s = "lambda.min"))
  return(prediction)
}

predGlmboost <- function(X, y, X_test, y_type = c("continuous", "binary")){
  adat <- data.frame(cbind(y = y, X))
  covars <- colnames(X)
  gb_form <- as.formula(paste0("y ~ ", paste0(covars, collapse = "+")))
  
  if (y_type == "continuous") {
    glmb <- glmboost(gb_form, family = Gaussian(), data = adat)
  } else if (y_type == "binary") {
    glmb <- glmboost(gb_form, family = Binomial(), data = adat %>% mutate(y = factor(y)))
  } 
  
  ## use cross-validation to choose hyperparameter for stop iterations
  cv10f <- cv(model.weights(glmb), type = "kfold")
  cvm <- cvrisk(glmb, folds = cv10f, papply = lapply)
  
  if (y_type == "continuous") {
    cv.glmb <- glmboost(gb_form, family = Gaussian(), 
                        control = boost_control(mstop = mstop(cvm)), data = adat)
  } else if (y_type == "binary") {
    cv.glmb <- glmboost(gb_form, family = Binomial(), 
                        control = boost_control(mstop = mstop(cvm)), data = adat %>% mutate(y = factor(y)))
  } 
  
  prediction <- as.vector(predict(cv.glmb, newdata = X_test, type = "response"))
  return(prediction)
}

### still need to finish this one
predGamboost <- function(X, y, X_test, y_type = c("continuous", "binary")){
  adat <- data.frame(cbind(y = y, X))
  covars <- colnames(X)
  
  covars_string <- sapply(1:length(covars), function(ii){
    if(is.numeric(X[, covars[ii]])){
      sprintf("bbs(%s)", covars[ii])
    }else{
      sprintf("bols(%s)", covars[ii])
    }
  })
  
  gm_form <- as.formula(paste0("y ~ ", paste0(covars_string, collapse = "+")))
  
  if (y_type == "continuous") {
    gamb <- gamboost(gm_form, family = Gaussian(),  data = adat)
  } else if (y_type == "binary") {
    gamb <- gamboost(gm_form, family = Binomial(), data = adat %>% mutate(y = factor(y)))
  } 
  
  cv10f <- cv(model.weights(gamb), type = "kfold")
  cvam <- cvrisk(gamb, folds = cv10f, papply = lapply)
  
  if (y_type == "continuous") {
    cv.gamb <- gamboost(gm_form, family = Gaussian(), control = boost_control(mstop = mstop(cvam)), data = adat)
  } else if (y_type == "binary") {
    cv.gamb <- gamboost(gm_form, family = Binomial(), control = boost_control(mstop = mstop(cvam)), 
                        data = adat %>% mutate(y = factor(y)))
  } 
  
  prediction <- as.vector(predict(cv.gamb, newdata = X_test, type = "response"))
  return(prediction)
}

