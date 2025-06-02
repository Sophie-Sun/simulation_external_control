#### difference scenarios
check_smd <- function(diff_car, diff_val, y_form){
  adat <- gen_data(n = 150, n0 = 100,
                   diff_var = diff_var, diff_val = diff_val,
                   y_form = y_form,
                   p = 30,
                   rho = 0.8)
  xnames_raw <- adat %>% dplyr::select(starts_with("X")) %>% colnames()
  ## transform X into matrix from data.frame
  form <- as.formula(paste("Y ~ ", paste0(xnames_raw, collapse = "+")))
  X <- adat %>% dplyr::select(starts_with("X"))
  W <- model.matrix(lm(form, data = adat))[, -1]
  Y <- adat$Y
  A <- adat$trt
  
  return(smdEss(X = X, trt = A, weights = rep(1, length(A))))
}

### for small sample size, when there is no difference of baseline covariates, 
### smd is aroung 0.13
diff_var = c("X2", "X3", "X4")
diff_val = c(0.0, 0.0, 0.0)
y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9"
smds <- rep(0, 100)
for(ii in 1:100){
  set.seed(1978 + ii)
  smds[ii] <- check_smd(diff_car, diff_val, y_form)$smd
}
mean(smds)
median(smds)

### for small sample size, when there is no difference of baseline covariates, 
### smd is aroung 0.20
diff_var = c("X2", "X3", "X4")
diff_val = c(1, 1, 1)
y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9"
smds <- rep(0, 100)
for(ii in 1:100){
  set.seed(1978 + ii)
  smds[ii] <- check_smd(diff_car, diff_val, y_form)$smd
}
mean(smds)
median(smds)
## one time run dml: 0.487, tmle: 0.459

### for small sample size, when there is no difference of baseline covariates, 
### smd is aroung 0.21
diff_var = c("X2", "X3", "X4")
diff_val = c(1, 2, 0)
y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9"
smds <- rep(0, 100)
for(ii in 1:100){
  set.seed(1978 + ii)
  smds[ii] <- check_smd(diff_car, diff_val, y_form)$smd
}
mean(smds)
median(smds)
## one time run dml: 0.47, tmle: NA


### for small sample size, when there is no difference of baseline covariates, 
### smd is aroung 0.25
diff_var = c("X2", "X9")
diff_val = c(1, 3)
y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + 0.6*X4 + X9"
smds <- rep(0, 100)
for(ii in 1:100){
  set.seed(1978 + ii)
  smds[ii] <- check_smd(diff_car, diff_val, y_form)$smd
}
mean(smds)
median(smds)
## one time run dml: 0.46, tmle: 0.47

######## non-linear cases
### for small sample size, when there is no difference of baseline covariates, 
### smd is aroung 0.20
diff_var = c("X2", "X3", "X4")
diff_val = c(1, 1, 1)
y_form = "0.5*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3*X3 + 0.6*X4 + X9"
smds <- rep(0, 100)
for(ii in 1:100){
  set.seed(1978 + ii)
  smds[ii] <- check_smd(diff_car, diff_val, y_form)$smd
}
mean(smds)
median(smds)
## one time run dml: -0.6815118, tmle: -0.6427588
### in this scenarios, try out some different y forms
y_form = "0.5*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9"
## one time run dml: -0.96, tmle: -0.78

### try difference scale of treatment effect and X2. 
### overlap of y distribution
### check outcome fitting from superlearner