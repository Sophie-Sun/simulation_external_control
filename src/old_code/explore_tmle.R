library(tmle, lib.loc = "rlib")
source("src/generate_X_dist.R")
source("src/gen_data.R")
source("src/funs_pred.R")
source("src/funs_esssmd.R")
source("src/funs_dml.R")


### generate from pre-specified distribution
## this is a case with small overlap of propensity score < 50% for trt = 1, 
## since X2, X3, X4, X5 are highly correlated
set.seed(2024)
adat <- gen_data(n = 150, n0 = 100,
                 diff_var = c("X2", "X3", "X4"), diff_val = c(0, 0.5, 0),
                 y_form = "0.5*trt + (X1 == 'N') + X2*2 + 0.5*X3 + X9",
                 p = 30,
                 rho = 0.8)

X <- adat %>% select(starts_with("X"))
trt <- adat$trt
y <- adat$Y

### the following code for exploraing tmle is from Robin Dunn
# Set seed for TMLE procedure
set.seed(20211118)

# Truncate x to fall between min(bounds) and max(bounds)
.bound <- function(x, bounds){
  x[x>max(bounds)] <- max(bounds)
  x[x<min(bounds)] <- min(bounds)
  return(x)
}

# Ystar rescales Y to the range [0, 1]
Ystar <- y
ab <- range(Ystar, na.rm = TRUE)
Ystar <- (Ystar - ab[1]) / diff(ab) 

# V-fold (V = 5) cross-validation parameters
cvQinit <- TRUE
V <- 5
id <- 1:length(Ystar)
n.id <- length(unique(id))

# Split indices into V folds
if (cvQinit){
  folds <- vector(mode = "list", length = V)
  id.split <- split(sample(1:n.id), rep(1:V, length = n.id))
}

# Data frame with observed treatment assignments and covariates
AX <- data.frame(trt, X)

# Parameters for SuperLearner run to determine methods and coefficients
Q.SL.library <- c("SL.glm", "tmle.SL.dbarts2", "SL.glmnet")
family <- "gaussian"
Qfamily <- family
arglist <- list(Y = Ystar, X = AX,
                SL.library = Q.SL.library, cvControl = list(V = V),
                family = Qfamily, control = list(saveFitLibrary = FALSE),
                id = id)

# Run SuperLearner
m <- try(do.call(SuperLearner, arglist))

# Save algorithms and combination coefficients for methods with non-zero coefs
coef <- m$coef
keepAlg <- which(coef > 0)
SL.coef <- coef[coef > 0]
type <- "SuperLearner, ensemble"

## get predictions for Qn, Q0, Q1: outcome under observed, control, and tretment for all indiciduals
# Data frame for prediction of Q(0, W)
AX0 <- data.frame(trt=0, X)

# Data frame for prediction of Q(1, W)
AX1 <- data.frame(trt=1, X)

# Combined data frame for predictions of Q(A, W), Q(0, W), and Q(1, W)
newX <- rbind(AX, AX0, AX1)

# Run the chosen learners on each training set, and get predictions for each fold. 
if (cvQinit) {
  type <- paste0("cv-", type)
  SL.library.keep <- Q.SL.library[keepAlg]
  predictions <- rep(NA, nrow(newX))
  uid <- unique(id)
  for (v in 1:V) {
    folds[[v]] <- which(id %in% uid[id.split[[v]]])
    TRAIN <- rep(TRUE, length(y))
    TRAIN[folds[[v]]] <- FALSE
     arglist <- list(Y = Ystar[TRAIN], 
                    X = AX[TRAIN,], 
                    newX = newX[!TRAIN,], 
                    SL.library = SL.library.keep, 
                    cvControl = list(V = V), family = family, 
                    control = list(saveFitLibrary = FALSE),
                    id = id[TRAIN])
    suppressWarnings(m <- try(do.call(SuperLearner, arglist)))
    predictions[!TRAIN] <- as.vector(as.matrix(m$library.predict) %*% SL.coef)
  }
}

# Store predictions in Q matrix
Q <- matrix(predictions, nrow = length(y), byrow = FALSE)
colnames(Q) <- c("QAW", "Q0W", "Q1W")

# SuperLearner algorithms
g.SL.library <- c("SL.glm", "tmle.SL.dbarts.k.5", "SL.gam")
prescreenW.g <- FALSE

# Run SuperLearner to fit model for P(A = 1 | W)
arglist <- list(Y = trt, X = X, 
                newX = X, family = "binomial", 
                SL.library = g.SL.library, cvControl = list(V = V), id = id)
m <- do.call(SuperLearner, arglist)

# Get SuperLearner predictions of P(A = 1 | W)
g1W <- as.vector(m$SL.predict)
g <- list(g1W = g1W, coef = m$coef, type = class(m)[1])

# Set bounds on g_n(1 | W) and g_n(0 | W)
gbound <- 5 / (sqrt(length(y)) * log(length(y)))
gbound <- c(gbound, 1)
g$bound <- gbound

# Truncate g_n(1 | W) and g_n(0 | W) so that no values are 0 (or below gbound)
g1W.total <- g$g1W
g1W.total <- .bound(x = g1W.total, bounds = g$bound)

g0W.total <- (1-g$g1W)
g0W.total <- .bound(x = g0W.total, bounds = g$bound)


# Define covariates and weights for weighted logistic regression
target.gwt <- TRUE
wt <- trt/g1W.total + (1-trt)/g0W.total
H1W <- trt
H0W <- 1-trt

# Truncate Q predictions to fall within [0.0005, 0.9995]
alpha <- 0.9995
Qbounds <- c(1-alpha, alpha)
Q <- .bound(x = Q, bounds = Qbounds)

# Change Q to logit(Q) and change Qfamily from gaussian to binomial.
# qlogis is the logit function.
fluctuation <- "logistic"
maptoYstar <- fluctuation == "logistic"

if(maptoYstar | identical(Qfamily, "binomial") | identical(Qfamily, binomial)){
  Qlogit <- qlogis(Q)
  Qfamily <- "binomial" 
}

# Get coefficients from weighted logistic regression of Ystar on covars,
# with offset Q(A, W). 
epsilon <- coef(glm(Ystar ~ -1 + offset(Qlogit[,"QAW"]) + H0W + H1W, 
                    family = Qfamily, weights = wt))

# Update Q^*(A, W), Q^*(0, W), and Q^*(1, W) through targeting step
Qstar <- Qlogit + c((epsilon[1]*H0W + epsilon[2]*H1W), rep(epsilon[1], length(y)), 
                    rep(epsilon[2], length(y)))

# Return Q^* to scale of original Y. plogis is the expit function.
Qstar <- plogis(Qstar)*diff(ab) + ab[1] 

# Estimates of average counterfactual outcomes
mu1 <- mean(Qstar[,"Q1W"])
mu0 <- mean(Qstar[,"Q0W"])

# TMLE ATE estimate
ATE <- NULL
ATE$psi <- mu1 - mu0

# Return Q to scale of original Y
Q <- plogis(Qlogit)*diff(ab) + ab[1]

# Estimate influence curve at each observation
IC.ATE <- (trt/g1W.total - (1-trt)/g0W.total)*(y-Q[,"QAW"]) + 
  Q[,"Q1W"] - Q[,"Q0W"] - (mu1-mu0)

# Estimate variance of TMLE estimate
ATE$var.psi <- var(IC.ATE)/n.id

# Confidence interval and p-value for TMLE estimate
ATE$CI <- c(ATE$psi -1.96 *sqrt(ATE$var.psi), ATE$psi +1.96 *sqrt(ATE$var.psi))
ATE$pvalue <- 2*pnorm(-abs(ATE$psi/sqrt(ATE$var.psi))) 

### if using tmle functions
# Get tmle estimate using tmle function
set.seed(20211118)

Y <- y
A <- trt
W <- X
# Run tmle function under same specifications as long-form example
source("src/funs_tmle1.R")
tmle_out <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       Q.SL.library = c("SL.glm", "tmle.SL.dbarts2", "SL.glmnet"), 
       g.SL.library = c("SL.glm", "tmle.SL.dbarts.k.5"), V.Q = 5, V.g = 5, 
       prescreenW.g = FALSE)

tmle1_out <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       # Q.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
       # g.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
       g1W = tmle_out$g$g1W, V.Q = 5, V.g = 5,
       prescreenW.g = FALSE)

source(here::here("src/old_code/tmle_test.R"))
tmle1_out <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       Q.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
       g.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
       V.Q = 5, V.g = 5,
       prescreenW.g = FALSE)

tmle_out <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       Q = tmle_out$Qinit$Q, 
       Q.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
       g.SL.library = c("SL.glmnet", "SL.gam", "SL.xgboost", "SL.randomForest"),
       V.Q = 5, V.g = 5, 
       prescreenW.g = FALSE)

tmle_out1 <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       Q = tmle_out$Qinit$Q, 
       Q.SL.library = c("SL.glm", "tmle.SL.dbarts2", "SL.glmnet"), 
       g.SL.library = c("SL.glm", "tmle.SL.dbarts.k.5"),
       g1W = tmle_out$g$g1W, V.Q = 5, V.g = 5,
       prescreenW.g = FALSE)

set.seed(20211118)
tmle_out3 <- 
  tmle(Y = Y, A = A, W = W,  Qform = "Y~A+X1N + X2 +X3 +X9", gform="A ~ X2 +X3 +X9",
       cvQinit = FALSE)
tmle_out4 <- 
  tmle(Y = Y, A = A, W = W, family = "gaussian", fluctuation = "logistic",
       cvQinit = FALSE,
        Q = tmle_out3$Qinit$Q, 
        Qform = "Y~A+X1N + X2 +X3 +X9", gform="A ~ X2 +X3 +X9",
        g1W = tmle_out3$g$g1W)
