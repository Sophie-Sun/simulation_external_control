### explore negative treatment effect
## focus on case: Y = 2*trt + (X1 == 'N') + log(X2)*2 + 0.5*X3 + 0.6*X4 + X9
library(dplyr)

calcMnsb <- function(nRep, bc = c(1, 2, 0.5, 0.6, 1), fz = c(1, 0.1, 0.01, 0.001)) {
  mdff <- matrix(nrow = nRep, ncol = 4)
  for (iRep in 1:nRep) {
    for (j in 1:length(fz)) {
      bct <- bc * fz[j]
      tcovars <- c("(X1 == 'N')", "log(X2)", "X3", "X4", "X9")
      yf2 <- paste(tcovars, rep("*", 5), bct, collapse = "+")
      yf <- paste0("2*trt + ", yf2)
      adat <- gen_data(
        n = 150, n0 = 100,
        diff_var = c("X3"),
        diff_val = c(1),
        y_form = yf,
        p = 30,
        rho = 0.8
      ) %>% mutate(log_x2 = log(X2))
      adat0 <- adat %>% dplyr::filter(trt == 0)
      covars <- c("X1", "X2", "X3", "X4", "X9")
      ### use true log(X2) instead
      covars <- c("X1", "log_x2", "X3", "X4", "X9")
      forml <- paste("Y ~ ", paste(covars, collapse = "+"))
      m0 <- lm(as.formula(forml), data = adat0)
      adat1 <- adat %>% dplyr::filter(trt == 1)
      Y0star <- predict(m0, newdata = adat1)
      mn <- c(mean(Y0star), mean(adat$Y[adat$trt == 1]))
      mdff[iRep, j] <- mn[2] - mn[1]
    }
  }
  return(mdff)
}
set.seed(2025)
mms <- calcMnsb(100, bc = c(1, 2, 0.5, 0.6, 1), fz = 1)
data.frame(est = mms[, 1]) %>% 
  ggplot(aes(x = factor(0), y = est)) + geom_boxplot() + theme_bw() + xlab("")
