tmle_test <- function (Y, A, W, Z = NULL, Delta = rep(1, length(Y)), Q = NULL, 
          Q.Z1 = NULL, Qform = NULL, Qbounds = NULL, Q.SL.library = c("SL.glm", 
                                                                      "tmle.SL.dbarts2", "SL.glmnet"), cvQinit = TRUE, g1W = NULL, 
          gform = NULL, gbound = NULL, pZ1 = NULL, g.Zform = NULL, 
          pDelta1 = NULL, g.Deltaform = NULL, g.SL.library = c("SL.glm", 
                                                               "tmle.SL.dbarts.k.5", "SL.gam"), g.Delta.SL.library = c("SL.glm", 
                                                                                                                       "tmle.SL.dbarts.k.5", "SL.gam"), family = "gaussian", 
          fluctuation = "logistic", alpha = 0.9995, id = 1:length(Y), 
          V.Q = 10, V.g = 10, V.Delta = 10, V.Z = 10, verbose = FALSE, 
          Q.discreteSL = FALSE, g.discreteSL = FALSE, g.Delta.discreteSL = FALSE, 
          prescreenW.g = TRUE, min.retain = 5, target.gwt = TRUE, automate = FALSE, 
          obsWeights = NULL, alpha.sig = 0.05, B = 1) 
{
  psi.tmle <- varIC <- CI <- pvalue <- NA
  colnames(W) <- tmle:::.setColnames(colnames(W), NCOL(W), "W")
  tempY <- Y
  tempY[is.na(tempY)] <- 0
  W <- model.matrix(tempY ~ -1 + ., data = data.frame(tempY, 
                                                      W))
  if (is.vector(W)) {
    W <- as.matrix(W)
  }
  if (identical(family, binomial)) {
    family == "binomial"
  }
  else if (identical(family, gaussian)) {
    family == "gaussian"
  }
  else if (identical(family, poisson)) {
    family == "poisson"
    if (is.null(Qform)) {
      Qform <- paste("Y~A", paste(colnames(W), collapse = "+"), 
                     sep = "+")
    }
  }
  n <- length(Y)
  if (is.null(A) | all(A == 0)) {
    A <- rep(1, n)
  }
  if (is.null(obsWeights)) {
    obsWeights <- rep(1, n)
  }
  else {
    obsWeights <- obsWeights/sum(obsWeights) * n
  }
  if (is.null(gbound)) {
    gbound <- 5/sqrt(sum(Delta))/log(sum(Delta))
  }
  if (is.null(prescreenW.g)) {
    prescreenW.g <- FALSE
  }
  if (automate) {
    Qform <- gform <- g.Zform <- g.Deltaform <- NULL
    Q.SL.library <- g.SL.library <- g.Delta.SL.library <- c("SL.glm", 
                                                            "tmle.SL.dbarts2", "SL.glmnet")
    cvQinit <- TRUE
    alpha <- 0.9995
    Q.discreteSL <- g.discreteSL <- FALSE
    target.gwt <- TRUE
    n.effective <- sum(Delta)
    gbound <- 5/sqrt(n.effective)/log(n.effective)
    if (family == "binomial") {
      n.effective <- min(c(table(Y[Delta == 1]) * 5, n.effective))
    }
    V.Q <- .setV(n.effective)
    V.g <- .setV(min(c(table(A) * 5, n)))
    V.Delta <- .setV(min(c(table(Delta) * 5, n)))
    prescreenW.g <- ncol(W) >= n.effective/5
  }
  if (!tmle:::.verifyArgs(Y, Z, A, W, Delta, Qform, gform, g.Zform, 
                   g.Deltaform, obsWeights)) {
    stop()
  }
  maptoYstar <- fluctuation == "logistic"
  if (!is.null(Z) & !is.null(pZ1)) {
    if (NCOL(pZ1) == 2) {
      colnames(pZ1) <- c("A0", "A1")
    }
    else {
      stop("pZ1 must be an nx2 matrix: [P(Z=1|A=0,W),P(Z=1|A=1,W)]\n")
    }
  }
  if (any(Delta != 1) & !is.null(pDelta1)) {
    if (NCOL(pDelta1) == 2 & is.null(Z)) {
      pDelta1 <- cbind(pDelta1, pDelta1)
      colnames(pDelta1) <- c("Z0A0", "Z0A1", "Z1A0", "Z1A1")
    }
    else if (NCOL(pDelta1) == 4) {
      colnames(pDelta1) <- c("Z0A0", "Z0A1", "Z1A0", "Z1A1")
    }
    else {
      if (is.null(Z)) {
        stop("pDelta1 must be an nx2 matrix: [P(Delta=1|A=0,W), P(Delta=1|A=1,W)]\n")
      }
      else {
        stop("pDelta1 must be an nx4 matrix:\n  [P(Delta=1|Z=0,A=0,W), P(Delta=1|Z=0,A=1,W), P(Delta=1|Z=1,A=0,W), P(Delta=1|Z=1,A=1,W)]\n")
      }
    }
  }
  if (is.null(Z)) {
    Z <- rep(1, length(Y))
  }
  CDE <- length(unique(Z)) > 1
  stage1 <- tmle:::.initStage1(Y, A, Q, Q.Z1, Delta, Qbounds, alpha, 
                        maptoYstar, family)
  # browser()
  Q <- suppressWarnings(estimateQ(Y = stage1$Ystar, Z, A, W, 
                                  Delta, Q = stage1$Q, Qbounds = stage1$Qbounds, Qform, 
                                  maptoYstar = maptoYstar, SL.library = Q.SL.library, cvQinit = cvQinit, 
                                  family = family, id = id, V = V.Q, verbose = verbose, 
                                  discreteSL = Q.discreteSL, obsWeights = obsWeights))
  if (length(gbound) == 1) {
    if (length(unique(A)) == 1 & length(unique(Z)) == 1) {
      gbound <- c(gbound, 1)
      gbound.ATT <- NULL
    }
    else {
      gbound.ATT <- c(gbound, 1 - gbound)
      gbound <- c(min(gbound), 1)
    }
  }
  else {
    gbound.ATT <- c(min(gbound), 1)
  }
  prescreenW.g <- prescreenW.g & is.null(gform)
  if ((NCOL(W) < min.retain) | !prescreenW.g) {
    retain.W <- 1:NCOL(W)
  }
  else {
    if ((identical(family, gaussian) | identical(family, 
                                                 "gaussian")) & Q$family == "binomial") {
      Q.offset <- plogis(Q$Q[, "QAW"])
    }
    else {
      Q.offset <- Q$Q[, "QAW"]
    }
    retain.W <- tmle:::.prescreenW.g(stage1$Ystar, A, as.matrix(W), 
                              Delta, QAW = Q.offset, family = family, min.retain, 
                              obsWeights = obsWeights)
  }
  g <- suppressWarnings(estimateG(d = data.frame(A, W[, retain.W]), 
                                  g1W, gform, g.SL.library, id = id, V = V.g, verbose, 
                                  "treatment mechanism", outcome = "A", discreteSL = g.discreteSL, 
                                  obsWeights = obsWeights))
  # browser()
  g$bound.ATT <- gbound.ATT
  g$bound <- gbound
  if (g$type == "try-error") {
    stop("Error estimating treatment mechanism (hint: only numeric variables are allowed)")
  }
  if (length(unique(A)) == 2 & requireNamespace("WeightedROC", 
                                                quietly = TRUE)) {
    retain <- obsWeights > 0
    g$AUC = WeightedROC::WeightedAUC(WeightedROC::WeightedROC(guess = g$g1W[retain], 
                                                              label = A[retain], weight = obsWeights[retain]))
  }
  if (!CDE) {
    g.z <- NULL
    g.z$type = "No intermediate variable"
    g.z$coef = NA
    if (!is.null(g.Deltaform)) {
      retain.W.Delta <- 1:NCOL(W)
    }
    g.Delta <- suppressWarnings(estimateG(d = data.frame(Delta, 
                                                         Z = 1, A, W[, retain.W]), pDelta1, g.Deltaform, SL.library = g.Delta.SL.library, 
                                          id = id, V = V.Delta, verbose = verbose, "missingness mechanism", 
                                          outcome = "D", discreteSL = g.Delta.discreteSL, obsWeights = obsWeights))
    g1W.total <- tmle:::.bound(g$g1W * g.Delta$g1W[, "Z0A1"], g$bound)
    g0W.total <- tmle:::.bound((1 - g$g1W) * g.Delta$g1W[, "Z0A0"], 
                        g$bound)
    if (all(g1W.total == 0)) {
      g1W.total <- rep(10^-9, length(g1W.total))
    }
    if (all(g0W.total == 0)) {
      g0W.total <- rep(10^-9, length(g0W.total))
    }
    ATT <- ATC <- IC.ATT <- IC.ATE <- NULL
    ATT.rows <- ATC.rows <- 1:n
    if (length(unique(A)) > 1) {
      depsilon <- 0.001
      Q.ATT <- plogis(Q$Q)
    }
    if (length(unique(A)) > 1) {
      minPS.treated <- min((g$g1W)[A == 1])
      ATT.rows <- (1:n)[g$g1W >= minPS.treated]
      if (sum(1 - A[ATT.rows]) >= 0.9 * sum(1 - A)) {
        m.ATT <- glm(A[ATT.rows] ~ 1 + offset(qlogis(g$g1W[ATT.rows])), 
                     family = "binomial")
        g.ATT <- plogis(coef(m.ATT) + qlogis(g$g1W))
      }
      else {
        g.ATT <- suppressWarnings(estimateG(d = data.frame(A, 
                                                           g$g1W, W[, retain.W])[ATT.rows, ], g1W = NULL, 
                                            gform, g.SL.library, id = id[ATT.rows], V = V.g, 
                                            verbose, "treatment mechanism - ATT", outcome = "A", 
                                            newdata = data.frame(A, g$g1W, W[, retain.W]), 
                                            discreteSL = g.discreteSL, obsWeights = obsWeights[ATT.rows]))$g1W
      }
      maxPS.ctl <- max((g$g1W)[A == 0])
      ATC.rows <- (1:n)[g$g1W <= maxPS.ctl]
      if (sum(A[ATC.rows]) >= 0.9 * sum(A)) {
        m.ATC <- glm(A[ATC.rows] ~ 1 + offset(qlogis(g$g1W[ATC.rows])), 
                     family = "binomial")
        g.ATC <- plogis(coef(m.ATC) + qlogis(g$g1W))
      }
      else {
        g.ATC <- suppressWarnings(estimateG(d = data.frame(A, 
                                                           g$g1W, W[, retain.W])[ATC.rows, ], g1W = NULL, 
                                            gform, g.SL.library, id = id[ATC.rows], V = V.g, 
                                            verbose, "treatment mechanism - ATC", outcome = "A", 
                                            newdata = data.frame(A, g$g1W, W[, retain.W]), 
                                            discreteSL = g.discreteSL, obsWeights = obsWeights[ATC.rows]))$g1W
      }
    }
    uid <- unique(id)
    n.id <- length(uid)
    if (length(unique(A)) > 1) {
      uid.ATT <- unique(id[ATT.rows])
      n.id.ATT <- length(uid.ATT)
      uid.ATC <- unique(id[ATC.rows])
      n.id.ATC <- length(uid.ATC)
    }
    mult <- abs(qnorm(alpha.sig/2))
    obsWeights.cur <- obsWeights
    est.bs <- matrix(NA, nrow = B, ncol = 7)
    colnames(est.bs) <- c("EY0", "EY1", "ATE", "logRR", "logOR", 
                          "ATT", "ATC")
    for (b in 1:B) {
      if (b < B) {
        b.id <- sample(uid, size = n.id, replace = TRUE)
        b.rows <- NULL
        for (i in b.id) {
          b.rows <- c(b.rows, which(id == i))
        }
        obsWeights.cur <- obsWeights[b.rows]/n * length(b.rows)
        if (length(unique(A)) > 1) {
          b.id.ATT <- sample(uid.ATT, size = n.id.ATT, 
                             replace = TRUE)
          b.ATT.rows <- NULL
          for (i in b.id.ATT) {
            b.ATT.rows <- c(b.ATT.rows, which(id == i))
          }
          obsWeights.curATT <- obsWeights[b.ATT.rows]/length(ATT.rows) * 
            length(b.ATT.rows)
          b.id.ATC <- sample(uid.ATC, size = n.id.ATC, 
                             replace = TRUE)
          b.ATC.rows <- NULL
          for (i in b.id.ATC) {
            b.ATC.rows <- c(b.ATC.rows, which(id == i))
          }
          obsWeights.curATC <- obsWeights[b.ATC.rows]/length(ATC.rows) * 
            length(b.ATC.rows)
        }
      }
      else {
        b.rows <- 1:n
        obsWeights.cur <- obsWeights
        b.ATT.rows <- ATT.rows
        obsWeights.curATT <- obsWeights[ATT.rows]/n * 
          length(ATT.rows)
        b.ATC.rows <- ATC.rows
        obsWeights.curATC <- obsWeights[ATC.rows]/n * 
          length(ATC.rows)
      }
      keep <- Delta[b.rows] == 1
      if (target.gwt) {
        wt <- ((A/g1W.total + (1 - A)/g0W.total)[b.rows]) * 
          obsWeights.cur/length(b.rows) * sum(keep)
        H1W <- A[b.rows]
        H0W <- 1 - A[b.rows]
      }
      else {
        wt <- obsWeights.cur
        H1W <- (A/g1W.total)[b.rows]
        H0W <- ((1 - A)/g0W.total)[b.rows]
      }
      Ystar <- stage1$Ystar[b.rows]
      suppressWarnings(epsilon <- coef(glm(Ystar ~ -1 + 
                                             offset(Q$Q[b.rows, "QAW"]) + H0W + H1W, family = Q$family, 
                                           weights = wt, subset = keep)))
      epsilon[is.na(epsilon)] <- 0
      if (target.gwt) {
        Qstar <- Q$Q[b.rows, ] + c((epsilon[1] * H0W + 
                                      epsilon[2] * H1W), rep(epsilon[1], length(b.rows)), 
                                   rep(epsilon[2], length(b.rows)))
      }
      else {
        Qstar <- Q$Q[b.rows, ] + c((epsilon[1] * H0W + 
                                      epsilon[2] * H1W), epsilon[1]/g0W.total[b.rows], 
                                   epsilon[2]/g1W.total[b.rows])
      }
      colnames(Qstar) <- c("QAW", "Q0W", "Q1W")
      if (maptoYstar) {
        Qstar <- plogis(Qstar) * diff(stage1$ab) + stage1$ab[1]
        Ystar <- Ystar * diff(stage1$ab) + stage1$ab[1]
        if (b == B) {
          Q$Q <- plogis(Q$Q) * diff(stage1$ab) + stage1$ab[1]
        }
      }
      else if (family == "poisson") {
        if (b == B) {
          Q$Q <- exp(Q$Q)
          Qstar <- exp(Qstar)
        }
      }
      colnames(Q$Q) <- c("QAW", "Q0W", "Q1W")
      res <- calcParameters(Ystar, A[b.rows], I.Z = rep(1, 
                                                        length(b.rows)), Delta[b.rows], g1W.total[b.rows], 
                            g0W.total[b.rows], Qstar, mu1 = mean(obsWeights.cur * 
                                                                   Qstar[, "Q1W"]), mu0 = mean(obsWeights.cur * 
                                                                                                 Qstar[, "Q0W"]), id[b.rows], family, obsWeights.cur, 
                            alpha.sig = alpha.sig, ICflag = b == B)
      est.bs[b, "EY0"] <- ifelse(is.null(res$EY0$psi), 
                                 NA, res$EY0$psi)
      est.bs[b, "EY1"] <- ifelse(is.null(res$EY1$psi), 
                                 NA, res$EY1$psi)
      est.bs[b, "ATE"] <- ifelse(is.null(res$ATE$psi), 
                                 NA, res$ATE$psi)
      est.bs[b, "logRR"] <- ifelse(is.null(res$RR$log.psi), 
                                   NA, res$RR$log.psi)
      est.bs[b, "logOR"] <- ifelse(is.null(res$OR$log.psi), 
                                   NA, res$OR$log.psi)
      if (length(unique(A)) > 1) {
        pDelta1.ATT <- g.Delta$g1W[b.ATT.rows, c("Z0A0", 
                                                 "Z0A1")]
        if (mean(Delta[ATT.rows]) > 0.95) {
          pDelta1.ATT[, 1] <- mean(Delta[A[b.ATT.rows] == 
                                           0])
          pDelta1.ATT[, 2] <- mean(Delta[A[b.ATT.rows] == 
                                           1])
        }
        else {
          pDelta1.ATT[, 1] <- predict(glm(Delta[b.ATT.rows] ~ 
                                            1 + offset(qlogis(pDelta1.ATT[, 1])), family = "binomial"), 
                                      type = "response")
          pDelta1.ATT[, 2] <- predict(glm(Delta[b.ATT.rows] ~ 
                                            1 + offset(qlogis(pDelta1.ATT[, 2])), family = "binomial"), 
                                      type = "response")
        }
        res.ATT <- try(oneStepATT(Y = stage1$Ystar[b.ATT.rows], 
                                  A = A[b.ATT.rows], Delta[b.ATT.rows], Q = Q.ATT[b.ATT.rows, 
                                  ], g1W = g.ATT[b.ATT.rows], pDelta1 = pDelta1.ATT, 
                                  depsilon = depsilon, max_iter = max(1000, 2/depsilon), 
                                  gbounds = gbound.ATT, Qbounds = stage1$Qbound, 
                                  obsWeights = obsWeights.curATT))
        pDelta1.ATC <- g.Delta$g1W[b.ATC.rows, c("Z0A0", 
                                                 "Z0A1")]
        if (mean(Delta[ATC.rows]) > 0.95) {
          pDelta1.ATC[, 1] <- mean(Delta[A[b.ATC.rows] == 
                                           0])
          pDelta1.ATC[, 2] <- mean(Delta[A[b.ATC.rows] == 
                                           1])
        }
        else {
          pDelta1.ATC[, 1] <- predict(glm(Delta[b.ATC.rows] ~ 
                                            1 + offset(qlogis(pDelta1.ATC[, 1])), family = "binomial"), 
                                      type = "response")
          pDelta1.ATC[, 2] <- predict(glm(Delta[b.ATC.rows] ~ 
                                            1 + offset(qlogis(pDelta1.ATC[, 2])), family = "binomial"), 
                                      type = "response")
        }
        # res.ATC <- try(oneStepATT(Y = stage1$Ystar[b.ATC.rows], 
        #                           A = 1 - A[b.ATC.rows], Delta[b.ATC.rows], Q = cbind(QAW = Q.ATT[b.ATC.rows, 
        #                                                                                           1], Q0W = Q.ATT[b.ATC.rows, "Q1W"], Q1W = Q.ATT[b.ATC.rows, 
        #                                                                                                                                           "Q0W"]), g1W = 1 - g.ATC[b.ATC.rows], pDelta1 = pDelta1.ATC, 
        #                           depsilon = depsilon, max_iter = max(1000, 2/depsilon), 
        #                           gbounds = gbound.ATT, Qbounds = stage1$Qbound, 
        #                           obsWeights = obsWeights.curATC))
        if (!(inherits(res.ATT, "try-error"))) {
          est.bs[b, "ATT"] <- res.ATT$psi * diff(stage1$ab)
        }
        # if (!(inherits(res.ATC, "try-error"))) {
        #   est.bs[b, "ATC"] <- -res.ATC$psi * diff(stage1$ab)
        # }
      }
    }
    if (length(unique(A)) > 1) {
      if (!(inherits(res.ATT, "try-error"))) {
        ATT$psi <- res.ATT$psi * diff(stage1$ab)
        ATT$converged <- res.ATT$conv
        if (n.id < length(id)) {
          IC.ATT <- as.vector(by(res.ATT$IC, id, mean)) * 
            diff(stage1$ab) + stage1$ab[1]
        }
        else {
          IC.ATT <- res.ATT$IC * diff(stage1$ab) + stage1$ab[1]
        }
        ATT$var.psi <- var(IC.ATT)/n.id
        ATT$CI <- c(ATT$psi - mult * sqrt(ATT$var.psi), 
                    ATT$psi + mult * sqrt(ATT$var.psi))
        ATT$pvalue <- 2 * pnorm(-abs(ATT$psi/sqrt(ATT$var.psi)))
      }
      # if (!(inherits(res.ATC, "try-error"))) {
      #   ATC$psi <- -res.ATC$psi * diff(stage1$ab)
      #   ATC$converged <- res.ATC$conv
      #   if (n.id < length(id)) {
      #     IC.ATC <- as.vector(by(res.ATC$IC, id, mean)) * 
      #       diff(stage1$ab) + stage1$ab[1]
      #   }
      #   else {
      #     IC.ATC <- res.ATC$IC * diff(stage1$ab) + stage1$ab[1]
      #   }
      #   ATC$var.psi <- var(IC.ATC)/n.id
      #   ATC$CI <- c(ATC$psi - mult * sqrt(ATC$var.psi), 
      #               ATC$psi + mult * sqrt(ATC$var.psi))
      #   ATC$pvalue <- 2 * pnorm(-abs(ATC$psi/sqrt(ATC$var.psi)))
      # }
      res$ATT <- ATT
      # res$ATC <- ATC
      res$IC$IC.ATT <- IC.ATT
      # res$IC$IC.ATC <- IC.ATC
    }
    if (B == 1) {
      bs.var <- rep(NA, ncol(est.bs))
      CI.twosided <- CI.onesided <- matrix(NA, nrow = 2, 
                                           ncol = ncol(est.bs))
    }
    else {
      bs.var <- apply(est.bs, 2, var)
      quant.2 <- c(alpha.sig/2, 1 - alpha.sig/2)
      CI.twosided <- apply(est.bs, 2, quantile, p = quant.2, 
                           na.rm = TRUE)
      CI.onesided <- apply(est.bs, 2, quantile, p = c(alpha.sig, 
                                                      1 - alpha.sig), na.rm = TRUE)
    }
    if (!is.null(res$EY0)) {
      res$EY0$bs.var <- bs.var[1]
      res$EY0$bs.CI.twosided = CI.twosided[, 1]
      res$EY0$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
                                                         1])
      res$EY0$bs.CI.onesided.upper = c(CI.onesided[1, 1], 
                                       Inf)
    }
    res$EY1$bs.var <- bs.var[2]
    res$EY1$bs.CI.twosided = CI.twosided[, 2]
    res$EY1$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
                                                       2])
    res$EY1$bs.CI.onesided.upper = c(CI.onesided[1, 2], Inf)
    if (!is.null(res$ATE)) {
      res$ATE$bs.var <- bs.var[3]
      res$ATE$bs.CI.twosided = CI.twosided[, 3]
      res$ATE$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
                                                         3])
      res$ATE$bs.CI.onesided.upper = c(CI.onesided[1, 3], 
                                       Inf)
      if (family == "binomial") {
        res$RR$bs.var.log.psi <- bs.var[4]
        res$RR$bs.CI.twosided = exp(CI.twosided[, 4])
        res$RR$bs.CI.onesided.lower = c(-Inf, exp(CI.onesided[2, 
                                                              4]))
        res$RR$bs.CI.onesided.upper = c(exp(CI.onesided[1, 
                                                        4]), Inf)
        res$OR$bs.var.log.psi <- bs.var[5]
        res$OR$bs.CI.twosided = exp(CI.twosided[, 5])
        res$OR$bs.CI.onesided.lower = c(-Inf, exp(CI.onesided[2, 
                                                              5]))
        res$OR$bs.CI.onesided.upper = c(exp(CI.onesided[1, 
                                                        5]), Inf)
      }
      res$ATT$bs.var <- bs.var[6]
      res$ATT$bs.CI.twosided = CI.twosided[, 6]
      res$ATT$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
                                                         6])
      res$ATT$bs.CI.onesided.upper = c(CI.onesided[1, 6], 
                                       Inf)
      # res$ATC$bs.var <- bs.var[7]
      # res$ATC$bs.CI.twosided = CI.twosided[, 7]
      # res$ATC$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
      #                                                    7])
      # res$ATC$bs.CI.onesided.upper = c(CI.onesided[1, 7], 
      #                                  Inf)
    }
    m.rsq <- glm(Y ~ 1, family = family)
    Yhat <- predict(m.rsq, newdata = data.frame(A), type = "response")
    Q$Rsq <- NULL
    if (family == "binomial") {
      Q$Rsq <- 1 - sum(Delta * obsWeights * (Y * log(Q$Q[, 
                                                         "QAW"]) + (1 - Y) * log(1 - Q$Q[, "QAW"])))/sum(Delta * 
                                                                                                           obsWeights * (Y * log(Yhat) + (1 - Y) * log(1 - 
                                                                                                                                                         Yhat)))
      Q$Rsq.type <- "pseudo R squared"
    }
    else {
      Q$Rsq <- 1 - sum(obsWeights[Delta == 1] * (Y[Delta == 
                                                     1] - Q$Q[Delta == 1, "QAW"])^2)/sum(obsWeights[Delta == 
                                                                                                      1] * (Y[Delta == 1] - mean(obsWeights[Delta == 
                                                                                                                                              1] * Y[Delta == 1]))^2)
      Q$Rsq.type <- "R squared"
    }
    if (cvQinit) {
      Q$Rsq.type <- paste("Cross-validated", Q$Rsq.type)
    }
    else {
      Q$Rsq.type <- paste("Empirical", Q$Rsq.type)
    }
    Q$Q <- Q$Q[, -1]
    returnVal <- list(estimates = res, Qinit = Q, g = g, 
                      g.Z = g.z, g.Delta = g.Delta, Qstar = Qstar[, -1], 
                      epsilon = epsilon, gbound = gbound, gbound.ATT = gbound.ATT, 
                      W.retained = colnames(W)[retain.W])
    class(returnVal) <- "tmle"
  }
  else {
    V.Z <- .setV(min(c(table(Z) * 5, n)))
    returnVal <- vector(mode = "list", length = 2)
    g.z <- suppressWarnings(estimateG(d = data.frame(Z, A, 
                                                     W[, retain.W]), pZ1, g.Zform, g.SL.library, id = id, 
                                      V = V.Z, verbose, "intermediate variable", outcome = "Z", 
                                      discreteSL = g.discreteSL, obsWeights = obsWeights))
    g.Delta <- suppressWarnings(estimateG(d = data.frame(Delta, 
                                                         Z, A, W[, retain.W]), pDelta1, g.Deltaform, g.Delta.SL.library, 
                                          id = id, V = V.Delta, verbose, "missingness mechanism", 
                                          outcome = "D", discreteSL = g.Delta.discreteSL, obsWeights = obsWeights))
    ZAD <- cbind(D1Z0A0 = tmle:::.bound((1 - g$g1W) * (1 - g.z$g1W[, 
                                                            "A0"]) * g.Delta$g1W[, "Z0A0"], gbound), D1Z0A1 = tmle:::.bound(g$g1W * 
                                                                                                                       (1 - g.z$g1W[, "A1"]) * g.Delta$g1W[, "Z0A1"], gbound), 
                 D1Z1A0 = tmle:::.bound((1 - g$g1W) * g.z$g1W[, "A0"] * g.Delta$g1W[, 
                                                                             "Z1A0"], gbound), D1Z1A1 = tmle:::.bound(g$g1W * g.z$g1W[, 
                                                                                                                               "A1"] * g.Delta$g1W[, "Z1A1"], gbound))
    adjustZero <- colSums(ZAD) == 0
    ZAD[, adjustZero] <- 10^-9
    uid.z0 <- unique(id[Z == 0])
    n.id.z0 <- length(uid.z0)
    uid.z1 <- unique(id[Z == 1])
    n.id.z1 <- length(uid.z1)
    mult <- abs(qnorm(alpha.sig/2))
    for (z in 0:1) {
      est.bs <- matrix(NA, nrow = B, ncol = 5)
      colnames(est.bs) <- c("EY0", "EY1", "ATE", "logRR", 
                            "logOR")
      for (b in 1:B) {
        if (b < B) {
          b.id <- c(sample(uid.z0, size = n.id.z0, replace = TRUE), 
                    sample(uid.z1, size = n.id.z1, replace = TRUE))
          b.rows <- NULL
          for (i in b.id) {
            b.rows <- c(b.rows, which(id == i))
          }
          obsWeights.cur <- obsWeights[b.rows]/n * length(b.rows)
        }
        else {
          b.rows <- 1:n
          obsWeights.cur <- obsWeights
        }
        keep <- (Delta == 1 & Z == z)[b.rows]
        if (target.gwt) {
          H0W <- ((1 - A) * (Z == z))[b.rows]
          H1W <- (A * (Z == z))[b.rows]
          wt <- ((1 - A) * (Z == z)/ZAD[, z * 2 + 1] + 
                   A * (Z == z)/ZAD[, z * 2 + 2])[b.rows] * 
            obsWeights.cur/length(b.rows) * sum(keep)
          hCounter <- matrix(1, nrow = length(b.rows), 
                             ncol = 2)
        }
        else {
          H0W <- ((1 - A) * (Z == z)/ZAD[, z * 2 + 1])[b.rows]
          H1W <- (A * (Z == z)/ZAD[, z * 2 + 2])[b.rows]
          wt <- obsWeights.cur
          hCounter <- cbind(1/ZAD[b.rows, z * 2 + 1], 
                            1/ZAD[b.rows, z * 2 + 2])
        }
        Ystar <- stage1$Ystar[b.rows]
        epsilon <- c(0, 0)
        suppressWarnings(epsilon <- coef(glm(Ystar ~ 
                                               -1 + offset(Q$Q[b.rows, "QAW"]) + H0W + H1W, 
                                             family = Q$family, weights = wt, subset = keep)))
        epsilon[is.na(epsilon)] <- 0
        Qstar <- Q$Q[b.rows, c(1, z * 2 + 2, z * 2 + 
                                 3)] + c((epsilon[1] * H0W + epsilon[2] * H1W), 
                                         epsilon[1] * hCounter[, 1], epsilon[2] * hCounter[, 
                                                                                           2])
        colnames(Qstar) <- c("QAW", "Q0W", "Q1W")
        if (b == B) {
          Qinit.return <- Q$Q[, c(1, z * 2 + 2, z * 2 + 
                                    3)]
        }
        if (maptoYstar) {
          Qstar <- plogis(Qstar) * diff(stage1$ab) + 
            stage1$ab[1]
          Ystar <- Ystar * diff(stage1$ab) + stage1$ab[1]
          if (b == B) {
            Qinit.return <- plogis(Q$Q[, c(1, z * 2 + 
                                             2, z * 2 + 3)]) * diff(stage1$ab) + stage1$ab[1]
          }
        }
        else if (family == "poisson") {
          Qstar <- exp(Qstar)
          if (b == B) {
            Qinit.return <- exp(Q$Q[, c(1, z * 2 + 2, 
                                        z * 2 + 3)])
          }
        }
        res <- calcParameters(Ystar, A[b.rows], I.Z = as.integer(Z[b.rows] == 
                                                                   z), Delta[b.rows], g1W = ZAD[b.rows, z * 2 + 
                                                                                                  2], g0W = ZAD[b.rows, z * 2 + 1], Qstar, mu1 = mean(obsWeights.cur * 
                                                                                                                                                        Qstar[, "Q1W"]), mu0 = mean(obsWeights.cur * 
                                                                                                                                                                                      Qstar[, "Q0W"]), id[b.rows], family, obsWeights = obsWeights.cur, 
                              ICflag = b == B, alpha.sig = alpha.sig)
        est.bs[b, "EY0"] <- ifelse(is.null(res$EY0$psi), 
                                   NA, res$EY0$psi)
        est.bs[b, "EY1"] <- ifelse(is.null(res$EY1$psi), 
                                   NA, res$EY1$psi)
        est.bs[b, "ATE"] <- ifelse(is.null(res$ATE$psi), 
                                   NA, res$ATE$psi)
        est.bs[b, "logRR"] <- ifelse(is.null(res$RR$log.psi), 
                                     NA, res$RR$log.psi)
        est.bs[b, "logOR"] <- ifelse(is.null(res$OR$log.psi), 
                                     NA, res$OR$log.psi)
      }
      if (B == 1) {
        bs.var <- rep(NA, 4)
        CI.twosided <- CI.onesided <- matrix(NA, nrow = 2, 
                                             ncol = ncol(est.bs))
      }
      else {
        bs.var <- apply(est.bs, 2, var)
        quant.2 <- c(alpha.sig/2, 1 - alpha.sig/2)
        CI.twosided <- apply(est.bs, 2, quantile, p = quant.2, 
                             na.rm = TRUE)
        CI.onesided <- apply(est.bs, 2, quantile, p = c(alpha.sig, 
                                                        1 - alpha.sig), na.rm = TRUE)
      }
      res$EY0$bs.var <- bs.var[1]
      res$EY0$bs.CI.twosided = CI.twosided[, 1]
      res$EY0$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
                                                         1])
      res$EY0$bs.CI.onesided.upper = c(CI.onesided[1, 1], 
                                       Inf)
      res$EY1$bs.var <- bs.var[2]
      res$EY1$bs.CI.twosided = CI.twosided[, 2]
      res$EY1$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
                                                         2])
      res$EY1$bs.CI.onesided.upper = c(CI.onesided[1, 2], 
                                       Inf)
      if (!(is.null(res$ATE))) {
        res$ATE$bs.var <- bs.var[3]
        res$ATE$bs.CI.twosided = CI.twosided[, 3]
        res$ATE$bs.CI.onesided.lower = c(-Inf, CI.onesided[2, 
                                                           3])
        res$ATE$bs.CI.onesided.upper = c(CI.onesided[1, 
                                                     3], Inf)
        if (family == "binomial") {
          res$RR$bs.var.log.psi <- bs.var[4]
          res$RR$bs.CI.twosided = exp(CI.twosided[, 3])
          res$RR$bs.CI.onesided.lower = c(-Inf, exp(CI.onesided[2, 
                                                                3]))
          res$RR$bs.CI.onesided.upper = c(exp(CI.onesided[1, 
                                                          3]), Inf)
          res$OR$bs.var.log.psi <- bs.var[5]
          res$OR$bs.CI.twosided = exp(CI.twosided[, 5])
          res$OR$bs.CI.onesided.lower = c(-Inf, exp(CI.onesided[2, 
                                                                5]))
          res$OR$bs.CI.onesided.upper = c(exp(CI.onesided[1, 
                                                          5]), Inf)
        }
      }
      Qreturn <- Q
      Qreturn$Q <- Qinit.return[, -1]
      g$bound.ATT <- NULL
      returnVal[[z + 1]] <- list(estimates = res, Qinit = Qreturn, 
                                 g = g, g.Z = g.z, g.Delta = g.Delta, Qstar = Qstar[, 
                                                                                    -1], epsilon = epsilon, gbound = gbound, gbound.ATT = NULL, 
                                 W.retained = colnames(W)[retain.W])
    }
    class(returnVal[[1]]) <- class(returnVal[[2]]) <- "tmle"
    class(returnVal) <- "tmle.list"
  }
  return(returnVal)
}