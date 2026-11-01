args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[[1]] else "analysis"
stopifnot(mode %in% c("analysis", "simulation"))
packages <- c("dplyr", "ggplot2")
if (mode == "simulation") {
  packages <- c(packages, "MASS", "glmnet", "xgboost", "clustermq", "here",
                "DoubleML", "mlr3", "mlr3learners", "mlr3tuning", "mlr3pipelines",
                "mlr3extralearners", "tmle", "CBPS", "SuperLearner", "cobalt",
                "R6", "paradox", "lgr", "bbotk", "boot", "rpart")
}
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org/")
}
cat("Dependency check complete for ", mode, ".\n", sep = "")
cat("This installs available CRAN versions, not a locked historical environment.\n")

