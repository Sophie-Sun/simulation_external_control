output_dir <- file.path("reports", "reproducibility")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
packages <- c("dplyr", "ggplot2", "glmnet", "xgboost", "MASS", "clustermq",
              "here", "DoubleML", "mlr3", "mlr3learners", "mlr3tuning",
              "mlr3pipelines", "mlr3extralearners", "tmle", "CBPS", "SuperLearner",
              "cobalt", "R6", "paradox", "lgr", "bbotk", "boot", "rpart")
versions <- vapply(packages, function(package) {
  if (requireNamespace(package, quietly = TRUE)) as.character(packageVersion(package))
  else NA_character_
}, character(1))
write.csv(data.frame(package = packages, version = unname(versions),
                     available_in_current_environment = !is.na(versions)),
          file.path(output_dir, "current_package_versions.csv"), row.names = FALSE, na = "")
writeLines(c("Current analysis-validation environment; NOT the original simulation environment.",
             paste("Recorded:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
             capture.output(sessionInfo())),
           file.path(output_dir, "current_session_info.txt"))
paths <- sort(list.files(file.path("data", "xgb_final"), pattern = "\\.rds$",
                         full.names = TRUE))
stopifnot(length(paths) == 4)
write.csv(data.frame(path = paths, bytes = file.info(paths)$size,
                     md5 = unname(tools::md5sum(paths))),
          file.path(output_dir, "final_input_checksums.csv"), row.names = FALSE)
cat("Recorded current environment and final input checksums in ", output_dir, "\n", sep = "")