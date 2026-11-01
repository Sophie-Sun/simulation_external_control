required_packages <- c("dplyr", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                             logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install packages: ", paste(missing_packages, collapse = ", "))

scripts <- list.files("src", pattern = "\\.R$", full.names = TRUE)
invisible(lapply(scripts, parse))
invisible(parse("tools/install_packages.R"))
result_paths <- file.path("data", "xgb_final", sprintf(
  "result_latent_%s_xgb_final_%d.rds", rep(c("linear", "nonlinear"), each = 2),
  rep(c(1, 251), times = 2)))
stopifnot(all(file.exists(result_paths)))

output_dir <- tempfile("publication-check-")
dir.create(output_dir)
summary_env <- new.env(parent = globalenv())
summary_env$commandArgs <- function(trailingOnly = FALSE) {
  c("xgb_final", "exclude_dml_extreme", output_dir)
}
sys.source("src/summarize_xgb_final.R", envir = summary_env)
baseline_dir <- file.path("reports", "xgb_final_preview_no_dml_outlier")
for (name in c("simulation_summary.csv", "dml_extreme_estimates.csv",
               "paired_tmle_g_library_comparison.csv")) {
  actual <- read.csv(file.path(output_dir, name))
  expected <- read.csv(file.path(baseline_dir, name))
  comparison <- all.equal(actual, expected)
  if (!isTRUE(comparison)) stop(name, ": ", paste(comparison, collapse = "; "))
}
stopifnot(nrow(summary_env$dml_extremes) == 6,
          nrow(summary_env$final_summary) == 504,
          all(summary_env$final_summary$n_total == 500))

paper_dir <- file.path(output_dir, "paper")
plot_env <- new.env(parent = globalenv())
plot_env$commandArgs <- function(trailingOnly = FALSE) c(output_dir, paper_dir)
sys.source("src/plot_paper_xgb_final.R", envir = plot_env)
comparison <- all.equal(read.csv(file.path(paper_dir, "simulation_summary.csv")),
                        read.csv(file.path(baseline_dir, "paper", "simulation_summary.csv")))
if (!isTRUE(comparison)) stop("Paper summary: ", paste(comparison, collapse = "; "))
figures <- list.files(paper_dir, pattern = "\\.pdf$", full.names = TRUE)
stopifnot(length(figures) == 18, all(file.info(figures)$size > 0))
cat("PASS: final CSVs match; six DML exclusions audited; 504 summary rows; 18 figures generated.\n")
cat("Temporary outputs: ", output_dir, "\n", sep = "")