### Paired one-factor-at-a-time TMLE ablations
### Run from the simulation_external_control project root on the cluster.

library(clustermq)
library(dplyr)
library(SuperLearner)
options(clustermq.scheduler = "lsf")
here::i_am("src/tmle_ablation.R")

lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

source(here::here("src/generate_X_dist.R"))
source(here::here("src/generate_data.R"))
source(here::here("src/funs_method_ablation.R"))

## Set this to a separate library containing the tmle version used previously.
old_tmle_lib <- Sys.getenv("TMLE_OLD_RLIB", unset = "")
if (!nzchar(old_tmle_lib) || !dir.exists(old_tmle_lib)) {
  stop("Set TMLE_OLD_RLIB to a library containing the previous tmle version.")
}

## Replace this with the exact propensity-score library from the previous run
## if it differs. This adds back the learners removed from the current library.
old_g_library <- c("SL.glmnet", "SL.ranger", "SL.rpart", "SL.gam")

seeds <- 1:100
n1_values <- c(20, 100)
effects <- c(0, 1)
high_shift <- 1.5

arms <- list(
  current = list(),
  old_tmle_package = list(tmle_lib = old_tmle_lib),
  old_propensity_learners = list(tmle_g.SL.learners = old_g_library),
  analytic_inference = list(tmle_inference = "analytic"),
  old_imbalance = list(imbalance_type = "x_shift", diff_val = 2),
  old_outcome_effect_scale = list(old_outcome_effect_scale = TRUE)
)

scenario_specs <- list(
  scenario_1 = list(
    prog = "(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9",
    prog_var = c("X1", "X2", "X3", "X4", "X9")
  ),
  scenario_2 = list(
    prog = "(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9",
    prog_var = c("X1", "log(X2)", "X3", "X4", "X9")
  )
)

params <- expand.grid(
  seed = seeds,
  n1 = n1_values,
  diff_val = high_shift,
  trt_eff = effects,
  stringsAsFactors = FALSE
)

run_arm <- function(scenario, arm_name, scenario_spec, arm_spec) {
  arm_params <- params
  constants <- list(
    control_ratio = 2,
    diff_var = "X3",
    p = 30,
    nlats = 3,
    imbalance_type = "latent_shift",
    shift_latent = 1,
    lcor = 0.30,
    lambda = c(0.5, 0.6, 0.7, 0.5, 0.6, 0.7),
    nfolds = 3,
    prog = scenario_spec$prog,
    prog_var = scenario_spec$prog_var,
    hetero = FALSE,
    hetero_var = "X3",
    hetero_eff = 0.5,
    tmle_ablation = arm_name
  )

  if (identical(arm_name, "old_imbalance")) {
    constants$imbalance_type <- "x_shift"
    arm_params$diff_val <- 2
  }
  if (isTRUE(arm_spec$old_outcome_effect_scale)) {
    if (identical(scenario, "scenario_1")) {
      constants$prog <- "(X1 == 'N') + 2*X2 + 0.5*X3 + 0.6*X4 + X9"
      constants$prog_var <- c("X1", "X2", "X3", "X4", "X9")
    } else {
      constants$prog <- "(X1 == 'N') + 2*log(X2) + 0.5*X3 + 0.6*X4 + X9"
      constants$prog_var <- c("X1", "log(X2)", "X3", "X4", "X9")
    }
    arm_params$trt_eff[arm_params$trt_eff > 0] <- 10
  }

  constants <- c(constants, arm_spec[setdiff(names(arm_spec),
                                               "old_outcome_effect_scale")])
  job_name <- paste("tmle_ablation", scenario, arm_name, sep = "_")
  sim_out <- Q_rows(
    fun = one_sim_tmle_ablation,
    df = arm_params,
    const = constants,
    seed = 2025,
    fail_on_error = FALSE,
    n_jobs = max(nrow(arm_params), 1000),
    template = list(
      walltime = 480,
      cores = 1,
      job_name = job_name,
      log_file = paste0(job_name, ".txt")
    ),
    pkgs = c("dplyr", "MASS"),
    export = list(
      generate_X_dist = generate_X_dist,
      gen_data = gen_data,
      ftmle_ablation = ftmle_ablation,
      smdEss = smdEss,
      one_sim_tmle_ablation = one_sim_tmle_ablation
    )
  )
  sim_out <- lapply(sim_out, function(x) {
    if (is.data.frame(x)) dplyr::mutate(x, scenario = scenario) else x
  })
  saveRDS(sim_out, here::here("data", paste0(job_name, ".rds")))
  invisible(sim_out)
}

for (scenario in names(scenario_specs)) {
  for (arm_name in names(arms)) {
    message("Submitting ", scenario, " / ", arm_name)
    run_arm(scenario, arm_name, scenario_specs[[scenario]], arms[[arm_name]])
  }
}

read_results <- function(file) {
  rows <- readRDS(file)
  dplyr::bind_rows(rows[vapply(rows, is.data.frame, logical(1))])
}

result_files <- file.path(
  here::here("data"),
  unlist(lapply(names(scenario_specs), function(scenario) {
    paste0("tmle_ablation_", scenario, "_", names(arms), ".rds")
  }))
)
ablation_results <- dplyr::bind_rows(lapply(result_files, read_results)) %>%
  dplyr::mutate(
    effect_stratum = ifelse(
      tmle_ablation == "old_outcome_effect_scale" & trt_eff == 10,
      1, trt_eff
    ),
    covered = lower <= true_att & upper >= true_att
  )

ablation_summary <- ablation_results %>%
  dplyr::group_by(scenario, tmle_ablation, n1, effect_stratum) %>%
  dplyr::summarise(
    n_success = sum(!is.na(est)),
    mean_bias = mean(est - true_att, na.rm = TRUE),
    mean_absolute_error = mean(abs(est - true_att), na.rm = TRUE),
    rmse = sqrt(mean((est - true_att)^2, na.rm = TRUE)),
    coverage = mean(covered, na.rm = TRUE),
    .groups = "drop"
  )

pair_keys <- c("scenario", "n1", "seed", "effect_stratum")
current_rows <- ablation_results %>%
  dplyr::filter(tmle_ablation == "current") %>%
  dplyr::select(dplyr::all_of(pair_keys), true_att,
                est_current = est, lower_current = lower, upper_current = upper)

paired_summary <- ablation_results %>%
  dplyr::filter(tmle_ablation != "current") %>%
  dplyr::inner_join(current_rows, by = pair_keys) %>%
  dplyr::group_by(scenario, tmle_ablation) %>%
  dplyr::summarise(
    n_pairs = sum(!is.na(est) & !is.na(est_current)),
    rmse_arm = sqrt(mean((est - true_att)^2, na.rm = TRUE)),
    rmse_current = sqrt(mean((est_current - true_att)^2, na.rm = TRUE)),
    mean_absolute_error_change = mean(
      abs(est - true_att) - abs(est_current - true_att), na.rm = TRUE
    ),
    coverage_change = mean(covered, na.rm = TRUE) -
      mean(lower_current <= true_att & upper_current >= true_att, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(mean_absolute_error_change)

summary_dir <- here::here("reports", "tmle_ablation")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(ablation_summary,
          file.path(summary_dir, "tmle_ablation_cell_summary.csv"),
          row.names = FALSE)
write.csv(paired_summary,
          file.path(summary_dir, "tmle_ablation_paired_summary.csv"),
          row.names = FALSE)
print(paired_summary, n = Inf, width = Inf)