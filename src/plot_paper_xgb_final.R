### Manuscript-style figures for the final xgboost simulation (same format, labels, line types
### and file names as src/result_plot.R).
### Only "TMLE (xgb in g)" is kept and is labelled "TMLE"; "TMLE (no xgb in g)" is dropped.
###
### Usage (from the project root), after src/summarize_xgb_final.R has written the summary:
###   Rscript src/plot_paper_xgb_final.R [summary_dir] [output_dir]
### Defaults:
###   summary_dir = reports/xgb_final_preview_no_dml_outlier   (first run, extreme DML replicate
###                                                             counted as a numerical failure)
###   output_dir  = <summary_dir>/paper
### For the rerun use e.g. Rscript src/plot_paper_xgb_final.R reports/xgb_final_ps01

library(dplyr)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
summary_dir <- if (length(args) >= 1) args[[1]] else
  file.path("reports", "xgb_final_preview_no_dml_outlier")
output_dir <- if (length(args) >= 2) args[[2]] else file.path(summary_dir, "paper")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

method_colors <- c(
  "TMLE" = "#0072B2", "DML" = "#D55E00", "AIPW" = "#009E73",
  "G-comp" = "#CC79A7", "PSW" = "#E69F00", "Oracle" = "#000000"
)
method_linetypes <- c(
  "TMLE" = "solid", "DML" = "dashed", "AIPW" = "dotted",
  "G-comp" = "dotdash", "PSW" = "longdash", "Oracle" = "solid"
)
method_scales <- list(
  scale_color_manual(values = method_colors),
  scale_linetype_manual(values = method_linetypes)
)
plot_theme <- theme_bw(base_size = 17) +
  theme(strip.text = element_text(size = 15))

result_summary <- read.csv(file.path(summary_dir, "simulation_summary.csv"),
                           stringsAsFactors = FALSE) %>%
  filter(method != "tmle-superlearner-prescreen-gnoxgb") %>%
  mutate(
    outcome_scenario = factor(outcome_scenario, levels = c("Linear", "Nonlinear")),
    imbalance = factor(
      diff_val, levels = c(0, 1, 2),
      labels = c("Imbalance: None (0)", "Imbalance: Moderate (1)", "Imbalance: High (2)")
    ),
    effect = factor(
      trt_eff, levels = c(0, 0.5, 1),
      labels = c("Null (0)", "Moderate (0.5)", "Strong (1.0)")
    ),
    method = factor(
      method,
      levels = c("tmle-superlearner-prescreen", "dml-superlearner", "aipw-superlearner",
                 "G-superlearner", "psw-superlearner", "oracle"),
      labels = c("TMLE", "DML", "AIPW", "G-comp", "PSW", "Oracle")
    )
  )

make_plot <- function(dat, y, y_label, reference = NULL, scenario, drop_oracle = FALSE,
                      expand_y = NULL, facets = ggplot2::facet_grid(effect ~ imbalance)) {
  pdat <- dat %>% filter(outcome_scenario == scenario, !is.na(.data[[y]]))
  if (drop_oracle) pdat <- filter(pdat, method != "Oracle")
  p <- ggplot(pdat, aes(x = n1, y = .data[[y]], color = method, linetype = method,
                        group = method))
  if (!is.null(reference)) p <- p + geom_hline(yintercept = reference, linetype = "dashed")
  p <- p +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    facets +
    scale_x_continuous(breaks = c(20, 40, 60, 100))
  if (!is.null(expand_y)) p <- p + expand_limits(y = expand_y)
  p +
    labs(x = "Number of treated subjects", y = y_label, color = "Method",
         linetype = "Method") +
    plot_theme +
    method_scales +
    theme(legend.position = "bottom")
}

type1_data <- result_summary %>% filter(trt_eff == 0, method != "Oracle")

specs <- list(
  rmse = list(dat = result_summary, y = "rmse", label = "RMSE"),
  bias = list(dat = result_summary, y = "mean_bias", label = "Mean bias", ref = 0),
  median_bias = list(dat = result_summary, y = "median_bias", label = "Median bias", ref = 0),
  percent_bias = list(dat = result_summary %>% filter(!is.na(pct_bias)), y = "pct_bias",
                      label = "Percent bias (%)", ref = 0),
  coverage = list(dat = result_summary, y = "coverage", label = "95% CI coverage",
                  ref = 0.95, expand = 1),
  type1 = list(dat = type1_data, y = "type1_error", label = "Type I error", ref = 0.05,
               expand = 0, facets = facet_wrap(~ imbalance, nrow = 1)),
  se = list(dat = result_summary, y = "se_sd_ratio",
            label = "Average estimated SE / empirical SD", ref = 1, drop_oracle = TRUE),
  avg_se = list(dat = result_summary, y = "avg_se", label = "Average estimated standard error",
                drop_oracle = TRUE),
  failures = list(dat = result_summary, y = "failure_pct", label = "Failure rate (%)")
)

for (nm in names(specs)) {
  s <- specs[[nm]]
  for (scenario in c("Linear", "Nonlinear")) {
    p <- make_plot(
      s$dat, s$y, s$label, reference = s$ref, scenario = scenario,
      drop_oracle = isTRUE(s$drop_oracle), expand_y = s$expand,
      facets = if (is.null(s$facets)) facet_grid(effect ~ imbalance) else s$facets
    )
    ggsave(file.path(output_dir, sprintf("simulation_%s_%s.pdf", nm, tolower(scenario))),
           p, width = 12, height = 8, units = "in")
  }
}

write.csv(result_summary %>%
            mutate(across(where(is.numeric) & !any_of(c("n1", "n0", "diff_val", "trt_eff",
                                                        "n_success", "n_total", "n_ci")),
                          ~ round(.x, 3))),
          file.path(output_dir, "simulation_summary.csv"), row.names = FALSE, na = "")

cat("Wrote manuscript-style figures to ", output_dir, "\n", sep = "")
