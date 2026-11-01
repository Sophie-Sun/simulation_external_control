# External-Control Simulation Study

R code and simulated result files for comparing estimators of the average
treatment effect in the treated (ATT) when a treated cohort is compared with
external controls. The selected manuscript analysis is
[reports/xgb_final_preview_no_dml_outlier](reports/xgb_final_preview_no_dml_outlier).
The directory name is retained for provenance; it identifies the original
`xgb_final` simulation with extreme DML estimates counted as failures.

This repository supports two workflows: reproduce summaries and figures from
the supplied results, or regenerate simulation results and tune xgboost.
The first workflow has been verified locally. Full simulation regeneration
requires additional packages and computing resources and has not been verified
as part of the repository cleanup.

## Quick Start

Use R and run commands from the repository root. RStudio users can open
[simulation_external_control.Rproj](simulation_external_control.Rproj).
The validated analysis environment is R 4.5.1 with dplyr 1.2.1 and ggplot2 4.0.2;
this is not a record of the original simulation environment.

The user-reported DaVinci environment is R 4.5.1 on Red Hat Enterprise Linux
9.5 (x86_64), with xgboost 1.7.11.1, tmle 2.1.1, SuperLearner 2.0-29,
glmnet 4.1-10, dplyr 1.1.4, and ggplot2 3.5.2. The supplied
[session snapshot](reports/reproducibility/davinci_session_info.txt) records
additional versions, BLAS/LAPACK, locale, and time zone, including DoubleML 1.0.1,
mlr3 0.23.0, mlr3learners 0.10.0, mlr3tuning 1.3.0, mlr3pipelines 0.7.2,
mlr3extralearners 1.0.0-9000, clustermq 0.9.9, CBPS 0.23, and cobalt 4.6.1
(build date 2025-08-20, supplied separately). Record the exact source revision of the development build of
mlr3extralearners as well as the worker library paths. Confirm whether this
snapshot also describes the original final simulation and tuning runs.

```sh
Rscript tools/install_packages.R analysis
Rscript tools/check_publication.R
```

The check uses temporary output directories, compares regenerated CSVs against
the supplied reports, checks the six DML exclusions and 504 summary rows, and
generates 18 nonempty figure PDFs. It does not test pixel-level figure equality
or rerun the estimators.

To write summaries and figures into the existing report directory:

```sh
Rscript src/summarize_xgb_final.R
Rscript src/plot_paper_xgb_final.R
```

These commands overwrite generated reports, but do not modify the raw RDS data.
For a separate output directory:

```sh
Rscript src/summarize_xgb_final.R xgb_final exclude_dml_extreme reports/reproduced_final
Rscript src/plot_paper_xgb_final.R reports/reproduced_final
```

## Code Guide

| File | Role |
| --- | --- |
| [src/generate_X_dist.R](src/generate_X_dist.R) | Generates correlated observed covariates using latent factors, including population imbalance induced by a latent shift. Contains the covariate distributions and transformations. |
| [src/generate_data.R](src/generate_data.R) | Combines covariates, treatment indicators, prognostic functions, treatment effects, and Gaussian outcome noise; records the true ATT. |
| [src/funs_method.R](src/funs_method.R) | Implements estimator wrappers, learner libraries, propensity-score clipping, bootstrap inference, balance diagnostics, and `one_sim()`, which executes one design cell and seed. |
| [src/run_sim_clustermq_xgb_final.R](src/run_sim_clustermq_xgb_final.R) | Defines the final simulation grid, exports functions to clustermq workers, and saves batches of replicate-level results. |
| [src/tune_xgb_hyperparameters.R](src/tune_xgb_hyperparameters.R) | Evaluates a fixed xgboost grid on independently simulated training and test data; writes nuisance-model loss rankings and tuning plots. |
| [src/summarize_xgb_final.R](src/summarize_xgb_final.R) | Reads the four final batches, audits extreme DML estimates, applies the selected exclusion rule, and computes performance summaries and a paired TMLE-library comparison. |
| [src/plot_paper_xgb_final.R](src/plot_paper_xgb_final.R) | Produces manuscript-style figures and a rounded summary, showing the primary TMLE library and excluding the secondary TMLE variant from paper figures. |
| [tools/install_packages.R](tools/install_packages.R) | Checks and installs missing analysis or simulation dependencies from CRAN. This is not a historical version lock. |
| [tools/check_publication.R](tools/check_publication.R) | Runs the focused reproduction check without overwriting publication reports. |
| [tools/record_environment.R](tools/record_environment.R) | Records the current analysis environment and input-file checksums; does not infer historical package versions. |

[src/src_1sub](src/src_1sub) is retained unchanged as an additional code resource;
it is not invoked by the selected final pipeline and was not validated here.
Exploratory checks and earlier drivers are archived outside this repository in
the sibling `simulation_external_control_archive/explore_code/` and `old_code/`
folders. They are not part of the supported publication workflow.

## Simulation Design

- Two prognostic scenarios: linear and nonlinear in `X2`.
- Treated cohort sizes: 20, 40, 60, and 100; external controls: twice the treated size.
- Latent imbalance values: 0, 1, and 2, applied to the first latent factor.
- Homogeneous treatment effects: 0, 0.5, and 1; the true ATT equals the specified effect.
- Thirty observed covariates, three latent factors, latent correlation 0.30,
  and loading vector `(0.5, 0.6, 0.7, 0.5, 0.6, 0.7)`.
- Outcome model: prognostic function plus treatment effect and independent
  standard-normal noise.
- Linear prognostic function: `(X1 == 'N') + 0.8*X2 + 0.5*X3 + 0.6*X4 + 0.5*X9`.
- Nonlinear prognostic function: `(X1 == 'N') + 0.7*log(X2) + 0.5*X3 + 0.6*X4 + 0.5*X9`.
- Five hundred attempted replications per design cell; two batches, seeds 1-250
  and 251-500, for each outcome scenario. There are 72 design cells in total.
- `one_sim()` sets the replicate RNG seed to `12345 + seed`; the clustermq
  submission seed is 2025. The same replicate seeds are reused across design cells.
- DML uses three cross-fitting folds and five-fold internal learner resampling;
  TMLE uses five-fold Q and g cross-validation. The default bootstrap count is 100.

The retained methods are DML, TMLE, AIPW, G-computation, propensity-score weighting
(PSW), and an oracle benchmark. The raw simulations include a second TMLE variant
without xgboost in the propensity library, retained for sensitivity comparisons.
DML uses an mlr3 stack of rpart, cross-validated glmnet, and xgboost;
the primary SuperLearner library is `SL.glmnet`, `SL.xgb`, and `SL.rpart`.
Consult the estimator wrappers for method-specific inference details.

## Hyperparameter Selection

```sh
Rscript tools/install_packages.R simulation
Rscript src/tune_xgb_hyperparameters.R 20 8
```

The tuning script uses independently simulated data, a training fraction of 0.8,
a test set with 2,000 treated subjects and twice as many controls, and seed offset
900000. It evaluates outcome-model MSE against the true conditional mean and
propensity-model test log loss, with cv.glmnet as a reference. Configurations are
ranked by relative losses averaged with equal weight across design cells.
The defaults specify 20 training replications; the supplied reports do not
establish the original command or software environment.

The grid comprises depths 1-4, learning rates 0.01/0.05/0.1/0.3,
minimum child weights 1/5/10, subsampling fractions 0.8/1, and iteration
checkpoints 25/50/100/200/500/1000. Results are retained in
[reports/xgb_tuning](reports/xgb_tuning).

**Selection provenance needs confirmation before publication.** The final code
uses `nrounds=200`, `max_depth=1`, `eta=0.05`, `min_child_weight=5`, and
`subsample=0.8`. The tuning report's best combined-loss row instead has
`nrounds=1000` and `eta=0.01`, with the same depth, child weight, and subsampling.
The report alone does not establish why the final configuration was chosen.
Document that rationale; do not describe the final setting as the grid optimum
without supporting evidence. Keep `SL.xgb()` and `define_leaner()` synchronized.

## Regenerating Simulations

The driver defaults to an LSF cluster with 200 workers. The submitting process
must remain alive; workers need the same R packages and access to the project.
Logs are written below `logs/`. Site-specific clustermq templates and LSF access
are required. `CLUSTERMQ_SCHEDULER` can select another supported scheduler, but
non-LSF execution has not been tested and may require adapting template options.

```sh
Rscript tools/install_packages.R simulation
Rscript src/run_sim_clustermq_xgb_final.R linear 1 250 200
Rscript src/run_sim_clustermq_xgb_final.R linear 251 500 200
Rscript src/run_sim_clustermq_xgb_final.R nonlinear 1 250 200
Rscript src/run_sim_clustermq_xgb_final.R nonlinear 251 500 200
```

The driver refuses to overwrite supplied result files. Run regeneration in a
separate checkout without the supplied RDS files. A single-seed smoke run still
evaluates 36 design cells and can be expensive. A reliable runtime estimate is
not available.

Packages are loaded from the project's optional `rlib/` and the standard R
libraries. Set `SIM_R_LIB` to use another project library on cluster workers.
Do not publish installed package binaries. For exact simulation reproduction,
recover the original package versions and create a tested dependency lock;
installing current CRAN versions is not equivalent.

The default `xgb_final` setting bounds DML and TMLE propensities at 1e-12 and
1-1e-12, with no additional bound for AIPW or PSW. Passing `xgb_final_ps01` as
the fifth driver argument enables a common 0.01/0.99 bound as a separate
sensitivity run. It is not the source of the selected manuscript results.

## Results and Failure Handling

Only four raw result files are required, all under [data/xgb_final](data/xgb_final):
linear/nonlinear scenarios, each with batch starts 1 and 251. Each RDS contains
a list of job results. Successful data frames hold method identifiers, estimates,
standard errors, confidence limits, true ATT, design settings, seeds, and balance
diagnostics; failed jobs and method-specific errors remain in the raw files.

The selected summarizer removes only DML rows with nonmissing `abs(est) > 100`.
Six such rows are recorded in
[dml_extreme_estimates.csv](reports/xgb_final_preview_no_dml_outlier/dml_extreme_estimates.csv).
Their exclusion increases the reported failure rate, rather than reducing the
500 attempted-replication denominator. Non-data-frame failed jobs are omitted
from row binding and likewise count against that denominator. The four batches
contain 6, 14, 3, and 16 non-data-frame job failures respectively.

Bias and RMSE use available estimates. Coverage and null rejection use available
confidence intervals; they are conditional on interval availability, not all
500 attempted replications. `n_success`, `n_ci`, `n_total`, and `failure_pct`
make these denominators visible. Oracle interval coverage is not reported.
The summary also includes median bias, percent bias for nonzero effects,
empirical SD, average SE, and the average-SE/empirical-SD ratio.

Preserve the unfiltered raw data and report the exclusion rule explicitly.
The cutoff should not be presented as prespecified unless that is documented.
Generate an unfiltered sensitivity analysis with:

```sh
Rscript src/summarize_xgb_final.R xgb_final include_dml_extreme
Rscript src/plot_paper_xgb_final.R reports/xgb_final
```

The optional `compare_previous` fourth summarizer argument requires the two
archived `xgb_1008` files restored to `data/`. Historical-comparison CSVs are not
needed for the manuscript figures and are archived outside this repository.

## Publication Materials

See [docs/PUBLICATION.md](docs/PUBLICATION.md) for recommended release materials
and a code-availability statement template. See
[reports/run_manifest.yml](reports/run_manifest.yml) for verified analysis settings
and remaining provenance gaps. Run `Rscript tools/record_environment.R` to refresh
the current validation environment and input checksums.

Before public release, resolve the hyperparameter rationale, historical software
versions, outlier-rule disclosure, license/organizational approval, and a permanent
release URL or DOI. No license or paper citation has been invented here.
No patient-level data are included in the four supplied simulation result files;
review the complete release, especially `src/src_1sub/`, for confidential content.

The sibling `simulation_external_control_archive/` contains older data, reports,
and code without deletion, plus a local backup made before the cleanup.
The existing remote repository URL is retained. Ordinary cleanup commits remove
legacy files from the current version without rewriting Git history; older
versions remain accessible. Review and tag the publication version containing
the documented supported workflow and the retained `src/src_1sub/` resource.