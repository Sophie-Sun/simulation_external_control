# Publication Release Checklist

This checklist is general guidance for a statistical simulation code supplement
to Statistics in Biopharmaceutical Research (SBR), assuming that is the intended
journal. It is not a verified statement of the journal's current submission
requirements. Confirm the journal's current instructions for authors and the
applicable data/code-sharing policy before submission.

## Recommended Contents

- A README stating the scientific purpose, script roles, simulated-data schema,
  design, seeds, methods, hyperparameter selection, failure handling, and exact
  commands for reproducing manuscript outputs.
- The four raw final-result batches, readable CSV summaries, manuscript figures,
  and tuning evidence. Retain raw estimates even when excluded from an analysis.
- A tested package-version lock and original-run environment record, if recoverable.
  The current validation session is useful but is not historical provenance.
- A tagged, immutable release deposited in a suitable archival repository such
  as Zenodo, with a permanent URL/DOI linked from the manuscript.
- An approved license, named maintainers/contact information, and citation
  metadata matching the final authors, title, release version, and DOI.
- A clear data/code availability statement and any access restrictions.
- A reproducibility check and documented computing requirements. If cluster
  execution is required, supply the scheduler template or a tested local route.

## Scientific Release Checks

- Explain why the final fixed xgboost configuration differs from the best
  combined-loss configuration in the supplied tuning report.
- Explicitly disclose the DML `abs(est) > 100` rule, the six removed estimates,
  its timing/rationale, and how failures enter the denominator. Include unfiltered
  sensitivity results so readers can assess its impact.
- Confirm that the manuscript accurately states the original propensity bounds
  and does not describe the later 0.01-bound configuration as the selected run.
- Report estimate and confidence-interval availability separately; coverage and
  type I error here are conditional on an available interval.
- Consider adding Monte Carlo standard errors for reported performance metrics.
  They are not currently calculated by the publication pipeline.
- Check that manuscript figures/tables match the retained outputs and that all
  comparisons use the intended scenario grid and methods.
- Recover the original run date, Git revision, tuning invocation, package versions,
  and scheduler setup where possible. Mark unrecoverable fields as unknown.

## Reported DaVinci Environment

The user supplied a DaVinci `sessionInfo()` snapshot on 2026-11-01, retained in
[reports/reproducibility/davinci_session_info.txt](../reports/reproducibility/davinci_session_info.txt).
It reports R 4.5.1 on Red Hat Enterprise Linux 9.5, xgboost 1.7.11.1,
tmle 2.1.1, SuperLearner 2.0-29, glmnet 4.1-10, DoubleML 1.0.1,
mlr3 0.23.0, and clustermq 0.9.9, with the other loaded simulation packages.
This is separate from the local analysis-validation record, which uses different package versions.
Confirm that the reported session matches the original final run before using
it as historical provenance in the manuscript.

Cobalt 4.6.1 (build date 2025-08-20), used by the balance diagnostics, was
confirmed by separately supplied package-loading output on the same date.
The development build mlr3extralearners 1.0.0-9000 still needs an exact source
revision; a version label alone does not uniquely identify that build.
To complete the cluster record, run the following in the same library environment
as the simulation workers and retain the output with the release:

```r
packages <- c("DoubleML", "mlr3", "mlr3learners", "mlr3tuning",
              "mlr3pipelines", "mlr3extralearners", "clustermq", "CBPS",
              "cobalt", "paradox", "lgr", "bbotk")
for (package in packages) {
  location <- find.package(package, quiet = TRUE)
  if (length(location)) {
    cat(package, as.character(packageVersion(package)), location, "\n")
  } else {
    cat(package, "NOT FOUND in this session's library paths\n")
  }
}
.libPaths()
packageDescription("mlr3extralearners")[c("Version", "RemoteType", "RemoteRepo",
                                        "RemoteRef", "RemoteSha", "GithubSHA1")]
sessionInfo()
```

## Release Hygiene

- Obtain organizational approval for public code release and license selection.
- Review `src/src_1sub/` independently; it was preserved unchanged, not audited.
- Exclude local installed packages, exploratory archives, OS metadata, logs,
  credentials, and any confidential data from the publication distribution.
- Review the Git index and history, not only the working directory. Ignoring an
  archive folder does not erase previously tracked files. Keep the existing
  repository URL cited in the manuscript and use ordinary commits to remove
  legacy files from its current version. Review history for confidential content;
  ordinary exploratory code can remain in history. Do not rewrite history just
  for tidiness. Tag the reviewed publication commit for an immutable reference.
- Run `Rscript tools/check_publication.R` from a fresh release checkout and record
  the environment with `Rscript tools/record_environment.R`.

## Availability Statement Template

Complete the bracketed fields after the repository has been approved and released:

> The R code and simulated replicate-level results supporting the simulation
> analyses in this article are available at [permanent repository URL or DOI],
> release [version]. The repository includes the data-generating functions,
> estimator implementations, xgboost hyperparameter-evaluation code, and scripts
> to reproduce the simulation summaries and figures from the supplied results.
> The README documents software requirements, random seeds, and failure-handling
> rules. The supplied simulation results contain no patient-level data.

The accompanying methods or supplement should separately disclose the DML
exclusion rule and unfiltered sensitivity analysis. Do not claim exact full-run
reproducibility until simulation regeneration has been tested in a documented
environment. Add a patient-data access statement separately if the article also
includes a real-data analysis; this repository description does not cover it.