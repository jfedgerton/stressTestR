# Changelog

## Unreleased — Claude audit fixes (local review branch)

- H1: Added explicit export/packages worker setup, always attached stressTestR,
  and warned when all tasks fail with the same message. Added callr subprocess
  tests with global-environment callbacks and real PSOCK workers.
- H2: Rejected parameter names colliding with summary fields, renamed the sd
  example to error_sd, and made plot coordinates come from the stored grid.
- M1: Added significant_same_sign summaries and significance_same_sign tipping.
- M3: Stored full baseline_record alongside the scalar baseline; allowed explicit
  baseline records and warned for significance tipping from a nonsignificant reference.
- M5: Rejected missing grid values and duplicate scenario rows.
- M6: Fixed all three RNG kinds to L'Ecuyer-CMRG/Inversion/Rejection, stored them
  in config and retained restoration of caller kinds and seed.
- M7: Documented igraph rewiring attribute loss, including missing weights, and
  tested agreement with igraph. No weight-carrying behavior was added.
- M8: Required explicit new_weight for weighted edge addition, validated finite
  scalar/function output and retained existing weights.
- M10: Added id-based spillover alignment for named vertices, preserving data row
  order and rejecting missing, duplicate or mismatched identities.
- M11: Preserved NA values during measurement perturbation; noise is drawn only
  for nonmissing entries and full-row shifts are subset accordingly.
- M12: Added sustained diagnostics for larger tested values without changing the
  first-hit search. Unknown later results yield NA unless a known reversion occurs.
- L1: Required an explicit strictly positive change threshold.
- L2: Required exactly one finite custom noise draw per nonmissing value.
- L3: Returned NA and warned for directional summaries with a baseline at null.
- L4: Coerced all-NA logical estimator fields to numeric NA and rejected infinite
  or reversed confidence bounds.
- L5: Rejected nonzero rate for the weights mechanism instead of ignoring it.
- L12: Added an R 4.1 Linux CI job, a test sourcing the shipped worked example,
  and a metadata regression check. Regenerated documentation with roxygen2 8.1.1;
  its canonical Config/roxygen2/version field already matched this version.
- Corrected parallel dependency instructions, additive differential-error wording
  and claims about the thin network wrapper and downstream refitting.
- Left H3, M2, M4, M9 and optional L7–L11 changes untouched pending user decisions.

## 0.1.0 — 2026-12-03

Initial GitHub-only release under MIT license.

- Added a callback-based Cartesian sweep engine, default seed 123, independent
  task streams, restored caller RNG, PSOCK execution, error/warning records,
  task timings, saved configuration and session information.
- Added additive measurement error, explicit multiple-latent outcome scenarios,
  nonrandom selection/missingness, treatment timing, ordered joint mechanisms,
  covariance-structured noise and network spillover scenarios.
- Added igraph edge/node/weight/rewiring mechanisms and statistic callbacks.
- Added lm extraction, custom/fixest examples, scenario robustness summaries,
  Monte Carlo errors, mean curves, heatmaps and observed grid tipping points.
- Added statistical limitations, collaboration instructions, executable examples,
  regression tests and a three-platform R check workflow.
- Kept inverse reconstruction, identified causal adjustments and continuous
  optimization explicitly outside the implemented release scope.

- Fixed the Windows CI install step to use bash, avoiding the PowerShell `R`
  history alias. Added cancellation of superseded workflow runs.
