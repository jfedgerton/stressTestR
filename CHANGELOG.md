# Changelog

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
