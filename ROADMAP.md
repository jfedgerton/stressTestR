# Roadmap

## Implemented in 0.1.0

- Cartesian sweeps; custom estimator and perturbation callbacks; seed 123;
  independent per-task RNG streams; local cross-platform PSOCK execution.
- Random and systematic measurement error plus user-supplied additive differential shifts; explicit multi-latent
  omitted-variable outcome DGP; selection/missingness; onset shifts and status flips.
- Ordered joint biases; specified covariance noise for temporal/spatial/relational
  dependence; network spillover scenarios.
- igraph edge deletion/addition, node deletion, weight error and degree-preserving
  rewiring; score-weighted deletion; a thin statistic-callback wrapper. Downstream statistic recomputation and
  model refitting are the user's responsibility.
- Scenario summaries, Monte Carlo error, curve/heatmap plots and discrete tipping
  points along each slice of a joint grid. Saved configuration/streams/session.
- MIT licensing, documentation, regression tests and cross-platform CI.

## Research extensions, not claimed as implemented

- Identified causal sensitivity bounds, partial-R2 calibration and benchmarking
  against observed covariates using validated external methods.
- Latent reconstruction under explicit likelihood/prior models, with validation
  of nonidentification and posterior predictive checks.
- Continuous or adaptive threshold optimization; uncertainty-aware search and
  monotonicity diagnostics. Current tipping points only search tested grid values.
- Turnkey multiplex-correlated errors, dynamic edge-event date models and latent
  homophily generative models. Custom callbacks can operate on lists of graphs or
  event tables today, but no validated built-in model for these processes is claimed.
- Sparse large-network false-edge sampling, distributed scheduler adapters,
  resumable task storage, and estimator-specific adapters beyond lm.

Add methods only after specifying their estimand, assumptions, calibration and
validation. Existing causal sensitivity packages should be integrated with proper
attribution rather than rebranded as new methodology.
