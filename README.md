# stressTestR

Reproducible computational stress tests for empirical findings, including network
analysis. MIT licensed, GitHub-only, with no CRAN submission or paid services.

**Status: 0.1.0, research software.** Forward perturbation is implemented. Latent
reconstruction and generally identified causal corrections are research extensions,
not capabilities claimed by this release. Read [METHODS.md](METHODS.md) before
interpreting results. Nothing here establishes causal identification.

## Install

```r
install.packages("remotes") # once, if needed
remotes::install_github("jfedgerton/stressTestR")
library(stressTestR)
# Optional integrations:
install.packages(c("igraph", "fixest"))
```

The runtime uses base/recommended R libraries. igraph and fixest are optional;
no GitHub token is needed to install the public repository. R >= 4.1 is required.

## Measurement-error sweep

```r
set.seed(123)
d <- data.frame(x = rnorm(200), group = rep(0:1, 100))
d$y <- 1 + 2 * d$x + rnorm(200)
s <- stress_test(
  data = d,
  grid = parameter_grid(error_sd = c(0, .25, .5, 1)),
  estimator = lm_estimator(y ~ x + group, term = "x"),
  perturb = function(d, p) measurement_error(d, "x", sd = p$error_sd),
  replications = 50, seed = 123, workers = 1,
  assumptions = "Additional independent additive normal exposure error"
)
summary(s)
plot(s, "error_sd")
tipping_points(s, "error_sd", criterion = "significance", probability = .5)
saveRDS(s, "measurement-sweep.rds")
```

Summaries count errors and report simulation quantiles, sign retention,
significance fractions (including `significant_same_sign`) and Monte Carlo standard errors. Quantiles describe the
perturbation distribution; they are not confidence intervals. Inspect
`s$results$.error` and `.warnings`, especially when failure rates vary by scenario.

## Joint biases and explicit omitted-variable assumptions

```r
joint <- joint_bias(
  function(d, p) omitted_confounding(d, "x", "y", rho = p$rho, beta = p$beta,
    assumptions = "Linear latent outcome process; U correlated with exposure"),
  function(d, p) measurement_error(d, "x", sd = p$error_sd),
  function(d, p) selection_bias(d, function(z) plogis(2 + .3 * z$y))
)
j <- stress_test(d,
  parameter_grid(rho = c(0, .3), beta = c(0, .5), error_sd = c(0, .5)),
  lm_estimator(y ~ x + group, "x"), joint, replications = 20,
  assumptions = "Hypothetical outcome contamination, then measurement and selection")
summary(j)
tipping_points(j, "error_sd") # separate slice per rho/beta combination
```

Omitted confounding here generates one or more U and adds U * beta to Y. It
simulates a specified outcome process; it does not remove or identify confounding
already present in observed data. “Differential” measurement error is only an
additive user-supplied shift, such as group * delta. Multiple rho/beta values generate multiple U.
Mechanisms execute in order and need not commute. Report that order.

## Network sweeps: always recompute statistics

```r
library(igraph)
g <- make_ring(40)
n <- stress_test(g, parameter_grid(edge_loss = c(0, .1, .2, .4)),
  estimator = network_estimator(function(g) mean(degree(g))),
  perturb = function(g, p) network_perturb(g, "drop_edges", rate = p$edge_loss),
  replications = 30, workers = 2, packages = "igraph")
summary(n)
plot(n, "edge_loss")
```

Use `scores = degree(g)` for degree-dependent node deletion, or per-edge
scores computed from endpoint communities for structured tie deletion. Mechanisms
include `drop_edges`, `add_edges`, `drop_nodes`, `weights` and `rewire`. False-edge
rate applies to absent dyads. Rewiring counts attempts; weights can become negative.
Weighted `add_edges` requires `new_weight`, a finite scalar or a function(k)
returning k finite weights; the function is called for each batch of added edges.
Rewired edges can lose their attributes, including weights; no weight-carrying
rule is applied. See `?network_perturb` for semantics and computational limits.

For downstream regression, calculate centrality inside the estimator, join it to
your covariates by vertex **name**, then refit the model. Do not reuse centrality
from the original network or assume vertex row positions survive node removal.
`network_spillover()` supports assumed mean-neighbor exposure outcome shifts.
For named vertices, supply `id = "actor_id"` to match a unique data column to
vertex names; the identity sets must match exactly. Unnamed graphs use row order.
Custom callbacks can operate on event tables or lists of multiplex graphs.

## Custom estimators, fixest, timing and dependence

Callbacks use `perturb(data, params)` and `estimator(data)`. An estimator returns
one finite number, a named numeric vector, or a one-row data frame with `estimate`
and optional `std.error`, `p.value`, `conf.low`, `conf.high`. Extract model results
explicitly; p values are never inferred from a scalar estimate.

```r
fixest_estimator <- function(d) {
  m <- fixest::feols(y ~ x + group, data = d)
  c(estimate = unname(coef(m)["x"]),
    std.error = unname(fixest::se(m)["x"]),
    p.value = unname(fixest::pvalue(m)["x"]))
}
# Pass fixest_estimator as estimator= in stress_test().

panel <- data.frame(time = rep(1:5, 2), onset = rep(c(3, Inf), each = 5))
timing_error(panel, "time", "onset", shift = rep(c(1, 0), each = 5))

# AR(1) temporal errors; a spatial/relational correlation matrix also works.
correlation <- .7 ^ abs(outer(seq_len(nrow(d)), seq_len(nrow(d)), "-"))
ar <- stress_test(d, parameter_grid(error_sd = c(0, .3)),
  lm_estimator(y ~ x + group, "x"),
  function(d, p) measurement_error(d, "x", sd = p$error_sd,
    noise = function(n) structured_noise(n, correlation)),
  replications = 10, workers = 2, export = "correlation")
```

## Parallelism, saving and plotting

Set `workers = 2` for cross-platform local PSOCK execution; seed 123 is the default.
The same task streams are used sequentially and in parallel. Callbacks must use
R's RNG and avoid external mutable state. Supply `export = c("object_name")`
for globals such as correlation matrices and helper functions, and
`packages = c("igraph")` for packages whose unqualified functions callbacks use.
Objects are exported from the environment calling `stress_test()`; dependencies
are not auto-discovered. stressTestR is always attached on workers, and all
requested packages must be installed in worker libraries. An identical error
in every task produces an explicit warning. On ROAR or other clusters, use the allocated worker count inside a
scheduler job; stressTestR does not submit jobs or allocate nodes.

Results include the grid, reference estimate, full task RNG streams, callbacks,
configuration (including fixed RNG kinds), full `baseline_record` and session information. Save input data and dependency versions
separately. Timing fields can vary between runs. Changing task order or replication
count changes later stream assignment. A stochastic baseline is only one draw;
supply `baseline=` explicitly if a fixed scientific reference is needed. It may
be a scalar or a full estimate record with p value, SE and confidence limits.

`plot(s, "parameter")` draws a mean curve. `plot(s, "parameter1", "parameter2")`
draws a heatmap for a complete two-dimensional grid. Additional varying dimensions
must first be subset explicitly in both grid and result records, preserving scenario
mapping; for complex faceting, use `summary(s)` with your preferred plotting library.

Tipping points are the first **tested** numeric value meeting the chosen fraction
of reversals, significance losses, or absolute changes (`criterion="change"`,
`change=...`, strictly positive). `criterion="significance_same_sign"` detects
loss of significance or loss of the baseline direction. Significance criteria
warn when the stored baseline was already nonsignificant. `sustained` indicates
whether the criterion also holds at every larger tested value; it is diagnostic
and does not change the first-hit search. They search slices independently; NA means no observed crossing
with adequate usable results. They are not continuous/global optimization results. Missing grid values,
duplicate rows and parameter names reserved for task/summary columns (for example
`sd`, `mean`, `n`, `failed`) are rejected. Use names such as `error_sd` instead.
Measurement error preserves existing NA values, drawing one noise value for each
nonmissing entry; a custom covariance must match that observed subset.

## Development and collaboration

See [AGENTS.md](AGENTS.md), [CLAUDE.md](CLAUDE.md), [ROADMAP.md](ROADMAP.md),
[METHODS.md](METHODS.md) and [CHANGELOG.md](CHANGELOG.md). Worked executable
examples are in `inst/examples/`. The CI checks current R on Linux, macOS and Windows plus R 4.1 on Linux,
including real two-worker reproducibility tests. Use an installed development
build when testing PSOCK: worker processes cannot see pkgload-only namespaces.

Name checks on 2026-12-03 found no exact stressTestR repository in GitHub search
and no case-insensitive exact match in the current CRAN PACKAGES index. This is
an availability check, not a trademark clearance or reservation outside this repo.
