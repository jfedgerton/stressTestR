# Methods and interpretation

## Three different questions

A **forward stress test** draws D* = T(D, theta, epsilon) from an analyst-specified
perturbation and recomputes an estimator h(D*). It measures sensitivity to that
transformation. It does not establish that theta describes actual error in D.
Deleting observed network edges studies further degradation. Adding assumed
false or missing ties studies a specified alternative graph, without recovering
its truth.

**Inverse reconstruction** would model latent data D_true conditional on D and
an observation model, typically also requiring priors or external validation.
stressTestR does not supply such a model. A custom callback may implement one,
but attaching the callback does not validate or identify it.

**Identified causal sensitivity** requires an estimand, causal identification
assumptions and a justified mapping from sensitivity parameters to adjusted
estimates or bounds. This package supplies computational infrastructure, not a
generic identified causal adjustment. Statistical significance, sign retention
and simulation stability cannot establish causality.

## Reproducibility

A master seed (123 by default) initializes L'Ecuyer-CMRG. The baseline uses the
initial stream, and task i uses the i-th nextRNGStream. Tasks are ordered by
scenario, then replication. Each task receives its entire stream before both
perturbation and estimation. Sequential and PSOCK results match for pure
callbacks using R's RNG, regardless of worker count. The caller's RNG kind and
state are restored, including baseline failure. Modifying the grid/order changes
task assignment; changing replication count changes later scenarios' streams.

External RNGs, native multi-threaded numerics, filesystem side effects and remote
services may break determinism. Callbacks must not mutate reference objects or
external state; use copy-on-modify data frames/igraph graphs or clone custom
objects. PSOCK workers need installed callback dependencies. saveRDS preserves
configuration, callbacks, streams and session metadata, but not the source data;
archive the input and dependency versions separately. Closures may capture data,
so review saved objects before sharing. Timing is diagnostic, not reproducible.

## Tabular mechanisms

Measurement error is X* = X + shift_i + differential_i + sd * e_i. Default e_i
is independent N(0,1). Supply standardized correlated e for dependence; the code
does not rescale custom draws. This additive model can produce invalid values
for bounded variables. Use custom misclassification or transformed-scale models
when appropriate. Zero variance and shift preserve values, though RNG is consumed.

Omitted-variable scenarios generate U_j = rho_j * Z_X + sqrt(1-rho_j^2) * E_j,
where Z_X is the sample-standardized exposure and default residual E_j are
independent N(0,1). Outcome becomes Y* = Y + sum_j beta_j U_j. rho is a target
population correlation, not an exact sample correlation. Multiple latent
variables share exposure dependence, with approximate correlation rho_j rho_k.
This is a hypothetical additive outcome process, not a reconstruction of original
confounders. Because observed Y already includes existing mechanisms, a proposed
scenario can double-count effects. The assumed process must be stated explicitly.

For one latent variable and unadjusted linear regression, the expected incremental
slope conditional on X is beta * rho / sd(X), since Cov(X,U)/Var(X) = rho/sd(X).
Tests recover the deterministic rho=1 case. This relationship does not automatically
extend to adjusted/nonlinear estimators. No exogeneity or causal interpretation of
beta is inferred. keep_latent allows oracle comparisons with an adjusted estimator.

Selection includes row i independently with specified probability p_i. A callback
may set p_i = plogis(linear predictor) for nonrandom inclusion. Alternatively,
selected columns are set missing for excluded rows. No inverse weighting,
imputation or missing-data identification is performed; complete-case estimation
can target a different population.

Timing shifts onset by analyst-specified time units and recomputes 1(time >= onset),
then independently flips status with the specified probability. Infinite onset
represents never-treated units. In panels, repeat the same onset shift over rows
of a unit to maintain coherent adoption; independent row flips can violate
absorbing treatment. This is not a complete event-study or DiD identification model.

Joint mechanisms compose left to right, so order matters. Correlated normal noise
uses the eigendecomposition of an explicitly provided positive semidefinite
correlation matrix. Tiny negative eigenvalues (numerical tolerance 1e-8) are
truncated. Dense decomposition costs O(n^3); it is not a covariance estimator.
Temporal AR(1), spatial distance or relational covariance matrices must be
specified and justified by the analyst.

## Network mechanisms

Simple directed or undirected igraph graphs are supported; loops and parallel
edges are rejected. Edge/node deletion uses Bernoulli probabilities, optionally
p_i = min(1, rate * score_i / mean(score)). Scores can encode prominence, community
or observation times. Clipping means expected deletion fraction need not equal
rate. Zero scores protect entries. Deleting nodes changes the estimand population.

False-edge addition samples every currently absent eligible dyad independently
with probability rate; rate is not a fraction of existing edges. Runtime is
quadratic in vertex count, despite avoiding a dense adjacency allocation. New
edge attributes are missing; downstream weighted models must explicitly decide
how to handle them. Weight errors are additive and can be negative; algorithms
requiring positive weights need an appropriate custom transformation. Rewiring
requests ceil(rate * edge_count) degree-preserving attempts; failed attempts need
not change the graph. Names and existing attributes survive graph operations
where supported by igraph.

The estimator always operates on the perturbed graph: recompute centralities,
communities, connectedness and downstream models inside it. Match vertex names
to tabular records after node deletion; original row positions are not stable.
Network spillover adds strength * mean_neighbor_exposure to outcome, with zero
for isolates. Rows must match vertex order; direction is explicit. This is an
assumed interference process, not a causal spillover estimator. Multiplex,
homophily and dynamic-network models require explicit custom callbacks.

## Summaries and thresholds

Successful-task means, SDs and 2.5/97.5 percentiles describe the simulated
perturbation distribution. Percentiles are not sampling confidence intervals.
MCSE(mean) = SD/sqrt(m); MCSE(proportion) = sqrt(p(1-p)/m). These quantify Monte
Carlo error under independent task streams, not uncertainty in the empirical
DGP. Boundary MCSE of zero does not establish zero uncertainty. Baseline is a
single reference fit, not a resampled estimate.

Sign retention compares signs relative to a specified null. Sign tipping includes
reaching the null or crossing it. Significance loss uses supplied p >= alpha;
no p values are fabricated for scalar estimates. Missing p values have their own
denominator. Failed tasks are counted and excluded from numerical summaries;
nonrandom failure can materially bias apparent robustness and must be examined.

Tipping points scan numeric parameter values in ascending order separately for
each combination of other parameters. They return the first tested scenario
where the requested fraction meets the criterion, subject to min_success. They
do not interpolate, assume monotonicity, optimize a multidimensional bias norm,
or guarantee an out-of-grid/global minimum. NA means no observed crossing with
sufficient usable results, not proof of robustness. Specify a sufficiently dense
grid, adequate replications and substantive thresholds before interpreting results.

## Provenance

This infrastructure combines established simulation ideas and makes no claim of
methodological novelty. R documents the parallel RNG streams at
https://stat.ethz.ch/R-manual/R-devel/library/parallel/html/RngStream.html.
Network operations follow igraph's definitions: https://r.igraph.org/.
Related approaches with their own assumptions include sensemakr, treatSens,
simex and episensr; stressTestR does not reproduce their identified results.
