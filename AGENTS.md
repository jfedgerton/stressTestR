# Shared development contract

This is a GitHub-only R research package, maintained by Jared F Edgerton with
Codex and Claude collaboration. Use free tools. Do not submit to CRAN, activate
paid services, or add commercial dependencies.

Before editing, read README.md, METHODS.md, ROADMAP.md, CHANGELOG.md and git
status. Preserve existing files and uncommitted work. Use focused branches and
commits; never force-push or reset another agent's changes. Record material API
and methodological changes in CHANGELOG.md. Do not claim a feature is verified
without an actual test. No agent delegation is required.

Core contract:
- Default seed 123; per-task L'Ecuyer streams, stable task ordering, restored RNG.
- Never drop failed simulations silently or reinterpret simulation quantiles as CIs.
- Callbacks: perturb(data, params), estimator(data). Validate scalar estimates.
- igraph and fixest stay optional. Recompute network measures after perturbation.
- Keep forward perturbation, latent reconstruction and identified causal sensitivity
  distinct. Require assumptions for omitted-variable scenarios.
- New mechanisms need boundary tests and a check of the implied DGP.
- Edit roxygen comments in R/, then regenerate man/ and NAMESPACE with
  Rscript -e 'roxygen2::roxygenise()'. Commit generated documentation.

Verification from the repository root:
```
R CMD INSTALL --install-tests .
Rscript -e 'testthat::test_local(load_package="installed")'
R CMD build .
R CMD check --no-manual stressTestR_0.1.0.tar.gz
```
PSOCK tests require local socket permission and an installed package visible to
workers. For a private library, set R_LIBS_USER before starting the parent R
process. CI installs the package before testing and does not skip parallel tests.
Use explicit scheduler worker allocations on HPC. Package installation is from
GitHub; CRAN may be used to obtain free dependencies but is not a release target.
