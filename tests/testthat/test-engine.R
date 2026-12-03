test_that("Cartesian grids validate names and retain empty baseline scenario", {
  expect_equal(nrow(parameter_grid()), 1)
  expect_equal(nrow(parameter_grid(a = 1:2, b = c("x", "y"))), 4)
  expect_error(parameter_grid(1:3), "unique names")
  expect_error(parameter_grid(a = numeric()), "nonempty")
  expect_error(stress_test(1, data.frame(estimate = 1), mean), "reserved")
})

test_that("seed streams reproduce and preserve caller RNG, including errors", {
  set.seed(42); before <- .Random.seed
  run <- function(workers = 1) stress_test(1:10, parameter_grid(error_sd = c(0, 1)),
    mean, function(d, p) d + rnorm(length(d), sd = p$error_sd), replications = 4,
    workers = workers)
  a <- run(); b <- run()
  expect_identical(.Random.seed, before)
  cols <- setdiff(names(a$results), ".elapsed")
  expect_identical(a$results[cols], b$results[cols])
  expect_identical(a$config$seed, 123L)
  expect_equal(a$results$estimate[a$results$error_sd == 0], rep(5.5, 4))
  # Actual PSOCK workers: validates serialization and task-specific streams.
  p <- run(2)
  expect_identical(a$results[cols], p$results[cols])
  expect_identical(.Random.seed, before)
  expect_error(stress_test(1, estimator = function(d) stop("baseline")), "baseline")
  expect_identical(.Random.seed, before)
})

test_that("task errors and warnings remain visible and summaries count failures", {
  s <- stress_test(1:3, parameter_grid(bad = c(FALSE, TRUE)), mean,
    function(d, p) { if (p$bad) stop("broken scenario"); warning("careful"); d },
    replications = 2)
  expect_equal(summary(s)$failed, c(0L, 2L))
  expect_true(all(grepl("broken", s$results$.error[3:4])))
  expect_true(all(grepl("careful", s$results$.warnings[1:2])))
  expect_true(is.na(summary(s)$mean[2]))
  expect_error(stress_test(1, estimator = function(d) c(foo = 1)), "estimate")
  expect_error(stress_test(1, estimator = function(d) c(estimate = 1, p.value = 2)), "p.value")
})

test_that("lm estimates and model callback intervals match the reference fit", {
  d <- data.frame(x = 1:30, y = 2 * (1:30) + sin(1:30))
  f <- lm_estimator(y ~ x, "x")
  fit <- lm(y ~ x, d)
  expect_equal(unname(f(d)["estimate"]), unname(coef(fit)["x"]))
  expect_equal(unname(f(d)[c("conf.low", "conf.high")]), as.numeric(confint(fit)["x", ]))
  expect_error(lm_estimator(y ~ x, "missing")(d), "absent")
})

test_that("saveRDS retains configuration, streams and callbacks", {
  s <- stress_test(1:4, estimator = mean, replications = 2, assumptions = "illustrative")
  path <- tempfile(); on.exit(unlink(path)); saveRDS(s, path)
  z <- readRDS(path)
  expect_equal(z$results, s$results)
  expect_equal(z$config$assumptions, "illustrative")
  expect_equal(z$callbacks$estimator(1:4), 2.5)
})

test_that("fixest estimators work through the common callback contract", {
  skip_if_not_installed("fixest")
  d <- data.frame(x = 1:50, y = 2 * (1:50) + sin(1:50), id = rep(1:5, 10))
  est <- function(d) {
    m <- fixest::feols(y ~ x | id, data = d)
    c(estimate = unname(coef(m)["x"]), std.error = unname(fixest::se(m)["x"]))
  }
  s <- stress_test(d, estimator = est, replications = 2, workers = 2)
  expect_equal(s$results$estimate, rep(unname(est(d)[1]), 2))
})
