test_that("tipping points find first observed crossing in each joint-bias slice", {
  s <- stress_test(1, parameter_grid(bias = 0:3, group = c(0, 1)), identity,
    function(d, p) d - p$bias + p$group, replications = 3)
  t <- tipping_points(s, "bias")
  expect_equal(t$tipping_value, c(1, 2))
  expect_equal(t$probability, c(1, 1))
  expect_equal(tipping_points(s, "bias", criterion = "change", change = 10)$tipping_value,
               c(NA_real_, NA_real_))
  expect_equal(summary(s)$sign_retention[1], 1)
  expect_true(all(is.na(tipping_points(s, "bias", criterion = "significance")$tipping_value)))
  s0 <- stress_test(0, parameter_grid(bias = 0:1), identity, replications = 1)
  expect_error(tipping_points(s0, "bias"), "no direction")
})

test_that("p values and missing outcomes use explicit denominators", {
  s <- stress_test(1, parameter_grid(bias = 0:2),
    function(d) c(estimate = d, p.value = if (d == 0) NA_real_ else .1),
    function(d, p) d - p$bias, replications = 2)
  expect_equal(summary(s)$n_p, c(2L, 0L, 2L))
  expect_warning(t <- tipping_points(s, "bias", "significance"), "baseline.*not significant")
  expect_equal(t$tipping_value, 0)
})

test_that("plots render curves and surfaces and reject collapsed dimensions", {
  path <- tempfile(fileext = ".pdf"); grDevices::pdf(path)
  on.exit({grDevices::dev.off(); unlink(path)})
  s <- stress_test(1, parameter_grid(a = 0:2), identity,
                   function(d, p) d - p$a, replications = 1)
  expect_silent(plot(s, "a"))
  s2 <- stress_test(1, parameter_grid(a = 0:2, b = 0:1), identity,
                    function(d, p) d - p$a - p$b, replications = 1)
  expect_error(plot(s2, "a"), "Additional")
  expect_silent(plot(s2, "a", "b"))
})
