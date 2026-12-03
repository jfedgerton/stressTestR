test_that("measurement errors have exact deterministic limits and expected variance", {
  d <- data.frame(x = rep(2, 20000), group = rep(0:1, 10000))
  expect_equal(measurement_error(d, "x")$x, d$x)
  expect_equal(measurement_error(d, "x", shift = 2, differential = d$group)$x,
               d$x + 2 + d$group)
  set.seed(123)
  e <- measurement_error(d, "x", sd = 2)$x - d$x
  expect_lt(abs(mean(e)), .05)
  expect_lt(abs(sd(e) - 2), .05)
  expect_error(measurement_error(d, "x", sd = -1), "valid range")
  expect_error(measurement_error(d, "missing"), "numeric column")
})

test_that("omitted confounding follows its stated linear DGP", {
  d <- data.frame(x = 1:100, y = sin(1:100))
  expect_error(omitted_confounding(d, "x", "y", .5, 1), "assumptions")
  z <- omitted_confounding(d, "x", "y", c(1, -1), c(2, 1), "assumed linear DGP", TRUE)
  expect_equal(z$.latent1, as.numeric(scale(d$x)))
  expect_equal(z$.latent2, -as.numeric(scale(d$x)))
  expect_equal(z$y, d$y + as.numeric(scale(d$x)))
  expect_equal(coef(lm(y ~ x, z))[[2]] - coef(lm(y ~ x, d))[[2]], 1 / sd(d$x))
  expect_error(omitted_confounding(d, "x", "y", 1.1, 1, "assume"), "rho")
})

test_that("selection and timing handle deterministic boundaries", {
  d <- data.frame(time = 1:4, onset = c(2, 2, Inf, 2), y = 1:4)
  expect_equal(nrow(selection_bias(d, 0)), 0)
  expect_identical(selection_bias(d, 1), d)
  expect_true(all(is.na(selection_bias(d, 0, "y")$y)))
  expect_error(selection_bias(d, 2), "Probabilities")
  expect_equal(timing_error(d, "time", "onset")$treated, c(0L, 1L, 0L, 1L))
  expect_equal(timing_error(d, "time", "onset", shift = 2)$treated, c(0L, 0L, 0L, 1L))
  expect_equal(timing_error(d, "time", "onset", misclass = 1)$treated, c(1L, 0L, 1L, 0L))
})

test_that("joint mechanisms preserve order and structured noise covariance", {
  f <- joint_bias(function(d, p) d + 1, function(d, p) d * 2)
  expect_equal(f(3, list()), 8)
  expect_error(structured_noise(2, matrix(c(1, 2, 2, 1), 2)), "semidefinite")
  set.seed(123)
  corr <- matrix(c(1, .7, .7, 1), 2)
  draws <- replicate(5000, structured_noise(2, corr))
  expect_lt(abs(cor(t(draws))[1, 2] - .7), .04)
})
