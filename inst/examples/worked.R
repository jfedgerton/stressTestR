library(stressTestR)
set.seed(123)
d <- data.frame(x = rnorm(200), group = rep(0:1, 100))
d$y <- 2 * d$x + rnorm(200)
s <- stress_test(d, parameter_grid(error_sd = c(0, .5, 1)),
  lm_estimator(y ~ x + group, "x"),
  function(d, p) measurement_error(d, "x", sd = p$error_sd), replications = 10)
print(summary(s))
print(tipping_points(s, "error_sd", criterion = "change", change = .5))
if (requireNamespace("igraph", quietly = TRUE)) {
  g <- igraph::make_ring(30)
  n <- stress_test(g, parameter_grid(loss = c(0, .2, .5)),
    network_estimator(function(g) mean(igraph::degree(g))),
    function(g, p) network_perturb(g, "drop_edges", rate = p$loss), replications = 10)
  print(summary(n))
}
