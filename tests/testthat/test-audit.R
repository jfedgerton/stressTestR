test_that("H1 global callbacks load packages and explicitly exported objects on PSOCK", {
  skip_if_not_installed("callr")
  skip_if_not_installed("igraph")
  result <- callr::r(function() {
    library(stressTestR)
    library(igraph)
    assign("correlation", diag(4), .GlobalEnv)
    assign("global_perturb", function(d, p) measurement_error(d, "x", sd = .2,
      noise = function(n) structured_noise(n, correlation)), .GlobalEnv)
    assign("global_estimator", function(d) mean(d$x), .GlobalEnv)
    for (nm in c("global_perturb", "global_estimator")) {
      f <- get(nm, .GlobalEnv); environment(f) <- .GlobalEnv; assign(nm, f, .GlobalEnv)
    }
    a <- stress_test(data.frame(x = 1:4), estimator = global_estimator,
      perturb = global_perturb, workers = 2, replications = 4,
      export = "correlation", packages = "igraph")
    assign("graph_statistic", function(g) mean(degree(g)), .GlobalEnv)
    assign("graph_perturb", function(g, p) network_perturb(g, "drop_edges", rate = p$loss), .GlobalEnv)
    for (nm in c("graph_statistic", "graph_perturb")) {
      f <- get(nm, .GlobalEnv); environment(f) <- .GlobalEnv; assign(nm, f, .GlobalEnv)
    }
    b <- stress_test(make_ring(6), parameter_grid(loss = c(0, 1)), graph_statistic,
      graph_perturb, workers = 2, replications = 2, packages = "igraph")
    list(a = a$results$.error, b = b$results$estimate)
  }, libpath = .libPaths())
  expect_true(all(is.na(result$a)))
  expect_equal(result$b, c(2, 2, 0, 0))
})

test_that("H1 warns when every task fails identically", {
  expect_warning(s <- stress_test(1, estimator = identity, baseline = 1,
    perturb = function(d, p) stop("missing dependency"), replications = 2),
    "All tasks failed.*missing dependency")
  expect_equal(summary(s)$failed, 2)
})

test_that("H2 summary names cannot collide with grid parameters", {
  for (nm in c("sd", "mean", "n", "failed", "significant", "significant_same_sign")) {
    grid <- setNames(data.frame(1:2), nm)
    expect_error(stress_test(1, grid, identity, replications = 1), "reserved")
  }
  s <- stress_test(1, parameter_grid(level = c(10, 20)), identity, replications = 2)
  # Grid is authoritative even if result parameter copies are changed.
  s$results$level <- c(0, 0, 0, 0)
  path <- tempfile(fileext = ".pdf"); grDevices::pdf(path)
  on.exit({ grDevices::dev.off(); unlink(path) })
  plot(s, "level")
  expect_equal(graphics::par("usr")[1:2], c(9.6, 20.4))
})

test_that("M1 separates significance from retaining the baseline direction", {
  est <- function(d) c(estimate = d, p.value = .01)
  s <- stress_test(1, parameter_grid(bias = 0:2), est,
    function(d, p) d - p$bias, replications = 2)
  expect_equal(summary(s)$significant, c(1, 1, 1))
  expect_equal(summary(s)$significant_same_sign, c(1, 0, 0))
  expect_equal(tipping_points(s, "bias", "significance_same_sign")$tipping_value, 1)
})

test_that("M3 stores the baseline record and warns about nonsignificant references", {
  s <- stress_test(1, parameter_grid(bias = 0:1),
    function(d) c(estimate = d, std.error = .5, p.value = .2), replications = 2)
  expect_equal(s$baseline_record$std.error, .5)
  expect_equal(s$baseline_record$p.value, .2)
  expect_equal(s$baseline, 1)
  expect_warning(tipping_points(s, "bias", "significance"), "baseline.*not significant")
  expect_warning(tipping_points(s, "bias", "significance_same_sign"), "baseline.*not significant")
  explicit <- stress_test(1, estimator = identity, baseline = c(estimate = 2, p.value = .3), replications = 1)
  expect_equal(explicit$baseline_record$p.value, .3)
})

test_that("M5 rejects missing grid values and duplicate scenarios", {
  expect_error(stress_test(1, data.frame(level = 1:2, group = c("a", NA)), identity), "missing")
  expect_error(stress_test(1, data.frame(level = c(1, 1)), identity), "Duplicate")
})

test_that("M6 fixes all RNG kinds and restores the caller settings and seed", {
  kind <- RNGkind(); on.exit(do.call(RNGkind, as.list(kind)))
  RNGkind("Mersenne-Twister", "Box-Muller", "Rejection"); set.seed(42)
  before <- .Random.seed
  a <- stress_test(1, estimator = function(d) d + rnorm(1) + sample(1:20, 1), replications = 3)
  expect_identical(RNGkind(), c("Mersenne-Twister", "Box-Muller", "Rejection"))
  expect_identical(.Random.seed, before)
  suppressWarnings(RNGkind("Mersenne-Twister", "Inversion", "Rounding"))
  b <- suppressWarnings(stress_test(1, estimator = function(d) d + rnorm(1) + sample(1:20, 1), replications = 3))
  expect_identical(a$results$estimate, b$results$estimate)
  expect_identical(a$baseline, b$baseline)
  expect_identical(a$config$rng_kind, c("L'Ecuyer-CMRG", "Inversion", "Rejection"))
})

test_that("M7 weighted rewiring follows igraph attribute loss without carrying weights", {
  skip_if_not_installed("igraph")
  g <- igraph::set_edge_attr(igraph::make_ring(30), "weight", value = seq_len(30))
  set.seed(123); expected <- igraph::rewire(g, igraph::keeping_degseq(niter = 30, loops = FALSE))
  set.seed(123); actual <- network_perturb(g, "rewire", rate = 1)
  expect_equal(igraph::as_edgelist(actual), igraph::as_edgelist(expected))
  expect_equal(igraph::E(actual)$weight, igraph::E(expected)$weight)
  expect_true(anyNA(igraph::E(actual)$weight))
  rd <- tools::Rd_db("stressTestR")[["network_perturb.Rd"]]
  expect_match(paste(unlist(rd), collapse = " "), "rewired edges.*missing")
})

test_that("M8 weighted additions require explicit finite new weights", {
  skip_if_not_installed("igraph")
  g <- igraph::set_edge_attr(igraph::make_ring(5), "weight", value = rep(2, 5))
  expect_error(network_perturb(g, "add_edges", 1), "new_weight")
  a <- network_perturb(g, "add_edges", 1, new_weight = 3)
  expect_equal(sort(igraph::E(a)$weight), c(rep(2, 5), rep(3, 5)))
  b <- network_perturb(g, "add_edges", 1, new_weight = function(k) rep(4, k))
  expect_equal(sort(igraph::E(b)$weight), c(rep(2, 5), rep(4, 5)))
  expect_error(network_perturb(g, "add_edges", 1, new_weight = function(k) NA_real_), "new_weight")
  expect_error(network_perturb(g, "add_edges", 1, new_weight = c(1, 2)), "new_weight")
  expect_true(all(is.finite(igraph::strength(a))))
})

test_that("M10 spillovers match vertex identities and reject mismatches", {
  skip_if_not_installed("igraph")
  g <- igraph::set_vertex_attr(igraph::make_star(4, mode = "undirected"), "name", value = letters[1:4])
  d <- data.frame(actor = c("c", "a", "d", "b"), x = c(3, 10, 4, 2), y = 0)
  expect_error(network_spillover(d, g, "x", "y", 1), "id")
  expect_equal(network_spillover(d, g, "x", "y", 1, id = "actor")$y, c(10, 3, 10, 10))
  d$actor[1] <- "unknown"
  expect_error(network_spillover(d, g, "x", "y", 1, id = "actor"), "match")
  d$actor <- c("a", "a", "b", "c")
  expect_error(network_spillover(d, g, "x", "y", 1, id = "actor"), "unique")
})

test_that("M11 measurement perturbation preserves selected missingness", {
  d <- data.frame(x = 1:4)
  d <- selection_bias(d, c(1, 0, 1, 0), "x")
  z <- measurement_error(d, "x", shift = 2, differential = 1:4,
    sd = 1, noise = function(n) rep(1, n))
  expect_equal(z$x, c(5, NA, 9, NA))
  all_missing <- data.frame(x = c(NA_real_, NA_real_))
  expect_identical(measurement_error(all_missing, "x"), all_missing)
})

test_that("M12 reports whether an observed first tipping point is sustained", {
  s <- stress_test(1, parameter_grid(level = 0:3), identity,
    function(d, p) c(1, -1, 1, -1)[p$level + 1], replications = 2)
  t <- tipping_points(s, "level")
  expect_equal(t$tipping_value, 1)
  expect_false(t$sustained)
  s2 <- stress_test(1, parameter_grid(level = 0:3), identity,
    function(d, p) 1 - p$level, replications = 2)
  expect_true(tipping_points(s2, "level")$sustained)
  expect_true(is.na(tipping_points(s2, "level", "change", change = 20)$sustained))
})

test_that("L1 change criterion requires an explicit strictly positive change", {
  s <- stress_test(1, parameter_grid(level = 0:1), identity, replications = 1)
  expect_error(tipping_points(s, "level", "change"), "change")
  expect_error(tipping_points(s, "level", "change", change = 0), "change")
})

test_that("L2 noise draws have exactly one value per observed row", {
  expect_error(measurement_error(data.frame(x = 1:3), "x", noise = function(n) 1), "length")
})

test_that("L3 sign retention is undefined at a baseline equal to null", {
  s <- stress_test(0, estimator = identity, replications = 2)
  expect_warning(z <- summary(s), "baseline.*null")
  expect_true(is.na(z$sign_retention))
})

test_that("L4 normalizes missing logical fields and validates confidence intervals", {
  s <- stress_test(1, estimator = function(d) data.frame(estimate = d, p.value = NA,
    std.error = NA, conf.low = NA, conf.high = NA), replications = 1)
  expect_type(s$baseline_record$p.value, "double")
  expect_true(is.na(s$results$p.value))
  expect_error(stress_test(1, estimator = function(d) c(estimate = d, conf.low = 2, conf.high = 1)), "interval")
  expect_error(stress_test(1, estimator = function(d) c(estimate = d, conf.low = -Inf, conf.high = Inf)), "finite")
})

test_that("L5 weight errors reject an ignored rate", {
  skip_if_not_installed("igraph")
  expect_error(network_perturb(igraph::make_ring(4), "weights", rate = .1), "rate")
})

test_that("L12 shipped worked examples execute", {
  path <- system.file("examples", "worked.R", package = "stressTestR")
  expect_true(nzchar(path))
  expect_output(sys.source(path, envir = new.env(parent = globalenv())), "successful")
})

test_that("L12 roxygen version metadata agrees", {
  d <- packageDescription("stressTestR")
  expect_match(d[["Config/roxygen2/version"]], "^[0-9]+[.][0-9]+[.][0-9]+$")
})
