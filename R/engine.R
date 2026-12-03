#' Construct a Cartesian parameter grid
#' @param ... Named atomic parameter vectors. An empty call gives one scenario.
#' @return A data frame with one row per scenario.
#' @export
parameter_grid <- function(...) {
  args <- list(...)
  if (!length(args)) return(data.frame(.scenario = 1L)[, FALSE, drop = FALSE])
  if (is.null(names(args)) || any(!nzchar(names(args))) || anyDuplicated(names(args)))
    stop("Parameters must have unique names.")
  if (any(!vapply(args, function(x) is.atomic(x) && length(x) > 0L, logical(1))))
    stop("Parameters must be nonempty atomic vectors.")
  do.call(expand.grid, c(args, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
}

.scalar <- function(x, name, lower = -Inf, upper = Inf, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lower || x > upper ||
      (integer && x != floor(x))) stop(name, " is outside its valid range.")
  invisible(x)
}

.with_seed <- function(seed, fun) {
  kind <- RNGkind()
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  fun()
}

.normalize_estimate <- function(x) {
  if (is.numeric(x) && length(x) == 1L && is.null(names(x))) x <- c(estimate = x)
  if (is.numeric(x) && !is.null(names(x))) x <- as.data.frame(as.list(x))
  if (!is.data.frame(x) || nrow(x) != 1L || !"estimate" %in% names(x))
    stop("Estimator must return one number, a named numeric vector, or one-row data frame with estimate.")
  if (anyDuplicated(names(x)) || any(!names(x) %in% c("estimate", "std.error", "p.value", "conf.low", "conf.high")))
    stop("Unsupported or duplicated estimator fields.")
  if (any(!vapply(x, is.numeric, logical(1))) || !is.finite(x$estimate))
    stop("Estimator fields must be numeric and estimate finite.")
  for (nm in setdiff(c("std.error", "p.value", "conf.low", "conf.high"), names(x))) x[[nm]] <- NA_real_
  if (!is.na(x$std.error) && (!is.finite(x$std.error) || x$std.error < 0)) stop("Invalid standard error.")
  if (!is.na(x$p.value) && (!is.finite(x$p.value) || x$p.value < 0 || x$p.value > 1)) stop("Invalid p.value.")
  x[c("estimate", "std.error", "p.value", "conf.low", "conf.high")]
}

.run_task <- function(i, data, grid, replications, streams, perturb, estimator) {
  started <- proc.time()[[3L]]
  warnings <- character()
  scenario <- (i - 1L) %/% replications + 1L
  params <- as.list(grid[scenario, , drop = FALSE])
  ans <- tryCatch(withCallingHandlers({
    assign(".Random.seed", streams[[i]], envir = .GlobalEnv)
    .normalize_estimate(estimator(perturb(data, params)))
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) e)
  failed <- inherits(ans, "error")
  error <- if (failed) conditionMessage(ans) else NA_character_
  if (failed) ans <- data.frame(estimate = NA_real_, std.error = NA_real_,
                               p.value = NA_real_, conf.low = NA_real_, conf.high = NA_real_)
  cbind(data.frame(.scenario = scenario, .replicate = (i - 1L) %% replications + 1L),
        ans, data.frame(.error = error, .warnings = paste(unique(warnings), collapse = " | "),
                        .elapsed = proc.time()[[3L]] - started))
}

#' Run reproducible stress-test sweeps
#'
#' Each task gets an independent L'Ecuyer-CMRG stream, identical across sequential
#' and PSOCK execution. Callbacks must use R's RNG and avoid external mutable
#' state. Timing is diagnostic and is not reproducible. The caller's RNG state
#' is restored. Errors are recorded rather than silently discarded.
#' @param data Data frame, igraph object, or another serializable object.
#' @param grid Parameter data frame, usually from [parameter_grid()].
#' @param estimator Function of perturbed data returning a scalar, named numeric
#'   vector, or one-row data frame with estimate and optional std.error, p.value,
#'   conf.low, conf.high. Model objects require an extraction callback.
#' @param perturb Function of data and a named parameter list returning new data.
#' @param replications Positive integer simulations per scenario.
#' @param seed Integer master seed; defaults to 123.
#' @param workers Positive number of local PSOCK workers. Use explicit scheduler
#'   allocations on HPC; this function does not submit jobs.
#' @param baseline Optional finite reference estimate; otherwise estimator(data)
#'   runs once in its own independent RNG stream.
#' @param assumptions Character description of user-specified assumptions.
#' @return A stress_result containing results, grid, baseline, task streams,
#'   configuration, callback functions and session metadata. Save with saveRDS().
#' @export
#' @examples
#' d <- data.frame(x = 1:20, y = 2 * (1:20) + sin(1:20))
#' s <- stress_test(d, parameter_grid(sd = c(0, 1)),
#'   lm_estimator(y ~ x, "x"),
#'   function(d, p) measurement_error(d, "x", sd = p$sd), replications = 2)
#' summary(s)
stress_test <- function(data, grid = parameter_grid(), estimator,
                        perturb = function(data, params) data,
                        replications = 100L, seed = 123L, workers = 1L,
                        baseline = NULL, assumptions = character()) {
  .scalar(replications, "replications", 1, .Machine$integer.max, TRUE)
  .scalar(workers, "workers", 1, .Machine$integer.max, TRUE)
  .scalar(seed, "seed", 0, .Machine$integer.max, TRUE)
  reserved <- c(".scenario", ".replicate", "estimate", "std.error", "p.value",
                "conf.low", "conf.high", ".error", ".warnings", ".elapsed")
  if (!is.data.frame(grid) || nrow(grid) < 1L || anyDuplicated(names(grid)) ||
      any(!nzchar(names(grid))) || any(names(grid) %in% reserved)) stop("Invalid grid or reserved column name.")
  if (!is.function(estimator) || !is.function(perturb)) stop("Callbacks must be functions.")
  if (!is.character(assumptions)) stop("assumptions must be character.")
  n <- nrow(grid) * replications
  .scalar(n, "task count", 1, .Machine$integer.max, TRUE)
  .with_seed(seed, function() {
    streams <- vector("list", n)
    stream <- get(".Random.seed", envir = .GlobalEnv)
    if (is.null(baseline)) baseline <- .normalize_estimate(estimator(data))$estimate
    .scalar(baseline, "baseline")
    for (i in seq_len(n)) {
      stream <- parallel::nextRNGStream(stream)
      streams[[i]] <- stream
    }
    args <- list(data = data, grid = grid, replications = replications,
                 streams = streams, perturb = perturb, estimator = estimator)
    if (workers == 1L) rows <- do.call(lapply, c(list(X = seq_len(n), FUN = .run_task), args))
    else {
      cl <- parallel::makePSOCKcluster(min(workers, n))
      on.exit(parallel::stopCluster(cl), add = TRUE)
      rows <- do.call(parallel::parLapply, c(list(cl = cl, X = seq_len(n), fun = .run_task), args))
    }
    results <- do.call(rbind, rows)
    for (nm in names(grid)) results[[nm]] <- grid[[nm]][results$.scenario]
    structure(list(results = results, grid = grid, baseline = baseline,
      streams = streams, config = list(seed = seed, replications = replications,
      workers = workers, assumptions = assumptions, mode = "forward stress test"),
      callbacks = list(estimator = estimator, perturb = perturb),
      session = utils::sessionInfo()), class = "stress_result")
  })
}

#' Create a linear-model estimator callback
#' @param formula Model formula.
#' @param term Exact coefficient name.
#' @param conf.level Confidence level for t intervals.
#' @return A function of data returning estimate, standard error, p value and interval.
#' @export
lm_estimator <- function(formula, term, conf.level = 0.95) {
  .scalar(conf.level, "conf.level", .Machine$double.eps, 1 - .Machine$double.eps)
  force(formula); force(term); force(conf.level)
  function(data) {
    fit <- stats::lm(formula, data = data)
    tab <- summary(fit)$coefficients
    if (!term %in% rownames(tab)) stop("Term absent or aliased: ", term)
    ci <- stats::confint(fit, parm = term, level = conf.level)
    c(estimate = unname(tab[term, 1]), std.error = unname(tab[term, 2]),
      p.value = unname(tab[term, 4]), conf.low = ci[1], conf.high = ci[2])
  }
}
