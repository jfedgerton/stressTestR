.column <- function(data, column) {
  if (!is.data.frame(data) || length(column) != 1L || !column %in% names(data) ||
      !is.numeric(data[[column]]) || any(!is.finite(data[[column]])))
    stop("Expected a finite numeric column: ", column)
  data[[column]]
}
.vector <- function(x, n, name) {
  if (!is.numeric(x) || !length(x) %in% c(1L, n) || any(!is.finite(x)))
    stop(name, " must be finite numeric, scalar or one value per row.")
  rep(x, length.out = n)
}

#' Add random, systematic or differential measurement error
#' @param data Data frame.
#' @param column Numeric column to perturb.
#' @param sd Nonnegative noise standard deviation in original units.
#' @param shift Scalar or row-specific systematic shift.
#' @param differential Scalar or row-specific user-supplied additive shift
#'   (for example group * delta); this is not a general differential-error model.
#' @param noise Optional function(n) returning exactly n finite numeric standardized
#'   errors, where n is the number of nonmissing column values.
#'   Missing values are left unchanged; row-specific shifts use the full row count.
#' @return A data frame with the perturbed column. No latent truth is inferred.
#' @export
measurement_error <- function(data, column, sd = 0, shift = 0, differential = 0,
                              noise = stats::rnorm) {
  if (!is.data.frame(data) || length(column) != 1L || !column %in% names(data) ||
      !is.numeric(data[[column]]) || any(!is.na(data[[column]]) & !is.finite(data[[column]])))
    stop("Expected a numeric column with finite or missing values: ", column)
  x <- data[[column]]; n <- length(x); observed <- !is.na(x)
  .scalar(sd, "sd", 0)
  e <- noise(sum(observed))
  if (!is.numeric(e) || length(e) != sum(observed) || any(!is.finite(e)))
    stop("noise must return a finite numeric vector of length n (nonmissing values).")
  offset <- .vector(shift, n, "shift") + .vector(differential, n, "differential")
  x[observed] <- x[observed] + offset[observed] + sd * e
  data[[column]] <- x
  data
}

#' Simulate explicitly assumed omitted-variable outcome contamination
#'
#' Generates standardized latent variables correlated in expectation with the
#' standardized exposure. Adds U times beta to the outcome, while the estimator
#' can omit U. This changes the outcome DGP; it does not adjust the original
#' estimate for an identified amount of confounding. Multiple U share exposure
#' dependence and have independent residuals by default.
#' @param data Data frame.
#' @param exposure,outcome Numeric column names.
#' @param rho Vector of exposure-latent correlations in [-1,1].
#' @param beta Vector of latent outcome effects in outcome units, same length as rho.
#' @param assumptions Required nonempty description of the assumed DGP.
#' @param keep_latent Keep generated .latent1 etc. for oracle comparisons.
#' @return Data with contaminated outcome and optionally latent columns.
#' @export
omitted_confounding <- function(data, exposure, outcome, rho, beta, assumptions,
                                keep_latent = FALSE) {
  x <- .column(data, exposure); y <- .column(data, outcome)
  if (missing(assumptions) || !is.character(assumptions) ||
      !length(assumptions) || anyNA(assumptions) || !all(nzchar(trimws(assumptions))))
    stop("Explicit nonempty assumptions are required.")
  if (!is.numeric(rho) || !length(rho) || any(!is.finite(rho)) || any(abs(rho) > 1) ||
      !is.numeric(beta) || length(beta) != length(rho) || any(!is.finite(beta)))
    stop("rho and beta must be finite vectors of equal length; abs(rho) <= 1.")
  sx <- stats::sd(x)
  if (!is.finite(sx) || sx == 0) stop("Exposure must have positive variance.")
  z <- as.numeric(scale(x))
  u <- vapply(seq_along(rho), function(j)
    rho[j] * z + sqrt(1 - rho[j]^2) * stats::rnorm(length(x)), numeric(length(x)))
  data[[outcome]] <- y + as.numeric(u %*% beta)
  if (keep_latent) for (j in seq_along(rho)) {
    nm <- paste0(".latent", j)
    if (nm %in% names(data)) stop("Latent column already exists: ", nm)
    data[[nm]] <- u[, j]
  }
  attr(data, "confounding_assumptions") <- assumptions
  data
}

#' Select observations under specified inclusion probabilities
#' @param data Data frame.
#' @param probability Scalar/vector or function(data) of inclusion probabilities.
#' @param columns Optional columns to set missing in excluded rows; NULL drops rows.
#' @return Selected data, or data with nonrandom missingness.
#' @export
selection_bias <- function(data, probability, columns = NULL) {
  if (!is.data.frame(data)) stop("data must be a data frame.")
  if (is.function(probability)) probability <- probability(data)
  p <- .vector(probability, nrow(data), "probability")
  if (any(p < 0 | p > 1)) stop("Probabilities must be in [0,1].")
  keep <- stats::runif(nrow(data)) < p
  if (is.null(columns)) return(data[keep, , drop = FALSE])
  if (!is.character(columns) || any(!columns %in% names(data))) stop("Unknown columns.")
  data[!keep, columns] <- NA
  data
}

#' Perturb treatment onset and recompute treatment status
#' @param data Data frame.
#' @param time,onset Numeric time and onset column names. Infinite onset denotes never treated.
#' @param shift Scalar or row-specific onset shifts in time units.
#' @param treatment Output treatment-status column.
#' @param misclass Probability of independently flipping treatment status.
#' @return Data with shifted onset and recomputed binary status. Use one shift per
#'   unit, repeated across rows, for coherent panel onset changes.
#' @export
timing_error <- function(data, time, onset, shift = 0, treatment = "treated", misclass = 0) {
  t <- .column(data, time)
  if (!onset %in% names(data) || !is.numeric(data[[onset]]) || anyNA(data[[onset]]))
    stop("onset must be numeric without missing values.")
  .scalar(misclass, "misclass", 0, 1)
  data[[onset]] <- data[[onset]] + .vector(shift, nrow(data), "shift")
  status <- as.integer(t >= data[[onset]])
  flip <- stats::runif(nrow(data)) < misclass
  status[flip] <- 1L - status[flip]
  data[[treatment]] <- status
  data
}

#' Compose ordered joint perturbations
#' @param ... Functions with signature function(data, params).
#' @return A callback applying mechanisms left to right. Order can change results.
#' @export
joint_bias <- function(...) {
  fs <- list(...)
  if (!length(fs) || any(!vapply(fs, is.function, logical(1)))) stop("Supply perturbation functions.")
  function(data, params) {
    for (f in fs) data <- f(data, params)
    data
  }
}

#' Generate correlated temporal, spatial or relational noise
#' @param n Number of observations.
#' @param correlation Specified symmetric positive semidefinite n by n correlation matrix.
#' @return A normal random vector with specified covariance. No dependence structure is inferred.
#' @export
structured_noise <- function(n, correlation) {
  .scalar(n, "n", 1, .Machine$integer.max, TRUE)
  if (!is.matrix(correlation) || !is.numeric(correlation) ||
      !identical(dim(correlation), c(as.integer(n), as.integer(n))) ||
      any(!is.finite(correlation)) || !isTRUE(all.equal(correlation, t(correlation))) ||
      any(abs(diag(correlation) - 1) > 1e-8)) stop("Invalid correlation matrix.")
  e <- eigen(correlation, symmetric = TRUE)
  if (min(e$values) < -1e-8) stop("Correlation matrix must be positive semidefinite.")
  as.numeric(e$vectors %*% (sqrt(pmax(e$values, 0)) * stats::rnorm(n)))
}
