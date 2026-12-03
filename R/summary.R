#' Summarize scenario robustness and Monte Carlo variability
#' @param object A stress_result.
#' @param null Reference null value.
#' @param alpha Significance threshold.
#' @param ... Reserved for S3 compatibility.
#' @return Data frame of per-scenario estimates, simulation quantiles (not confidence
#'   intervals), sign retention, significance fraction, significant_same_sign
#'   (p < alpha with the baseline direction), and Monte Carlo standard errors.
#'   A baseline at null makes directional summaries NA with a warning.
#'   Failed tasks are counted; proportions condition on successful nonmissing results.
#' @export
summary.stress_result <- function(object, null = 0, alpha = 0.05, ...) {
  .scalar(null, "null"); .scalar(alpha, "alpha", 0, 1)
  at_null <- object$baseline == null
  if (at_null) warning("The baseline equals the null; sign retention is undefined.", call. = FALSE)
  rows <- lapply(seq_len(nrow(object$grid)), function(i) {
    d <- object$results[object$results$.scenario == i, , drop = FALSE]
    ok <- is.na(d$.error) & is.finite(d$estimate)
    e <- d$estimate[ok]; p_all <- d$p.value[ok]; has_p <- !is.na(p_all)
    pv <- p_all[has_p]
    same <- if (at_null) rep(NA, length(e)) else sign(e - null) == sign(object$baseline - null)
    sig_same <- if (length(pv) && !at_null) mean(pv < alpha & same[has_p]) else NA_real_
    retention <- if (length(e) && !at_null) mean(same) else NA_real_
    sig <- if (length(pv)) mean(pv < alpha) else NA_real_
    qs <- if (length(e)) stats::quantile(e, c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)
    data.frame(.scenario = i, n = nrow(d), successful = sum(ok), failed = sum(!ok),
      mean = if (length(e)) mean(e) else NA_real_,
      sd = if (length(e) > 1) stats::sd(e) else NA_real_,
      mcse_mean = if (length(e) > 1) stats::sd(e) / sqrt(length(e)) else NA_real_,
      q025 = qs[1], q975 = qs[2], sign_retention = retention,
      mcse_sign = if (length(e)) sqrt(retention * (1 - retention) / length(e)) else NA_real_,
      n_p = length(pv), significant = sig, significant_same_sign = sig_same,
      mcse_significant = if (length(pv)) sqrt(sig * (1 - sig) / length(pv)) else NA_real_)
  })
  cbind(do.call(rbind, rows), object$grid)
}

#' Print a stress test
#' @param x A stress_result.
#' @param ... Passed to print.
#' @return x invisibly.
#' @export
print.stress_result <- function(x, ...) {
  cat("Forward computational stress test\n", nrow(x$grid), "scenarios;",
      nrow(x$results), "tasks; baseline", format(x$baseline), "\n")
  print(summary(x), ...)
  invisible(x)
}

#' Find observed grid tipping points
#'
#' Reports the first tested parameter value meeting a reversal, significance-loss
#' or substantive-change probability. Other grid dimensions define separate slices.
#' No monotonicity, continuous threshold or causal interpretation is assumed.
#' @param x A stress_result.
#' @param parameter Numeric grid parameter to order from lowest to highest.
#' @param criterion sign, significance, significance_same_sign, or change.
#'   significance_same_sign counts loss of significance or loss of baseline direction.
#' @param probability Required fraction of successful simulations meeting criterion.
#' @param null Null reference value.
#' @param alpha Threshold for significance loss (p >= alpha).
#' @param change Required strictly positive absolute change for criterion='change'.
#' @param min_success Minimum successful tasks with required fields.
#' @return Per-slice first tested tipping value (NA if none), probability, sample
#'   size, scenario id, and sustained (whether all larger tested values also meet
#'   the criterion). sustained is NA without a crossing or when later values have
#'   insufficient results, unless a known reversion makes it FALSE.
#'   A grid minimum need not be a global minimum bias.
#' @export
tipping_points <- function(x, parameter, criterion = c("sign", "significance", "significance_same_sign", "change"),
                           probability = .5, null = 0, alpha = .05, change,
                           min_success = 1L) {
  criterion <- match.arg(criterion)
  if (!parameter %in% names(x$grid) || !is.numeric(x$grid[[parameter]]) ||
      any(!is.finite(x$grid[[parameter]]))) stop("parameter must be a finite numeric grid column.")
  .scalar(probability, "probability", 0, 1); .scalar(null, "null")
  .scalar(alpha, "alpha", 0, 1)
  if (criterion == "change") {
    if (missing(change)) stop("change must be supplied and strictly positive.")
    .scalar(change, "change", 0)
    if (change == 0) stop("change must be strictly positive.")
  }
  .scalar(min_success, "min_success", 1, .Machine$integer.max, TRUE)
  if (criterion %in% c("sign", "significance_same_sign") && x$baseline == null) stop("Baseline at null has no direction to reverse.")
  if (criterion %in% c("significance", "significance_same_sign") &&
      !is.null(x$baseline_record) && !is.na(x$baseline_record$p.value) &&
      x$baseline_record$p.value >= alpha)
    warning("The baseline was not significant at the specified alpha; a tipping point is not evidence of significance loss.", call. = FALSE)
  other <- setdiff(names(x$grid), parameter)
  groups <- if (length(other)) {
    do.call(interaction, c(x$grid[other], list(drop = TRUE, lex.order = TRUE)))
  } else factor(rep(1, nrow(x$grid)))
  out <- lapply(split(seq_len(nrow(x$grid)), groups), function(ids) {
    ids <- ids[order(x$grid[[parameter]][ids])]
    fractions <- rep(NA_real_, length(ids)); counts <- integer(length(ids))
    hits <- rep(NA, length(ids))
    for (j in seq_along(ids)) {
      i <- ids[j]
      d <- x$results[x$results$.scenario == i & is.na(x$results$.error), , drop = FALSE]
      values <- switch(criterion,
        sign = (d$estimate - null) * (x$baseline - null) <= 0,
        significance = d$p.value >= alpha,
        significance_same_sign = ifelse(is.na(d$p.value), NA,
          d$p.value >= alpha | sign(d$estimate - null) != sign(x$baseline - null)),
        change = abs(d$estimate - x$baseline) >= change)
      values <- values[!is.na(values)]
      counts[j] <- length(values)
      if (counts[j] >= min_success) {
        fractions[j] <- mean(values)
        hits[j] <- fractions[j] >= probability
      }
    }
    first <- which(hits)[1L]
    found <- if (is.na(first)) NA_integer_ else ids[first]
    row <- data.frame(parameter = parameter,
      tipping_value = if (is.na(found)) NA_real_ else x$grid[[parameter]][found],
      .scenario = found, probability = if (is.na(first)) NA_real_ else fractions[first],
      n = if (is.na(first)) 0L else counts[first],
      sustained = if (is.na(first)) NA else all(hits[seq.int(first, length(ids))]))
    if (length(other)) row <- cbind(x$grid[ids[1], other, drop = FALSE], row)
    row
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL; ans
}

#' Plot a stress-test curve or two-dimensional robustness surface
#' @param x A stress_result.
#' @param parameter Numeric horizontal grid parameter.
#' @param parameter2 Optional numeric vertical parameter for a heatmap.
#' @param ... Further arguments to plot or image.
#' @return Scenario summary invisibly. Extra varying grid dimensions must be subset first.
#' @export
plot.stress_result <- function(x, parameter = names(x$grid)[1L], parameter2 = NULL, ...) {
  s <- summary(x)
  cols <- c(parameter, parameter2)
  if (!length(cols) || any(!cols %in% names(x$grid)) ||
      any(!vapply(x$grid[cols], is.numeric, logical(1)))) stop("Choose numeric grid parameters.")
  if (any(vapply(x$grid[setdiff(names(x$grid), cols)], function(z) length(unique(z)) > 1L, logical(1))))
    stop("Additional varying dimensions: subset scenarios before plotting.")
  if (is.null(parameter2)) {
    ord <- order(x$grid[[parameter]])
    graphics::plot(x$grid[[parameter]][ord], s$mean[ord], type = "b", xlab = parameter,
                   ylab = "Mean estimate", ...)
    graphics::abline(h = x$baseline, lty = 2)
  } else {
    a <- sort(unique(x$grid[[parameter]])); b <- sort(unique(x$grid[[parameter2]]))
    if (length(a) < 2 || length(b) < 2 || anyDuplicated(x$grid[cols]) || nrow(s) != length(a) * length(b))
      stop("Heatmap needs a complete unique grid with at least two values per axis.")
    z <- matrix(NA_real_, length(a), length(b))
    z[cbind(match(x$grid[[parameter]], a), match(x$grid[[parameter2]], b))] <- s$mean
    graphics::image(a, b, z, xlab = parameter, ylab = parameter2, ...)
  }
  invisible(s)
}
