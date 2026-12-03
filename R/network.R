.graph <- function(graph) {
  if (!requireNamespace("igraph", quietly = TRUE)) stop("Install the optional igraph package.")
  if (!inherits(graph, "igraph") || !igraph::is_simple(graph)) stop("Expected a simple igraph graph.")
}

#' Perturb an igraph network
#'
#' Statistics must be recomputed after this callback, using [network_estimator()]
#' or a custom estimator. Attributes and vertex names are retained where possible;
#' rewired edges can have missing edge attributes, including weights. Newly added
#' edges have missing non-weight attributes; weighted additions require new_weight.
#' @param graph Simple igraph graph, directed or undirected.
#' @param mechanism One of drop_edges, add_edges, drop_nodes, weights, rewire.
#' @param rate Bernoulli deletion/addition probability, or proportion of rewiring attempts.
#' @param scores Optional nonnegative per-edge scores for drop_edges or per-vertex
#'   scores for drop_nodes. Probabilities are pmin(1, rate * scores / mean(scores)).
#'   Use degree, community membership or time attributes to define structured errors.
#' @param sd Standard deviation of additive weight error.
#' @param shift Systematic weight shift.
#' @param new_weight Required for add_edges on a graph with a weight attribute.
#'   A finite numeric scalar or function(k) returning exactly k finite weights.
#'   Existing weights are retained; no weight-carrying rule is applied to rewire.
#' @return Perturbed graph. add_edges samples absent dyads, not a fraction of existing edges.
#'   rewire uses degree-preserving attempts, not a guaranteed changed-edge fraction.
#' @export
network_perturb <- function(graph, mechanism = c("drop_edges", "add_edges", "drop_nodes", "weights", "rewire"),
                            rate = 0, scores = NULL, sd = 0, shift = 0, new_weight = NULL) {
  .graph(graph); mechanism <- match.arg(mechanism)
  .scalar(rate, "rate", 0, 1); .scalar(sd, "sd", 0); .scalar(shift, "shift")
  n <- igraph::vcount(graph); m <- igraph::ecount(graph)
  if (!is.null(scores) && !mechanism %in% c("drop_edges", "drop_nodes"))
    stop("scores only applies to deletion mechanisms.")
  if (mechanism %in% c("drop_edges", "drop_nodes")) {
    size <- if (mechanism == "drop_edges") m else n
    if (is.null(scores)) scores <- rep(1, size)
    if (!is.numeric(scores) || length(scores) != size || any(!is.finite(scores)) || any(scores < 0))
      stop("Invalid scores.")
    p <- if (length(scores) && mean(scores) > 0) pmin(1, rate * scores / mean(scores)) else rep(0, size)
    ids <- which(stats::runif(size) < p)
    return(if (mechanism == "drop_edges") igraph::delete_edges(graph, ids)
           else igraph::delete_vertices(graph, ids))
  }
  if (mechanism == "weights") {
    if (rate != 0) stop("rate must be zero for the weights mechanism; use sd and shift.")
    w <- igraph::edge_attr(graph, "weight")
    if (is.null(w)) w <- rep(1, m)
    if (!is.numeric(w) || any(!is.finite(w))) stop("Weights must be finite numeric.")
    return(igraph::set_edge_attr(graph, "weight", value = w + shift + stats::rnorm(m, sd = sd)))
  }
  weighted <- "weight" %in% igraph::edge_attr_names(graph)
  if (mechanism == "add_edges" && weighted &&
      !(is.function(new_weight) || (is.numeric(new_weight) && length(new_weight) == 1L && is.finite(new_weight))))
    stop("Weighted add_edges requires new_weight: a finite scalar or function(k).")
  if (rate == 0 || n < 2L) return(graph)
  if (mechanism == "rewire") {
    return(igraph::rewire(graph, igraph::keeping_degseq(niter = ceiling(rate * m), loops = FALSE)))
  }
  # Row-wise enumeration avoids allocating a dense n by n matrix.
  # Runtime remains quadratic in the vertex count; see METHODS.md.
  for (i in seq_len(n)) {
    candidates <- if (igraph::is_directed(graph)) setdiff(seq_len(n), i)
                  else if (i < n) seq.int(i + 1L, n) else integer()
    if (!length(candidates)) next
    present <- as.integer(igraph::neighbors(graph, i, mode = "out"))
    absent <- setdiff(candidates, present)
    chosen <- absent[stats::runif(length(absent)) < rate]
    if (length(chosen)) {
      attrs <- list()
      if (weighted) {
        weights <- if (is.function(new_weight)) new_weight(length(chosen)) else rep(new_weight, length(chosen))
        if (!is.numeric(weights) || length(weights) != length(chosen) || any(!is.finite(weights)))
          stop("new_weight must return exactly k finite numeric weights.")
        attrs$weight <- weights
      }
      graph <- igraph::add_edges(graph, as.vector(rbind(i, chosen)), attr = attrs)
    }
  }
  graph
}

#' Create a network statistic estimator
#' @param statistic Function(graph) returning a scalar or supported estimate record.
#'   Recomputed on every perturbed graph, including node deletions.
#' @return Estimator callback.
#' @export
network_estimator <- function(statistic) {
  if (!is.function(statistic)) stop("statistic must be a function.")
  force(statistic)
  function(data) { .graph(data); statistic(data) }
}

#' Add assumed network interference to an outcome
#' @param data Data frame; rows are matched by id when vertices are named.
#' @param graph Simple igraph network.
#' @param exposure,outcome Numeric column names.
#' @param strength Spillover effect per unit of mean neighbor exposure.
#' @param mode Neighbor direction: out, in or all.
#' @param id Data column containing unique vertex identifiers. Required when graph
#'   vertices are named; the sets must match exactly. Unnamed graphs use row order
#'   and require id = NULL.
#' @return Data with outcome shifted by strength times mean neighbor exposure.
#'   Isolates receive zero spillover. Data row order is preserved.
#' @export
network_spillover <- function(data, graph, exposure, outcome, strength, mode = c("out", "in", "all"), id = NULL) {
  .graph(graph); mode <- match.arg(mode); .scalar(strength, "strength")
  x <- .column(data, exposure); y <- .column(data, outcome)
  if (nrow(data) != igraph::vcount(graph)) stop("Rows must align with graph vertices.")
  vertex_names <- igraph::vertex_attr(graph, "name")
  if (!is.null(vertex_names)) {
    if (is.null(id) || !is.character(id) || length(id) != 1L || !id %in% names(data))
      stop("Supply id naming the data column matched to vertex names.")
    ids <- as.character(data[[id]])
    if (anyNA(ids) || anyDuplicated(ids) || anyNA(vertex_names) || anyDuplicated(vertex_names))
      stop("Data ids and vertex names must be unique and nonmissing.")
    if (!setequal(ids, vertex_names)) stop("Data ids must exactly match graph vertex names.")
    to_graph <- match(vertex_names, ids)
    to_data <- match(ids, vertex_names)
    x <- x[to_graph]
  } else {
    if (!is.null(id)) stop("id requires named graph vertices to match.")
    to_data <- seq_along(x)
  }
  peer <- vapply(seq_along(x), function(i) {
    ids <- as.integer(igraph::neighbors(graph, i, mode = mode))
    if (length(ids)) mean(x[ids]) else 0
  }, numeric(1))
  data[[outcome]] <- y + strength * peer[to_data]
  data
}
