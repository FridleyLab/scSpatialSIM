# ==============================================================================
# multitype_counts.R
# Draw per-simulation target cell counts, including bounded distributions for
# rare cell types, for use with exact-count multitype simulations.
# ==============================================================================

draw_one_count_spec <- function(spec, n_sims) {
  if (is.numeric(spec) && length(spec) == 1 && is.finite(spec) && spec >= 0 && spec == round(spec)) {
    return(rep(as.integer(spec), n_sims))
  }
  if (!is.list(spec)) {
    stop("Each count specification must be a non-negative integer or a list with `min`, `max`, and optional `mean`/`concentration`.")
  }
  min_v <- if (!is.null(spec$min)) spec$min else 0
  max_v <- if (!is.null(spec$max)) spec$max else min_v
  mean_v <- if (!is.null(spec$mean)) spec$mean else (min_v + max_v) / 2
  conc <- if (!is.null(spec$concentration)) spec$concentration else 4
  if (!is.numeric(min_v) || !is.numeric(max_v) || !is.numeric(mean_v) ||
      length(min_v) != 1 || length(max_v) != 1 || length(mean_v) != 1 ||
      !is.finite(min_v) || !is.finite(max_v) || !is.finite(mean_v) ||
      min_v < 0 || max_v < min_v || mean_v < min_v || mean_v > max_v) {
    stop("Count specifications need finite 0 <= min <= mean <= max.")
  }
  min_i <- as.integer(round(min_v))
  max_i <- as.integer(round(max_v))
  if (min_i == max_i) return(rep(min_i, n_sims))
  if (!is.numeric(conc) || length(conc) != 1 || !is.finite(conc) || conc <= 0) {
    stop("Count distribution `concentration` must be positive.")
  }
  p0 <- (mean_v - min_v) / (max_v - min_v)
  p0 <- min(max(p0, 1e-6), 1 - 1e-6)
  alpha <- p0 * conc
  beta <- (1 - p0) * conc
  draws <- stats::rbeta(n_sims, shape1 = alpha, shape2 = beta)
  vals <- min_i + (max_i - min_i) * draws
  as.integer(pmin(max_i, pmax(min_i, round(vals))))
}

#' Draw per-simulation target cell counts
#'
#' Helper for count-based multitype simulations. Each cell type's specification
#' is either a fixed non-negative integer count or a list with \code{min},
#' \code{max}, optional \code{mean} (default midpoint), and optional
#' \code{concentration} (default 4). Bounded counts are drawn from a scaled Beta
#' distribution with the requested mean and support on \code{[min, max]}, then
#' rounded and clamped to the integer bounds. This is useful for guaranteeing
#' that rare types have enough cells for downstream spatial statistics.
#'
#' @param n_sims Number of simulations (rows of the returned matrix).
#' @param specs A list of K count specifications (see Details).
#' @param total_cells Optional total cell target per simulation; can be a
#'   scalar or length-\code{n_sims} vector. When supplied, it is checked against
#'   each row sum and stored as an attribute.
#' @param seed Optional integer seed.
#'
#' @return An \code{n_sims x K} integer matrix of target foreground counts,
#'   with columns named from \code{specs} when names are available. Pass it to
#'   \code{\link{GenerateMultitypePattern}(counts = ..., n_cells = ...)} to
#'   enforce exact foreground counts.
#'
#' @export
#' @examples
#' counts <- DrawMultitypeCounts(5,
#'   list(Tumor = 900, Immune = list(min = 3, max = 10, mean = 8)),
#'   total_cells = 1000, seed = 1)
#' counts
DrawMultitypeCounts <- function(n_sims, specs, total_cells = NULL, seed = NULL) {
  if (!is.numeric(n_sims) || length(n_sims) != 1 || !is.finite(n_sims) || n_sims < 1) {
    stop("`n_sims` must be a positive integer.")
  }
  n_sims <- as.integer(round(n_sims))
  if (!is.list(specs) || length(specs) < 1) {
    stop("`specs` must be a non-empty list of count specifications.")
  }
  if (!is.null(seed)) set.seed(seed)
  K <- length(specs)
  counts <- matrix(0L, nrow = n_sims, ncol = K)
  for (k in seq_len(K)) {
    counts[, k] <- draw_one_count_spec(specs[[k]], n_sims)
  }
  col_names <- names(specs)
  if (is.null(col_names) || any(!nzchar(col_names))) col_names <- paste0("Type_", seq_len(K))
  colnames(counts) <- col_names
  rownames(counts) <- paste0("Sim_", seq_len(n_sims))
  if (!is.null(total_cells)) {
    if (!is.numeric(total_cells) || any(!is.finite(total_cells)) || any(total_cells < 1) ||
        !(length(total_cells) %in% c(1, n_sims))) {
      stop("`total_cells` must be a positive number or a vector of length `n_sims`.")
    }
    total_cells <- as.integer(round(rep(total_cells, length.out = n_sims)))
    if (any(rowSums(counts) > total_cells)) {
      stop("Drawn foreground counts exceed `total_cells` in at least one simulation; increase `total_cells` or lower count targets.")
    }
    attr(counts, "total_cells") <- total_cells
  }
  counts
}
