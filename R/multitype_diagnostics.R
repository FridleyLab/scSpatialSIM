# ==============================================================================
# multitype_diagnostics.R
# K/G/L diagnostics and parameter extraction for the staging engine.
# ==============================================================================

# spatstat accepts correction aliases whose output column names differ from the
# argument (isot -> iso, translate/translation -> trans, none -> un/un, best ->
# the selected correction column). Return the matching curve without assuming
# the argument is itself a column name.
.spatstat_correction_value <- function(obj, correction) {
  if (is.null(obj)) return(NULL)
  nms <- names(obj)
  candidates <- switch(
    correction,
    trans = "trans",
    translate = "trans",
    translation = "trans",
    isot = "iso",
    isotropic = "iso",
    Ripley = "iso",
    none = c("un", "raw"),
    periodic = "per",
    best = c("best", "iso", "km", "trans", "un", "raw"),
    correction
  )
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0L) return(NULL)
  obj[[hit[1]]]
}

# ------------------------------------------------------------------------------
# Exact permutation-null reference helpers
# ------------------------------------------------------------------------------
# Under random permutation of the labels (locations fixed), the expected
# univariate and bivariate K statistics equal the univariate K computed from
# all points. See Wrobel & Song (arXiv:2412.08498) for the K result and
# Soupir et al. (doi:10.1101/2025.06.11.659088) for the closed-form G result.
compute_K_all_reference <- function(pp, r_seq, correction = "trans") {
  k_all <- rep(NA_real_, length(r_seq))
  if (spatstat.geom::npoints(pp) < 3) return(k_all)
  K_obj <- tryCatch(
    spatstat.explore::Kest(pp, r = r_seq, correction = correction),
    error = function(e) NULL
  )
  k_vals <- .spatstat_correction_value(K_obj, correction)
  if (!is.null(k_vals)) {
    k_all <- k_vals
  }
  k_all
}

compute_G_neighbor_counts <- function(pp, r_seq, use_cpp = TRUE) {
  n_pts <- spatstat.geom::npoints(pp)
  if (use_cpp && exists("g_neighbor_counts_cpp", mode = "function")) {
    return(g_neighbor_counts_cpp(pp$x, pp$y, r_seq))
  }
  counts <- matrix(0L, nrow = n_pts, ncol = length(r_seq))
  if (n_pts < 2) return(counts)
  cp <- tryCatch(
    spatstat.geom::closepairs(pp, rmax = max(r_seq), what = "ijd"),
    error = function(e) NULL
  )
  if (is.null(cp) || length(cp$d) == 0L) return(counts)
  for (k in seq_along(r_seq)) {
    sel <- cp$d <= r_seq[k]
    if (any(sel)) {
      counts[, k] <- tabulate(c(cp$i[sel], cp$j[sel]), nbins = n_pts)
    }
  }
  counts
}

compute_exact_G_reference <- function(pp, r_seq, n_subset, use_cpp = TRUE,
                                      cross = FALSE) {
  n_pts <- spatstat.geom::npoints(pp)
  n_subset <- as.integer(n_subset)
  out <- matrix(NA_real_, nrow = length(n_subset), ncol = length(r_seq))
  if (n_pts < 2) return(out)
  if (any(!is.finite(n_subset)) || any(n_subset < 1L) || any(n_subset > n_pts)) {
    stop("`n_subset` values must be positive integers no larger than the number of points.")
  }
  counts <- compute_G_neighbor_counts(pp, r_seq, use_cpp = use_cpp)
  if (isTRUE(cross)) {
    if (any(n_subset > n_pts - 1L)) {
      stop("For cross-G, each other-type size must be <= number of points minus one.")
    }
    k_select <- n_subset
  } else {
    k_select <- n_subset - 1L
  }
  denom <- lchoose(n_pts - 1, k_select)
  for (k in seq_along(n_subset)) {
    k_n <- k_select[k]
    remaining <- n_pts - 1 - counts
    log_ratio <- lchoose(remaining, k_n) - denom[k]
    p_none <- exp(log_ratio)
    p_none[remaining < k_n] <- 0
    out[k, ] <- colMeans(1 - p_none)
  }
  out
}

# ------------------------------------------------------------------------------
# Empirical Ripley K (univariate and bivariate)
# ------------------------------------------------------------------------------
compute_all_K <- function(pp, cell_names, r_max = 2.0, n_r = 50, correction = "trans") {
  win <- spatstat.geom::Window(pp)
  safe_rmax <- min(r_max, min(diff(win$xrange), diff(win$yrange)) * 0.25)
  r_seq <- seq(0, safe_rmax, length.out = n_r)
  K_all <- compute_K_all_reference(pp, r_seq, correction = correction)
  K <- length(cell_names)
  results <- list()
  for (i in seq_len(K)) {
    for (j in i:K) {
      ti <- cell_names[i]
      tj <- cell_names[j]
      pair_label <- if (i == j) paste0(ti, " (Univariate)") else paste0(ti, " vs ", tj)
      kind <- if (i == j) "Univariate" else "Bivariate"
      ni <- sum(spatstat.geom::marks(pp) == ti)
      nj <- sum(spatstat.geom::marks(pp) == tj)
      val <- rep(NA_real_, length(r_seq))
      if (i == j && ni >= 5) {
        sub_pp <- pp[spatstat.geom::marks(pp) == ti]
        K_obj <- tryCatch(spatstat.explore::Kest(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
        k_vals <- .spatstat_correction_value(K_obj, correction)
        if (!is.null(k_vals)) val <- k_vals
      } else if (i != j && ni >= 3 && nj >= 3) {
        K_obj <- tryCatch(spatstat.explore::Kcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
        k_vals <- .spatstat_correction_value(K_obj, correction)
        if (!is.null(k_vals)) val <- k_vals
      }
      results[[length(results) + 1]] <- data.frame(
        r = r_seq, K = val, K_reference_exact = K_all,
        type_i = ti, type_j = tj,
        pair = pair_label, kind = kind, stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, results)
}

# ------------------------------------------------------------------------------
# Empirical nearest-neighbour G (univariate and bivariate)
# ------------------------------------------------------------------------------
compute_all_G <- function(pp, cell_names, r_max = 2.0, n_r = 50,
                          correction = "none", exact_reference = FALSE) {
  win <- spatstat.geom::Window(pp)
  safe_rmax <- min(r_max, min(diff(win$xrange), diff(win$yrange)) * 0.25)
  r_seq <- seq(0, safe_rmax, length.out = n_r)
  K <- length(cell_names)
  results <- list()
  n_by_type <- vapply(cell_names, function(ct) {
    sum(spatstat.geom::marks(pp) == ct)
  }, integer(1))
  exact_G_uni <- NULL
  exact_G_cross <- NULL
  if (isTRUE(exact_reference)) {
    if (correction != "none") {
      stop("Exact permutation-free G is only defined for `correction = 'none'`.")
    }
    n_pts <- spatstat.geom::npoints(pp)
    if (n_pts >= 2L) {
      safe_n <- pmax(n_by_type, 1L)
      safe_cross_n <- pmin(safe_n, n_pts - 1L)
      exact_G_uni <- compute_exact_G_reference(pp, r_seq, safe_n, cross = FALSE)
      exact_G_cross <- compute_exact_G_reference(pp, r_seq, safe_cross_n, cross = TRUE)
      rownames(exact_G_uni) <- cell_names
      rownames(exact_G_cross) <- cell_names
    }
  }
  for (i in seq_len(K)) {
    for (j in i:K) {
      ti <- cell_names[i]
      tj <- cell_names[j]
      pair_label <- if (i == j) paste0(ti, " (Univariate)") else paste0(ti, " vs ", tj)
      kind <- if (i == j) "Univariate" else "Bivariate"
      ni <- sum(spatstat.geom::marks(pp) == ti)
      nj <- sum(spatstat.geom::marks(pp) == tj)
      val <- rep(NA_real_, length(r_seq))
      theo <- rep(NA_real_, length(r_seq))
      exact_ref <- rep(NA_real_, length(r_seq))
      if (i == j && ni >= 5) {
        sub_pp <- pp[spatstat.geom::marks(pp) == ti]
        G_obj <- tryCatch(spatstat.explore::Gest(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
        if (!is.null(G_obj)) {
          g_vals <- .spatstat_correction_value(G_obj, correction)
          if (!is.null(g_vals)) val <- g_vals
          theo <- G_obj$theo
        }
        if (!is.null(exact_G_uni) && n_by_type[i] >= 5L) {
          exact_ref <- exact_G_uni[ti, ]
        }
      } else if (i != j && ni >= 3 && nj >= 3) {
        G_obj <- tryCatch(spatstat.explore::Gcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
        if (!is.null(G_obj)) {
          g_vals <- .spatstat_correction_value(G_obj, correction)
          if (!is.null(g_vals)) val <- g_vals
          theo <- G_obj$theo
        }
        if (!is.null(exact_G_cross) && nj >= 3L) {
          exact_ref <- exact_G_cross[tj, ]
        }
      }
      results[[length(results) + 1]] <- data.frame(
        r = r_seq, G = val, G_theo = theo, G_reference_exact = exact_ref,
        type_i = ti, type_j = tj,
        pair = pair_label, kind = kind, stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, results)
}

# ------------------------------------------------------------------------------
# Analytical curves
# ------------------------------------------------------------------------------
# Empirical pair correlation function (univariate and bivariate)
compute_all_pcf <- function(pp, cell_names, r_max = 2.0, n_r = 50, correction = "trans") {
  win <- spatstat.geom::Window(pp)
  safe_rmax <- min(r_max, min(diff(win$xrange), diff(win$yrange)) * 0.25)
  r_seq <- seq(0, safe_rmax, length.out = n_r)
  K <- length(cell_names)
  results <- list()
  for (i in seq_len(K)) {
    for (j in i:K) {
      ti <- cell_names[i]
      tj <- cell_names[j]
      pair_label <- if (i == j) paste0(ti, " (Univariate)") else paste0(ti, " vs ", tj)
      kind <- if (i == j) "Univariate" else "Bivariate"
      ni <- sum(spatstat.geom::marks(pp) == ti)
      nj <- sum(spatstat.geom::marks(pp) == tj)
      val <- rep(NA_real_, length(r_seq))
      if (i == j && ni >= 5) {
        sub_pp <- pp[spatstat.geom::marks(pp) == ti]
        g_obj <- tryCatch(spatstat.explore::pcf(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
        g_vals <- .spatstat_correction_value(g_obj, correction)
        if (!is.null(g_vals)) val <- g_vals
      } else if (i != j && ni >= 3 && nj >= 3) {
        g_obj <- tryCatch(spatstat.explore::pcfcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
        g_vals <- .spatstat_correction_value(g_obj, correction)
        if (!is.null(g_vals)) val <- g_vals
      }
      results[[length(results) + 1]] <- data.frame(
        r = r_seq, pcf = val, type_i = ti, type_j = tj,
        pair = pair_label, kind = kind, stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, results)
}

theoretical_K <- function(r, sigma_i, sigma_j, phi_i, phi_j, rho_ij) {
  pi * (theoretical_L_minus_r(r, sigma_i, sigma_j, phi_i, phi_j, rho_ij) + r)^2
}

theoretical_pcf <- function(r, sigma_i, sigma_j, phi_i, phi_j, rho_ij) {
  if (sigma_i == 0 || sigma_j == 0 || abs(rho_ij) < 1e-10) return(rep(1, length(r)))
  C <- (2 * phi_i * phi_j / (phi_i^2 + phi_j^2)) * exp(-r^2 / (phi_i^2 + phi_j^2))
  exp(sigma_i * sigma_j * rho_ij * C)
}

# ------------------------------------------------------------------------------
# Generic K/G/L calculation
# ------------------------------------------------------------------------------
#' Calculate spatial statistics for multitype patterns
#'
#' Computes Ripley's K, nearest-neighbour G, Besag's L, and/or the pair
#' correlation function for a marked point pattern, a data frame with
#' \code{x}, \code{y}, and \code{cell_type} columns, or a list of such data
#' frames. Theoretical M-LGCP curves are added when \code{params} is supplied.
#'
#' @param data A \code{ppp}, a data.frame with \code{x}, \code{y}, and
#'   \code{cell_type}, or a list of data.frames from \code{Spatial Files}.
#' @param stats One or more of \code{"K"}, \code{"G"}, \code{"L"}, or
#'   \code{"pcf"}.
#' @param cell_names Foreground cell-type names. Defaults to all levels except
#'   \code{"Background"}.
#' @param r_max Maximum radius. Defaults to one quarter of the smaller window
#'   side.
#' @param n_r Number of radii.
#' @param correction_K Edge correction for K, passed to \code{spatstat.explore}.
#'   Aliases such as \code{"isot"} and \code{"best"} are supported.
#' @param correction_G Edge correction for G, passed to \code{spatstat.explore}.
#' @param correction_L Edge correction for L, passed to \code{spatstat.explore}.
#'   Aliases such as \code{"isot"} and \code{"best"} are supported.
#' @param correction_pcf Edge correction for the pair correlation function,
#'   passed to \code{spatstat.explore}. Aliases such as \code{"isot"} and
#'   \code{"best"} are supported.
#' @param win Optional \code{owin} window when \code{data} is a data.frame.
#' @param params Optional parameter list with \code{cell_names},
#'   \code{univar_strength}, \code{cluster_scale}, and \code{R}. May also contain
#'   \code{extra_factors} or legacy \code{extra_shift_mat}/\code{extra_scale},
#'   and \code{label_mode} (default \code{"exclusive"}; use
#'   \code{"independent"} to compute targets for independent-label simulations).
#'   For exclusive-label hotspot pairs (one \code{sigma = 0} type and one
#'   clustered type with nonzero cross-correlation), the analytic Gaussian-Cox
#'   target does not apply and theoretical L/K/pcf values are returned as
#'   \code{NA}.
#' @param reference Null reference for the degree-of-clustering contrast:
#'   \code{"theoretical"} (default) uses homogeneous-CSR values
#'   (\eqn{\pi r^2} for K, \eqn{r} for L, and the theoretical/empirical G CSR
#'   curve), while \code{"exact"} uses the permutation-null expectation with
#'   locations fixed and labels randomized. The exact K and L references are the
#'   all-cell K and its Besag L transform. The exact univariate G reference is
#'   the closed-form expectation over all label permutations, and the exact
#'   bivariate G reference is the corresponding disjoint-label cross-G
#'   expectation (Wrobel & Song, 2024; Soupir et al., 2025). Exact G requires raw
#'   radii (\code{correction_G = "none"}). See Details.
#' @param ... Additional arguments passed to \code{CalculateSpatialStats} by
#'   the \code{CalculateK()}, \code{CalculateG()}, and \code{CalculateL()}
#'   wrappers.
#'
#' @return A data.frame with columns \code{stat}, \code{r}, \code{value},
#'   \code{theoretical}, \code{csr}, \code{clustering}, \code{diff},
#'   \code{type_i}, \code{type_j}, \code{pair}, \code{kind}, \code{sim},
#'   \code{reference}, \code{reference_used}, \code{csr_theoretical}, and
#'   \code{csr_exact}. \code{csr} is the selected reference, \code{clustering}
#'   is \code{value - csr}, and \code{reference_used} records whether an exact
#'   reference was actually available for that row.
#'
#' @details The \code{reference} choice only changes the null contrast
#'   (\code{csr}, \code{clustering}), not the observed statistic or the fitted
#'   M-LGCP \code{theoretical} curve. Exact K/L references reuse the same edge
#'   correction as the pair-specific statistic. Exact G currently requires
#'   \code{correction_G = "none"} because the closed-form permutation mean is
#'   defined for the raw nearest-neighbour estimator; it covers both univariate
#'   G and disjoint-label bivariate Gcross. Exact references are not
#'   implemented for \code{pcf}; requesting one issues a warning and uses the
#'   theoretical reference instead. Exact K/L references also fall back to the
#'   theoretical reference when they cannot be computed for a pair (for example,
#'   with too few points); \code{reference_used} reports the fallback.
#'
#' @references
#' Wrobel J, Song H. A robust, scalable K-statistic for quantifying immune cell
#' clustering in spatial proteomics data. arXiv:2412.08498.
#'
#' Soupir AC, Manley BJ, Peres LC, Fridley BL, Wrobel J. Exact expectation of
#' complete spatial randomness for nearest neighbor G(r): a scalable alternative
#' to permutations. bioRxiv 2025.06.11.659088. doi:10.1101/2025.06.11.659088.
#'
#' @export
CalculateSpatialStats <- function(data, stats = c("K", "G"), cell_names = NULL,
                                  r_max = NULL, n_r = 50,
                                  correction_K = "trans", correction_G = "none",
                                  correction_L = "trans", correction_pcf = "trans",
                                  win = NULL, params = NULL,
                                  reference = c("theoretical", "exact")) {
  reference <- match.arg(reference)
  allowed_stats <- c("K", "G", "L", "pcf")
  stats <- unique(as.character(stats))
  if (length(stats) == 0L || any(!stats %in% allowed_stats)) {
    stop("`stats` must be a non-empty subset of: ", paste(allowed_stats, collapse = ", "))
  }
  if (is.list(data) && !inherits(data, "ppp") && !is.data.frame(data)) {
    out <- lapply(seq_along(data), function(i) {
      res <- CalculateSpatialStats(data[[i]], stats = stats, cell_names = cell_names,
                                   r_max = r_max, n_r = n_r,
                                   correction_K = correction_K, correction_G = correction_G,
                                   correction_L = correction_L, correction_pcf = correction_pcf,
                                   win = win, params = params, reference = reference)
      res$sim <- i
      res
    })
    return(do.call(rbind, out))
  }
  if (is.data.frame(data)) {
    if (!all(c("x", "y", "cell_type") %in% names(data))) stop("`data` must have x, y, cell_type.")
    if (is.null(win)) win <- spatstat.geom::owin(range(data$x), range(data$y))
    pp <- spatstat.geom::ppp(data$x, data$y, window = win, marks = factor(data$cell_type))
  } else if (inherits(data, "ppp")) {
    pp <- data
    win <- spatstat.geom::Window(pp)
  } else {
    stop("`data` must be a ppp, data.frame, or list.")
  }
  if (is.null(cell_names)) cell_names <- setdiff(levels(spatstat.geom::marks(pp)), "Background")
  if (is.null(r_max)) r_max <- min(diff(win$xrange), diff(win$yrange)) * 0.25
  out <- list()
  if ("K" %in% stats) {
    Kdf <- compute_all_K(pp, cell_names, r_max = r_max, n_r = n_r, correction = correction_K)
    Kdf$stat <- "K"
    Kdf$value <- Kdf$K
    Kdf$theoretical <- NA_real_
    if (!is.null(params)) {
      for (pr in unique(Kdf$pair)) {
        idx <- Kdf$pair == pr
        ii <- match(Kdf$type_i[idx][1], params$cell_names)
        jj <- match(Kdf$type_j[idx][1], params$cell_names)
        if (.params_hotspot_theory_unavailable(params, ii, jj)) next
        if (!is.null(params$extra_factors) && length(params$extra_factors) > 0) {
          Lr <- theoretical_L_minus_r_factors(Kdf$r[idx], params$univar_strength,
            params$cluster_scale, params$R, params$extra_factors, ii, jj)
          Kdf$theoretical[idx] <- pi * (Lr + Kdf$r[idx])^2
        } else if (!is.null(params$extra_shift_mat)) {
          Lr <- theoretical_L_minus_r_extended(Kdf$r[idx], params$univar_strength,
            params$cluster_scale, params$R, params$extra_shift_mat,
            params$extra_scale, ii, jj)
          Kdf$theoretical[idx] <- pi * (Lr + Kdf$r[idx])^2
        } else {
          Kdf$theoretical[idx] <- theoretical_K(Kdf$r[idx], params$univar_strength[ii], params$univar_strength[jj], params$cluster_scale[ii], params$cluster_scale[jj], params$R[ii, jj])
        }
      }
    }
    Kdf$diff <- Kdf$value - Kdf$theoretical
    Kdf$csr_theoretical <- pi * Kdf$r^2
    Kdf$csr_exact <- Kdf$K_reference_exact
    Kdf$reference <- reference
    if (reference == "exact") {
      use_exact <- is.finite(Kdf$csr_exact)
      Kdf$reference_used <- ifelse(use_exact, "exact", "theoretical")
      Kdf$csr <- ifelse(use_exact, Kdf$csr_exact, Kdf$csr_theoretical)
    } else {
      Kdf$reference_used <- "theoretical"
      Kdf$csr <- Kdf$csr_theoretical
    }
    Kdf$clustering <- Kdf$value - Kdf$csr
    out[[length(out) + 1]] <- Kdf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind", "reference", "reference_used", "csr_theoretical", "csr_exact")]
  }
  if ("G" %in% stats) {
    Gdf <- compute_all_G(pp, cell_names, r_max = r_max, n_r = n_r,
                         correction = correction_G,
                         exact_reference = reference == "exact")
    Gdf$stat <- "G"
    Gdf$value <- Gdf$G
    Gdf$theoretical <- Gdf$G_theo
    Gdf$diff <- Gdf$value - Gdf$theoretical
    Gdf$csr_theoretical <- Gdf$G_theo
    Gdf$csr_exact <- Gdf$G_reference_exact
    Gdf$reference <- reference
    if (reference == "exact") {
      use_exact <- is.finite(Gdf$csr_exact)
      Gdf$reference_used <- ifelse(use_exact, "exact", "theoretical")
      Gdf$csr <- ifelse(use_exact, Gdf$csr_exact, Gdf$csr_theoretical)
    } else {
      Gdf$reference_used <- "theoretical"
      Gdf$csr <- Gdf$csr_theoretical
    }
    Gdf$clustering <- Gdf$value - Gdf$csr
    out[[length(out) + 1]] <- Gdf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind", "reference", "reference_used", "csr_theoretical", "csr_exact")]
  }
  if ("L" %in% stats) {
    Ldf <- compute_all_L(pp, cell_names, r_max = r_max, n_r = n_r, correction = correction_L)
    Ldf$stat <- "L"
    Ldf$value <- Ldf$L_minus_r + Ldf$r
    Ldf$theoretical <- NA_real_
    if (!is.null(params)) {
      for (pr in unique(Ldf$pair)) {
        idx <- Ldf$pair == pr
        ii <- match(Ldf$type_i[idx][1], params$cell_names)
        jj <- match(Ldf$type_j[idx][1], params$cell_names)
        if (.params_hotspot_theory_unavailable(params, ii, jj)) next
        if (!is.null(params$extra_factors) && length(params$extra_factors) > 0) {
          Ldf$theoretical[idx] <- theoretical_L_minus_r_factors(Ldf$r[idx],
            params$univar_strength, params$cluster_scale, params$R,
            params$extra_factors, ii, jj) + Ldf$r[idx]
        } else if (!is.null(params$extra_shift_mat)) {
          Ldf$theoretical[idx] <- theoretical_L_minus_r_extended(Ldf$r[idx],
            params$univar_strength, params$cluster_scale, params$R,
            params$extra_shift_mat, params$extra_scale, ii, jj) + Ldf$r[idx]
        } else {
          Ldf$theoretical[idx] <- theoretical_L_minus_r(Ldf$r[idx], params$univar_strength[ii], params$univar_strength[jj], params$cluster_scale[ii], params$cluster_scale[jj], params$R[ii, jj]) + Ldf$r[idx]
        }
      }
    }
    Ldf$diff <- Ldf$value - Ldf$theoretical
    Ldf$csr_theoretical <- Ldf$r
    Ldf$csr_exact <- Ldf$L_reference_exact
    Ldf$reference <- reference
    if (reference == "exact") {
      use_exact <- is.finite(Ldf$csr_exact)
      Ldf$reference_used <- ifelse(use_exact, "exact", "theoretical")
      Ldf$csr <- ifelse(use_exact, Ldf$csr_exact, Ldf$csr_theoretical)
    } else {
      Ldf$reference_used <- "theoretical"
      Ldf$csr <- Ldf$csr_theoretical
    }
    Ldf$clustering <- Ldf$value - Ldf$csr
    out[[length(out) + 1]] <- Ldf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind", "reference", "reference_used", "csr_theoretical", "csr_exact")]
  }
  if ("pcf" %in% stats) {
    if (reference == "exact") {
      warning("Exact reference is not implemented for the pair correlation function; using the theoretical CSR value of 1.", call. = FALSE)
    }
    pdf <- compute_all_pcf(pp, cell_names, r_max = r_max, n_r = n_r, correction = correction_pcf)
    pdf$stat <- "pcf"
    pdf$value <- pdf$pcf
    pdf$theoretical <- NA_real_
    if (!is.null(params)) {
      for (pr in unique(pdf$pair)) {
        idx <- pdf$pair == pr
        ii <- match(pdf$type_i[idx][1], params$cell_names)
        jj <- match(pdf$type_j[idx][1], params$cell_names)
        if (.params_hotspot_theory_unavailable(params, ii, jj)) next
        if (!is.null(params$extra_factors) && length(params$extra_factors) > 0) {
          pdf$theoretical[idx] <- theoretical_pcf_factors(pdf$r[idx],
            params$univar_strength, params$cluster_scale, params$R,
            params$extra_factors, ii, jj)
        } else if (!is.null(params$extra_shift_mat)) {
          pdf$theoretical[idx] <- theoretical_pcf_extended(pdf$r[idx],
            params$univar_strength, params$cluster_scale, params$R,
            params$extra_shift_mat, params$extra_scale, ii, jj)
        } else {
          pdf$theoretical[idx] <- theoretical_pcf(pdf$r[idx], params$univar_strength[ii], params$univar_strength[jj], params$cluster_scale[ii], params$cluster_scale[jj], params$R[ii, jj])
        }
      }
    }
    pdf$diff <- pdf$value - pdf$theoretical
    pdf$csr_theoretical <- 1
    pdf$csr_exact <- NA_real_
    pdf$reference <- reference
    pdf$reference_used <- "theoretical"
    pdf$csr <- pdf$csr_theoretical
    pdf$clustering <- pdf$value - pdf$csr
    out[[length(out) + 1]] <- pdf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind", "reference", "reference_used", "csr_theoretical", "csr_exact")]
  }
  res <- do.call(rbind, out)
  res$sim <- NA_integer_
  res
}

#' @rdname CalculateSpatialStats
#' @export
CalculateK <- function(data, ...) CalculateSpatialStats(data, stats = "K", ...)
#' @rdname CalculateSpatialStats
#' @export
CalculateG <- function(data, ...) CalculateSpatialStats(data, stats = "G", ...)
#' @rdname CalculateSpatialStats
#' @export
CalculateL <- function(data, ...) CalculateSpatialStats(data, stats = "L", ...)

# ------------------------------------------------------------------------------
# Parameter extraction
# ------------------------------------------------------------------------------
#' Estimate multitype simulation parameters from observed data
#'
#' Fits univariate clustering strength (\code{sigma}), cluster scale
#' (\code{phi}), and pairwise shifts of the M-LGCP engine to an observed marked
#' point pattern. The default statistic is the pair correlation function
#' (\code{"pcf"}), which had the best combined parameter recovery in staging.
#' \code{"K"} and \code{"L"} are also available. Pairs where one type is not
#' univariately clustered use hotspot-exclusion detection from L(r).
#'
#' @param data A \code{ppp} or data.frame with \code{x}, \code{y}, and
#'   \code{cell_type}.
#' @param foreground_types Cell types to model. Defaults to all marks except
#'   \code{background_label}.
#' @param background_label Label of the background class.
#' @param win Optional \code{owin} for a data.frame input.
#' @param r_max Maximum radius. Defaults to 20 percent of the smaller window
#'   side.
#' @param n_r Number of radii.
#' @param sig_threshold Minimum estimated sigma to treat a type as clustered.
#' @param rho_threshold Minimum absolute correlation to keep a pairwise shift.
#' @param stat Statistic used for fitting: \code{"pcf"} (default),
#'   \code{"K"}, or \code{"L"}.
#' @param correction Edge correction passed to spatstat; aliases such as
#'   \code{"isot"} and \code{"best"} are supported.
#' @param use_cpp Logical; use compiled L-curve quadrature when available.
#' @param extra_scales Optional numeric vector of user-chosen Gaussian
#'   correlation scales (in window units) for multi-scale covariance factors.
#'   When supplied, one rank-one \code{extra_factors} loading vector per scale
#'   is estimated jointly with \code{sigma} and \code{phi}, keeping the base
#'   correlation matrix \code{R} fixed at the base-model estimate. The selected
#'   \code{stat} is fitted across all unique univariate and bivariate curves,
#'   each normalized by its observed RMS. Scales are not automatically chosen
#'   and duplicate scales are not allowed. Loadings for types estimated with
#'   \code{sigma = 0} are held at zero, and exclusive-label hotspot pairs
#'   (one flat type and one clustered type with nonzero base correlation) are
#'   excluded from the loading fit because they have no analytic
#'   Gaussian-Cox target.
#' @param extra_loading_bounds Length-2 finite numeric vector giving the lower
#'   and upper bounds for each estimated loading. Defaults to \code{c(-2.5, 2.5)}.
#'
#' @return A list with estimated \code{lambda} (rounded to 4 significant
#'   digits), \code{abundances}, \code{univar_strength}, \code{cluster_scale},
#'   \code{shift_mat}, \code{R}, \code{cell_names}, \code{extra_factors}
#'   (\code{NULL} unless \code{extra_scales} is supplied), \code{min_dist}
#'   (observed minimum nearest-neighbour distance among all cells, or \code{NA}
#'   when fewer than two cells are present), empirical statistics, and the
#'   method used. \code{min_dist} is returned for the user to apply explicitly
#'   to \code{GenerateCellTypes()}; it is not applied automatically. In
#'   \code{empirical_stats}, theoretical L/K/pcf values are \code{NA} for
#'   exclusive-label hotspot pairs, whose target is not represented by the
#'   analytic Gaussian-Cox curves.
#'
#' @export
EstimateSimulationParameters <- function(data, foreground_types = NULL,
                                         background_label = "Background",
                                         win = NULL, r_max = NULL, n_r = 40,
                                         sig_threshold = 0.20, rho_threshold = 0.12,
                                         stat = c("pcf", "K", "L"),
                                         correction = "trans", use_cpp = TRUE,
                                         extra_scales = NULL,
                                         extra_loading_bounds = c(-2.5, 2.5)) {
  stat <- match.arg(stat)
  extra_scales <- .validate_extra_scales(extra_scales)
  if (!is.null(extra_scales)) {
    extra_loading_bounds <- .validate_loading_bounds(extra_loading_bounds)
  }
  if (is.data.frame(data)) {
    if (!all(c("x", "y", "cell_type") %in% names(data))) stop("`data` must have x, y, cell_type.")
    if (is.null(win)) win <- spatstat.geom::owin(range(data$x), range(data$y))
    pp <- spatstat.geom::ppp(data$x, data$y, window = win, marks = factor(data$cell_type))
  } else if (inherits(data, "ppp")) {
    pp <- data
    win <- spatstat.geom::Window(pp)
  } else {
    stop("`data` must be a ppp or data.frame.")
  }
  min_dist_hat <- if (spatstat.geom::npoints(pp) >= 2L) {
    min(spatstat.geom::nndist(pp))
  } else {
    NA_real_
  }
  all_marks <- unique(as.character(spatstat.geom::marks(pp)))
  if (is.null(foreground_types)) foreground_types <- setdiff(all_marks, background_label)
  K <- length(foreground_types)
  if (K < 1) stop("No foreground cell types found.")
  absent <- setdiff(foreground_types, all_marks)
  if (length(absent) > 0) {
    stop("Foreground type(s) not present in the data: ", paste(absent, collapse = ", "))
  }
  area_w <- spatstat.geom::area.owin(win)
  lambda_hat <- spatstat.geom::npoints(pp) / area_w
  abund_hat <- vapply(foreground_types, function(ct) mean(spatstat.geom::marks(pp) == ct), numeric(1))
  if (is.null(r_max)) r_max <- min(diff(win$xrange), diff(win$yrange)) * 0.20
  r_seq <- seq(0, r_max, length.out = n_r)
  W_min <- min(diff(win$xrange), diff(win$yrange))

  # L-based estimates are used for the hotspot-exclusion pairs and as the L method.
  l_est <- extract_sim_params(pp, foreground_types = foreground_types,
                              background_label = background_label, win = win,
                              r_max = r_max, n_r = n_r,
                              sig_threshold = sig_threshold, rho_threshold = rho_threshold,
                              correction = correction, use_cpp = use_cpp)

  safe_sum <- function(x) {
    x[!is.finite(x)] <- NA_real_
    val <- sum(x, na.rm = TRUE)
    if (!is.finite(val)) val <- 1e10
    val
  }

  fit_uni <- function(type) {
    sub_pp <- pp[spatstat.geom::marks(pp) == type]
    if (stat == "L") return(c(l_est$univar_strength[match(type, foreground_types)], l_est$cluster_scale[match(type, foreground_types)]))
    if (stat == "K") {
      K_obj <- tryCatch(spatstat.explore::Kest(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
      if (is.null(K_obj)) return(c(0, NA))
      emp <- .spatstat_correction_value(K_obj, correction)
      if (is.null(emp)) return(c(0, NA))
      obj <- function(par) {
        theo <- theoretical_K(r_seq, par[1], par[1], par[2], par[2], 1)
        safe_sum((emp - theo)^2)
      }
    } else {
      g_obj <- tryCatch(spatstat.explore::pcf(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
      if (is.null(g_obj)) return(c(0, NA))
      emp <- .spatstat_correction_value(g_obj, correction)
      if (is.null(emp)) return(c(0, NA))
      obj <- function(par) {
        theo <- theoretical_pcf(r_seq, par[1], par[1], par[2], par[2], 1)
        w <- 1 / (theo + 0.05)
        safe_sum(w * (emp - theo)^2)
      }
    }
    fit <- stats::optim(c(1.0, W_min * 0.06), obj, method = "L-BFGS-B",
                        lower = c(0.0, W_min * 0.01), upper = c(3.0, W_min * 0.25))
    if (fit$par[1] >= sig_threshold) c(fit$par[1], fit$par[2]) else c(0, NA)
  }

  sigma_hat <- numeric(K)
  phi_hat <- rep(NA_real_, K)
  for (i in seq_len(K)) {
    fit <- fit_uni(foreground_types[i])
    sigma_hat[i] <- fit[1]
    phi_hat[i] <- fit[2]
  }
  valid_phis <- phi_hat[is.finite(phi_hat)]
  default_phi <- if (length(valid_phis) > 0) stats::median(valid_phis) else round(W_min * 0.065, 3)
  phi_hat[!is.finite(phi_hat)] <- default_phi

  shift_hat <- l_est$shift_mat
  if (stat != "L" && K >= 2) {
    for (i in seq_len(K - 1)) {
      for (j in (i + 1):K) {
        ti <- foreground_types[i]
        tj <- foreground_types[j]
        si <- sigma_hat[i]
        sj <- sigma_hat[j]
        if (si > 0 && sj > 0) {
          if (stat == "K") {
            K_obj <- tryCatch(spatstat.explore::Kcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
            if (is.null(K_obj)) next
            emp <- .spatstat_correction_value(K_obj, correction)
            if (is.null(emp)) next
            obj <- function(rho) {
              theo <- theoretical_K(r_seq, si, sj, phi_hat[i], phi_hat[j], rho)
              safe_sum((emp - theo)^2)
            }
          } else {
            g_obj <- tryCatch(spatstat.explore::pcfcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
            if (is.null(g_obj)) next
            emp <- .spatstat_correction_value(g_obj, correction)
            if (is.null(emp)) next
            obj <- function(rho) {
              theo <- theoretical_pcf(r_seq, si, sj, phi_hat[i], phi_hat[j], rho)
              w <- 1 / (theo + 0.05)
              safe_sum(w * (emp - theo)^2)
            }
          }
          fit_b <- stats::optimize(obj, interval = c(-1, 1))
          rho_est <- fit_b$minimum
          if (abs(rho_est) >= rho_threshold) {
            shift_hat[i, j] <- shift_hat[j, i] <- round(0.5 * (1 - rho_est), 3)
          }
        }
      }
    }
  }

  R_hat <- shift_to_cor(shift_hat)$R
  extra_factors_hat <- NULL
  if (!is.null(extra_scales)) {
    extra_fit <- .fit_extra_factor_loadings(
      pp = pp, foreground_types = foreground_types,
      r_max = r_max, n_r = n_r, stat = stat, correction = correction,
      sigma_start = sigma_hat, phi_start = phi_hat, R = R_hat,
      extra_scales = extra_scales, loading_bounds = extra_loading_bounds
    )
    sigma_hat <- extra_fit$univar_strength
    phi_hat <- extra_fit$cluster_scale
    extra_factors_hat <- lapply(extra_fit$extra_factors, function(f) {
      f$loading <- round(f$loading, 4)
      f
    })
  }

  params <- list(
    cell_names = foreground_types,
    univar_strength = sigma_hat,
    cluster_scale = phi_hat,
    R = R_hat,
    label_mode = "exclusive"
  )
  if (!is.null(extra_factors_hat)) params$extra_factors <- extra_factors_hat
  stats_df <- CalculateSpatialStats(pp, stats = stat, cell_names = foreground_types,
                                    r_max = r_max, n_r = n_r, params = params,
                                    correction_L = correction, correction_K = correction,
                                    correction_pcf = correction)
  abund_out <- round(abund_hat, 4)
  if (abs(sum(abund_hat) - 1) < 1e-8) abund_out <- abund_out / sum(abund_out)
  list(
    win = win,
    lambda = signif(lambda_hat, 4),
    abundances = abund_out,
    univar_strength = round(sigma_hat, 3),
    cluster_scale = round(phi_hat, 3),
    shift_mat = shift_hat,
    R = R_hat,
    extra_factors = extra_factors_hat,
    min_dist = min_dist_hat,
    cell_names = foreground_types,
    empirical_stats = stats_df,
    method = stat
  )
}

#' Get built-in multitype simulation presets
#'
#' @return A named list of parameter lists for the five designed validation
#'   scenarios plus a five-type tumour microenvironment example.
#'
#' @export
GetPresetScenarios <- function() get_preset_scenarios()
