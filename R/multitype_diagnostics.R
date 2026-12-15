# ==============================================================================
# multitype_diagnostics.R
# K/G/L diagnostics and parameter extraction for the staging engine.
# ==============================================================================

# ------------------------------------------------------------------------------
# Empirical Ripley K (univariate and bivariate)
# ------------------------------------------------------------------------------
compute_all_K <- function(pp, cell_names, r_max = 2.0, n_r = 50, correction = "trans") {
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
        K_obj <- tryCatch(spatstat.explore::Kest(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
        if (!is.null(K_obj)) val <- K_obj[[correction]]
      } else if (i != j && ni >= 3 && nj >= 3) {
        K_obj <- tryCatch(spatstat.explore::Kcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
        if (!is.null(K_obj)) val <- K_obj[[correction]]
      }
      results[[length(results) + 1]] <- data.frame(
        r = r_seq, K = val, type_i = ti, type_j = tj,
        pair = pair_label, kind = kind, stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, results)
}

# ------------------------------------------------------------------------------
# Empirical nearest-neighbour G (univariate and bivariate)
# ------------------------------------------------------------------------------
compute_all_G <- function(pp, cell_names, r_max = 2.0, n_r = 50, correction = "none") {
  win <- spatstat.geom::Window(pp)
  safe_rmax <- min(r_max, min(diff(win$xrange), diff(win$yrange)) * 0.25)
  r_seq <- seq(0, safe_rmax, length.out = n_r)
  K <- length(cell_names)
  results <- list()
  g_col <- if (correction == "none") "raw" else correction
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
      if (i == j && ni >= 5) {
        sub_pp <- pp[spatstat.geom::marks(pp) == ti]
        G_obj <- tryCatch(spatstat.explore::Gest(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
        if (!is.null(G_obj)) {
          val <- G_obj[[g_col]]
          theo <- G_obj$theo
        }
      } else if (i != j && ni >= 3 && nj >= 3) {
        G_obj <- tryCatch(spatstat.explore::Gcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
        if (!is.null(G_obj)) {
          val <- G_obj[[g_col]]
          theo <- G_obj$theo
        }
      }
      results[[length(results) + 1]] <- data.frame(
        r = r_seq, G = val, G_theo = theo, type_i = ti, type_j = tj,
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
        if (!is.null(g_obj)) val <- g_obj[[correction]]
      } else if (i != j && ni >= 3 && nj >= 3) {
        g_obj <- tryCatch(spatstat.explore::pcfcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
        if (!is.null(g_obj)) val <- g_obj[[correction]]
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
#' @param correction_K Edge correction for K.
#' @param correction_G Edge correction for G.
#' @param correction_L Edge correction for L.
#' @param correction_pcf Edge correction for the pair correlation function.
#' @param win Optional \code{owin} window when \code{data} is a data.frame.
#' @param params Optional parameter list with \code{cell_names},
#'   \code{univar_strength}, \code{cluster_scale}, and \code{R}.
#' @param ... Additional arguments passed to \code{CalculateSpatialStats}.
#'
#' @return A data.frame with columns \code{stat}, \code{r}, \code{value},
#'   \code{theoretical}, \code{csr}, \code{clustering}, \code{diff},
#'   \code{type_i}, \code{type_j}, \code{pair}, \code{kind}, and \code{sim}.
#'
#' @export
CalculateSpatialStats <- function(data, stats = c("K", "G"), cell_names = NULL,
                                  r_max = NULL, n_r = 50,
                                  correction_K = "trans", correction_G = "none",
                                  correction_L = "trans", correction_pcf = "trans",
                                  win = NULL, params = NULL) {
  if (is.list(data) && !inherits(data, "ppp") && !is.data.frame(data)) {
    out <- lapply(seq_along(data), function(i) {
      res <- CalculateSpatialStats(data[[i]], stats = stats, cell_names = cell_names,
                                   r_max = r_max, n_r = n_r,
                                   correction_K = correction_K, correction_G = correction_G,
                                   correction_L = correction_L, correction_pcf = correction_pcf,
                                   win = win, params = params)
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
        if (!is.null(params$extra_shift_mat)) {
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
    Kdf$csr <- pi * Kdf$r^2
    Kdf$clustering <- Kdf$value - Kdf$csr
    out[[length(out) + 1]] <- Kdf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind")]
  }
  if ("G" %in% stats) {
    Gdf <- compute_all_G(pp, cell_names, r_max = r_max, n_r = n_r, correction = correction_G)
    Gdf$stat <- "G"
    Gdf$value <- Gdf$G
    Gdf$theoretical <- Gdf$G_theo
    Gdf$diff <- Gdf$value - Gdf$theoretical
    Gdf$csr <- Gdf$theoretical
    Gdf$clustering <- Gdf$value - Gdf$csr
    out[[length(out) + 1]] <- Gdf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind")]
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
        if (!is.null(params$extra_shift_mat)) {
          Ldf$theoretical[idx] <- theoretical_L_minus_r_extended(Ldf$r[idx],
            params$univar_strength, params$cluster_scale, params$R,
            params$extra_shift_mat, params$extra_scale, ii, jj) + Ldf$r[idx]
        } else {
          Ldf$theoretical[idx] <- theoretical_L_minus_r(Ldf$r[idx], params$univar_strength[ii], params$univar_strength[jj], params$cluster_scale[ii], params$cluster_scale[jj], params$R[ii, jj]) + Ldf$r[idx]
        }
      }
    }
    Ldf$diff <- Ldf$value - Ldf$theoretical
    Ldf$csr <- Ldf$r
    Ldf$clustering <- Ldf$value - Ldf$csr
    out[[length(out) + 1]] <- Ldf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind")]
  }
  if ("pcf" %in% stats) {
    pdf <- compute_all_pcf(pp, cell_names, r_max = r_max, n_r = n_r, correction = correction_pcf)
    pdf$stat <- "pcf"
    pdf$value <- pdf$pcf
    pdf$theoretical <- NA_real_
    if (!is.null(params)) {
      for (pr in unique(pdf$pair)) {
        idx <- pdf$pair == pr
        ii <- match(pdf$type_i[idx][1], params$cell_names)
        jj <- match(pdf$type_j[idx][1], params$cell_names)
        if (!is.null(params$extra_shift_mat)) {
          pdf$theoretical[idx] <- theoretical_pcf_extended(pdf$r[idx],
            params$univar_strength, params$cluster_scale, params$R,
            params$extra_shift_mat, params$extra_scale, ii, jj)
        } else {
          pdf$theoretical[idx] <- theoretical_pcf(pdf$r[idx], params$univar_strength[ii], params$univar_strength[jj], params$cluster_scale[ii], params$cluster_scale[jj], params$R[ii, jj])
        }
      }
    }
    pdf$diff <- pdf$value - pdf$theoretical
    pdf$csr <- 1
    pdf$clustering <- pdf$value - pdf$csr
    out[[length(out) + 1]] <- pdf[, c("stat", "r", "value", "theoretical", "csr", "clustering", "diff", "type_i", "type_j", "pair", "kind")]
  }
  do.call(rbind, out)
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
#' @param correction Edge correction passed to spatstat.
#' @param use_cpp Logical; use compiled L-curve quadrature when available.
#'
#' @return A list with estimated \code{lambda} (rounded to 4 significant
#'   digits), \code{abundances}, \code{univar_strength}, \code{cluster_scale},
#'   \code{shift_mat}, \code{cell_names}, empirical statistics, and the method
#'   used.
#'
#' @export
EstimateSimulationParameters <- function(data, foreground_types = NULL,
                                         background_label = "Background",
                                         win = NULL, r_max = NULL, n_r = 40,
                                         sig_threshold = 0.20, rho_threshold = 0.12,
                                         stat = c("pcf", "K", "L"),
                                         correction = "trans", use_cpp = TRUE) {
  stat <- match.arg(stat)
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
  all_marks <- levels(spatstat.geom::marks(pp))
  if (is.null(foreground_types)) foreground_types <- setdiff(all_marks, background_label)
  K <- length(foreground_types)
  if (K < 1) stop("No foreground cell types found.")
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
      emp <- K_obj[[correction]]
      obj <- function(par) {
        theo <- theoretical_K(r_seq, par[1], par[1], par[2], par[2], 1)
        safe_sum((emp - theo)^2)
      }
    } else {
      g_obj <- tryCatch(spatstat.explore::pcf(sub_pp, r = r_seq, correction = correction), error = function(e) NULL)
      if (is.null(g_obj)) return(c(0, NA))
      emp <- g_obj[[correction]]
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
            emp <- K_obj[[correction]]
            obj <- function(rho) {
              theo <- theoretical_K(r_seq, si, sj, phi_hat[i], phi_hat[j], rho)
              safe_sum((emp - theo)^2)
            }
          } else {
            g_obj <- tryCatch(spatstat.explore::pcfcross(pp, i = ti, j = tj, r = r_seq, correction = correction), error = function(e) NULL)
            if (is.null(g_obj)) next
            emp <- g_obj[[correction]]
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

  params <- list(
    cell_names = foreground_types,
    univar_strength = sigma_hat,
    cluster_scale = phi_hat,
    R = shift_to_cor(shift_hat)$R
  )
  stats_df <- CalculateSpatialStats(pp, stats = stat, cell_names = foreground_types,
                                    r_max = r_max, n_r = n_r, params = params)
  list(
    win = win,
    lambda = signif(lambda_hat, 4),
    abundances = round(abund_hat, 4),
    univar_strength = round(sigma_hat, 3),
    cluster_scale = round(phi_hat, 3),
    shift_mat = shift_hat,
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
