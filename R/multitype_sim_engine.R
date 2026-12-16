# ==============================================================================
# multitype_sim_engine.R
# Multi-Type Spatial Point Pattern Simulator (up to 5+ cell types + Background)
# Compatible with spatstat & scSpatialSIM / spatialTIME workflows
# ==============================================================================

# This file is sourced by the staging scripts. All spatstat/stats functions are
# namespace-qualified so the file can also be moved into the package.

# ------------------------------------------------------------------------------
# 1. Nearest PSD Correlation Matrix (Higham Alternating Projections)
# ------------------------------------------------------------------------------
nearest_corr_matrix <- function(A, tol = 1e-8, max_iter = 100) {
  K <- nrow(A)
  if (K <= 1) return(matrix(1, 1, 1))
  Y <- 0.5 * (A + t(A))
  diag(Y) <- 1
  dS <- matrix(0, K, K)

  for (iter in seq_len(max_iter)) {
    R <- Y - dS
    eig <- eigen(R, symmetric = TRUE)
    vals <- pmax(eig$values, 1e-7)
    X <- eig$vectors %*% diag(vals, nrow = K) %*% t(eig$vectors)
    dS <- X - R
    Y_new <- X
    diag(Y_new) <- 1
    if (max(abs(Y_new - Y)) < tol) {
      Y <- Y_new
      break
    }
    Y <- Y_new
  }

  Y <- 0.5 * (Y + t(Y))
  eig <- eigen(Y, symmetric = TRUE)
  if (min(eig$values) < 0) {
    vals <- pmax(eig$values, 1e-7)
    Y <- eig$vectors %*% diag(vals, nrow = K) %*% t(eig$vectors)
    d <- sqrt(diag(Y))
    Y <- Y / outer(d, d)
  }
  diag(Y) <- 1
  Y
}

# ------------------------------------------------------------------------------
# 2. Convert K x K Shift Matrix ([0, 1] and -1 = Independent) -> PSD Correlation
# ------------------------------------------------------------------------------
shift_to_cor <- function(shift_mat) {
  K <- nrow(shift_mat)
  stopifnot(ncol(shift_mat) == K)

  R_target <- diag(1, K)
  is_indep <- matrix(FALSE, K, K)

  for (i in seq_len(K)) {
    for (j in seq_len(K)) {
      if (i == j) next
      s <- shift_mat[i, j]
      if (is.na(s) || s < 0) {
        R_target[i, j] <- 0
        is_indep[i, j] <- TRUE
      } else {
        s_clamped <- min(max(s, 0), 1)
        R_target[i, j] <- 1 - 2 * s_clamped
      }
    }
  }
  R_target <- 0.5 * (R_target + t(R_target))
  diag(R_target) <- 1

  min_eig <- min(eigen(R_target, symmetric = TRUE, only.values = TRUE)$values)
  was_projected <- min_eig < -1e-7

  R_psd <- if (was_projected) nearest_corr_matrix(R_target) else R_target

  # Effective shift matrix corresponding to R_psd
  eff_shift <- matrix(0, K, K)
  for (i in seq_len(K)) {
    for (j in seq_len(K)) {
      if (i == j) {
        eff_shift[i, j] <- 0
      } else if (abs(R_psd[i, j]) < 1e-4 && is_indep[i, j]) {
        eff_shift[i, j] <- -1
      } else {
        eff_shift[i, j] <- round(0.5 * (1 - R_psd[i, j]), 3)
      }
    }
  }

  list(
    R = R_psd,
    R_target = R_target,
    effective_shift = eff_shift,
    was_projected = was_projected,
    max_cor_deviation = max(abs(R_psd - R_target))
  )
}

# ------------------------------------------------------------------------------
# 3. Fast Spectral Sampler for Correlated 2D Stationary Gaussian Random Fields
#    Uses 2x padded periodic FFT to avoid wrap-around edge artifacts.
#    Supports per-type spatial scales phi_k while preserving exact cross-cov!
# ------------------------------------------------------------------------------
sample_correlated_grf <- function(win, phi_vec, R, n_grid = 128) {
  K <- nrow(R)
  xr <- win$xrange
  yr <- win$yrange
  Wx <- diff(xr)
  Wy <- diff(yr)

  M <- 2 * n_grid
  dx <- (2 * Wx) / M
  dy <- (2 * Wy) / M

  # FFT frequency grids
  idx <- c(0:(M / 2 - 1), -(M / 2):-1)
  kx <- 2 * pi * idx / (M * dx)
  ky <- 2 * pi * idx / (M * dy)
  k2 <- outer(kx^2, ky^2, "+")

  # Factor R = L %*% t(L)
  eig <- eigen(R, symmetric = TRUE)
  vals <- pmax(eig$values, 0)
  L_mat <- eig$vectors %*% diag(sqrt(vals), nrow = K)

  # K independent 2D white noise fields in Fourier space
  W_hats <- lapply(seq_len(K), function(k) {
    stats::fft(matrix(stats::rnorm(M * M), nrow = M, ncol = M))
  })

  fields <- vector("list", K)
  for (k in seq_len(K)) {
    mixed_hat <- matrix(0 + 0i, nrow = M, ncol = M)
    for (m in seq_len(K)) {
      if (abs(L_mat[k, m]) > 1e-12) {
        mixed_hat <- mixed_hat + L_mat[k, m] * W_hats[[m]]
      }
    }
    phi_k <- max(phi_vec[k], 1e-4)
    # Spectral density of 2D Gaussian covariance C(r) = exp(-r^2 / (2 * phi^2))
    S_k <- 2 * pi * phi_k^2 * exp(-0.5 * phi_k^2 * k2)
    S_k <- S_k / sum(S_k) * (M * M)

    field_full <- Re(stats::fft(mixed_hat * sqrt(pmax(S_k, 0)), inverse = TRUE)) / (M * M)
    fields[[k]] <- field_full[seq_len(n_grid), seq_len(n_grid)]
  }

  list(
    fields = fields,
    x_grid = seq(xr[1], xr[2], length.out = n_grid),
    y_grid = seq(yr[1], yr[2], length.out = n_grid),
    xr = xr,
    yr = yr,
    n_grid = n_grid
  )
}

# Fast vectorized bilinear interpolation from regular grid to (x, y)
interp_grid_pts <- function(field, x, y, xr, yr) {
  ng <- nrow(field)
  u <- (x - xr[1]) / diff(xr) * (ng - 1) + 1
  v <- (y - yr[1]) / diff(yr) * (ng - 1) + 1
  u <- pmin(pmax(u, 1), ng - 1e-9)
  v <- pmin(pmax(v, 1), ng - 1e-9)

  i0 <- floor(u)
  j0 <- floor(v)
  du <- u - i0
  dv <- v - j0

  (1 - du) * (1 - dv) * field[cbind(i0, j0)] +
    du * (1 - dv) * field[cbind(i0 + 1, j0)] +
    (1 - du) * dv * field[cbind(i0, j0 + 1)] +
    du * dv * field[cbind(i0 + 1, j0 + 1)]
}

# Pure-R fallback for hard-core thinning (slow; used only when C++ is unavailable).
thin_hardcore_r <- function(x, y, min_dist) {
  n <- length(x)
  keep <- rep(FALSE, n)
  if (min_dist <= 0) return(rep(TRUE, n))
  ax <- numeric(n)
  ay <- numeric(n)
  m <- 0L
  d2 <- min_dist^2
  for (i in seq_len(n)) {
    if (m > 0) {
      idx <- seq_len(m)
      if (any((ax[idx] - x[i])^2 + (ay[idx] - y[i])^2 < d2)) next
    }
    m <- m + 1L
    ax[m] <- x[i]
    ay[m] <- y[i]
    keep[i] <- TRUE
  }
  keep
}

# Convert a shift value to a correlation using the same convention as shift_to_cor.
.shift_to_rho <- function(s) {
  if (is.na(s) || s < 0) return(0)
  1 - 2 * min(max(s, 0), 1)
}

# Validate and canonicalize user-supplied multi-scale covariance components.
# Each component is list(scale = positive, loading = length-K) for a rank-one
# factor or list(scale = positive, covariance = K x K PSD matrix). Components at
# the same scale are combined by summing their covariance matrices.
.normalize_extra_factors <- function(extra_factors, K) {
  if (is.null(extra_factors)) return(list())
  if (!is.list(extra_factors)) {
    stop("`extra_factors` must be a list of components, each with `scale` and `loading` or `covariance`.")
  }
  if (length(extra_factors) == 0) return(list())

  out <- list()
  for (idx in seq_along(extra_factors)) {
    comp <- extra_factors[[idx]]
    if (!is.list(comp) || is.null(comp$scale)) {
      stop("Each component of `extra_factors` must be a list with a `scale`.")
    }
    s <- comp$scale
    if (!is.numeric(s) || length(s) != 1 || !is.finite(s) || s <= 0) {
      stop("Each `extra_factors` component needs one positive finite `scale`.")
    }
    has_loading <- !is.null(comp$loading)
    has_covariance <- !is.null(comp$covariance)
    if (has_loading == has_covariance) {
      stop("Each `extra_factors` component must supply exactly one of `loading` or `covariance`.")
    }

    if (has_loading) {
      a <- comp$loading
      if (!is.numeric(a) || length(a) != K || any(!is.finite(a))) {
        stop("Each `loading` must be a finite numeric vector of length K (the number of cell types).")
      }
      B <- tcrossprod(as.numeric(a))
    } else {
      B <- comp$covariance
      if (!is.matrix(B) || !is.numeric(B) || nrow(B) != K || ncol(B) != K) {
        stop("Each `covariance` must be a K x K numeric matrix.")
      }
      if (any(!is.finite(B))) {
        stop("Each `covariance` matrix must contain finite values.")
      }
      if (max(abs(B - t(B))) > 1e-8) {
        stop("Each `covariance` matrix must be symmetric.")
      }
      B <- 0.5 * (B + t(B))
      ev <- eigen(B, symmetric = TRUE)
      if (min(ev$values) < -1e-8) {
        stop("Each `covariance` matrix must be positive semidefinite.")
      }
      if (min(ev$values) < 0) {
        ev$values <- pmax(ev$values, 0)
        B <- ev$vectors %*% diag(ev$values, nrow = K) %*% t(ev$vectors)
      }
    }
    if (max(abs(B)) < 1e-12) next

    matched <- FALSE
    if (length(out) > 0) {
      for (j in seq_along(out)) {
        if (abs(out[[j]]$scale - s) <= 1e-10 * max(1, abs(s), abs(out[[j]]$scale))) {
          out[[j]]$covariance <- out[[j]]$covariance + B
          matched <- TRUE
          break
        }
      }
    }
    if (!matched) {
      out[[length(out) + 1L]] <- list(scale = as.numeric(s), covariance = B)
    }
  }
  out
}

.extra_factor_total_variance <- function(extra_factors, K) {
  v <- rep(1, K)
  if (length(extra_factors) > 0) {
    for (fac in extra_factors) v <- v + diag(fac$covariance)
  }
  v
}

.extra_factor_cov <- function(u, a, b, extra_factors) {
  if (length(extra_factors) == 0) return(rep(0, length(u)))
  total <- rep(0, length(u))
  for (fac in extra_factors) {
    total <- total + fac$covariance[a, b] * exp(-(u^2) / (2 * fac$scale^2))
  }
  total
}

# Correlation at zero distance implied by the base covariance plus all extra
# factor components. Used by the exclusive-label hotspot rules, which need the
# total cross-type association before radius-specific decay is applied.
.extra_factor_cor_zero <- function(phi, R, extra_factors) {
  K <- length(phi)
  v <- .extra_factor_total_variance(extra_factors, K)
  out <- matrix(0, K, K)
  for (i in seq_len(K)) {
    for (j in seq_len(K)) {
      out[i, j] <- (.extended_base_cov(0, i, j, phi, R) +
                      .extra_factor_cov(0, i, j, extra_factors)) / sqrt(v[i] * v[j])
    }
  }
  out
}

# Determine whether a fitted/parameter pair uses the exclusive-label hotspot
# rule that lies outside the analytic Gaussian-Cox target. When one type has
# sigma = 0 and the other is clustered with non-negligible cross-correlation,
# the simulator uses hotspot exclusion/attraction; the analytic target is not
# available and callers must mark it NA instead of reporting a flat curve.
.params_hotspot_theory_unavailable <- function(params, i, j) {
  if (i == j || is.null(params)) return(FALSE)
  if (identical(params$label_mode, "independent")) return(FALSE)
  sigma <- params$univar_strength
  if (is.null(sigma) || length(sigma) < max(i, j)) return(FALSE)
  if (is.na(sigma[i]) || is.na(sigma[j]) ||
      !xor(sigma[i] > 0, sigma[j] > 0)) return(FALSE)
  R <- params$R
  if (is.null(R) || !is.matrix(R) || nrow(R) < max(i, j) || ncol(R) < max(i, j)) return(FALSE)
  cross <- R
  if (!is.null(params$extra_factors) && length(params$extra_factors) > 0 &&
      !is.null(params$cluster_scale) && length(params$cluster_scale) >= length(sigma)) {
    cross <- tryCatch(
      .extra_factor_cor_zero(params$cluster_scale, R, params$extra_factors),
      error = function(e) R
    )
  }
  is.finite(cross[i, j]) && abs(cross[i, j]) > 1e-6
}

# Add multi-scale latent Gaussian fields from canonical extra_factors. Each
# factor contributes a covariance matrix at its own Gaussian scale. Fields are
# added on the raw standardized-GRF scale; the caller divides all fields by the
# deterministic total standard deviation (sqrt(1 + diag(B_total))).
sample_extra_factor_fields <- function(grf, win, n_grid, extra_factors) {
  if (length(extra_factors) == 0) return(grf)
  K <- length(grf$fields)
  for (fac in extra_factors) {
    B <- fac$covariance
    ev <- eigen(B, symmetric = TRUE)
    keep <- ev$values > 1e-10
    if (!any(keep)) next
    vals <- ev$values[keep]
    A <- ev$vectors[, keep, drop = FALSE] %*% diag(sqrt(vals), nrow = length(vals))
    q <- ncol(A)
    sf <- sample_correlated_grf(
      win = win, phi_vec = rep(fac$scale, q),
      R = diag(q), n_grid = n_grid
    )
    for (j in seq_len(q)) {
      wfield <- sf$fields[[j]]
      for (k in seq_len(K)) {
        if (abs(A[k, j]) > 1e-12) {
          grf$fields[[k]] <- grf$fields[[k]] + A[k, j] * wfield
        }
      }
    }
  }
  grf
}

# Add independent pair-specific random fields at an extra spatial scale.
# Positive rho adds a shared component (attraction at that scale); negative rho
# adds opposite-sign loadings (segregation at that scale).
add_extra_grf_components <- function(grf, win, n_grid, extra_shift_mat, extra_scale) {
  K <- nrow(extra_shift_mat)
  extra_info <- list()
  if (K < 2) return(list(grf = grf, extra_info = extra_info))
  scale_matrix <- is.matrix(extra_scale)
  for (i in seq_len(K - 1)) {
    for (j in (i + 1):K) {
      rho <- .shift_to_rho(extra_shift_mat[i, j])
      if (abs(rho) < 1e-8) next
      phi_extra <- if (scale_matrix) extra_scale[i, j] else extra_scale
      if (!is.finite(phi_extra) || phi_extra <= 0) {
        stop("`extra_scale` must be positive for every pair used by `extra_shift_mat`.")
      }
      wgrf <- sample_correlated_grf(win = win, phi_vec = phi_extra,
                                    R = matrix(1, 1, 1), n_grid = n_grid)
      wfield <- wgrf$fields[[1]]
      a_i <- sqrt(abs(rho))
      a_j <- sign(rho) * a_i
      grf$fields[[i]] <- grf$fields[[i]] + a_i * wfield
      grf$fields[[j]] <- grf$fields[[j]] + a_j * wfield
      extra_info[[paste(i, j, sep = "_")]] <- list(i = i, j = j, rho = rho, scale = phi_extra)
    }
  }
  list(grf = grf, extra_info = extra_info)
}

# Build intensity multipliers m_k(x) on points and/or grid, including the
# hotspot-focused exclusion/attraction rules for univariately unclustered types.
build_multitype_multipliers <- function(Z, Z_grid, univar_strength, R,
                                        hotspot_quantile, hot_q = NULL,
                                        use_hotspot = TRUE, cross_cor = R) {
  K <- length(univar_strength)
  if (!is.matrix(cross_cor) || nrow(cross_cor) != K || ncol(cross_cor) != K) {
    cross_cor <- R
  }
  n_grid <- nrow(Z_grid[[1]])
  n_pts <- if (is.null(Z)) 0L else nrow(Z)
  m_pts <- if (is.null(Z)) NULL else matrix(1, nrow = n_pts, ncol = K)
  m_grid <- lapply(seq_len(K), function(k) matrix(1, n_grid, n_grid))
  for (k in seq_len(K)) {
    if (univar_strength[k] > 0) {
      if (!is.null(Z)) {
        m_pts[, k] <- exp(univar_strength[k] * pmin(pmax(Z[, k], -4), 4))
      }
      m_grid[[k]] <- exp(univar_strength[k] * pmin(pmax(Z_grid[[k]], -4), 4))
    }
  }
  if (!use_hotspot) {
    return(list(m_pts = m_pts, m_grid = m_grid, hot_q = hot_q))
  }
  clustered_idx <- which(univar_strength > 0)
  hot_q_out <- hot_q
  if (length(clustered_idx) > 0) {
    if (is.null(hot_q_out)) {
      hot_q_out <- list()
      for (j in clustered_idx) {
        q_vec <- if (is.null(Z)) as.vector(Z_grid[[j]]) else Z[, j]
        hot_q_out[[as.character(j)]] <- as.numeric(stats::quantile(q_vec, probs = hotspot_quantile, names = FALSE))
      }
    }
    hot_grid <- list()
    hot_pts <- if (is.null(Z)) NULL else list()
    for (j in clustered_idx) {
      qj <- hot_q_out[[as.character(j)]]
      hot_grid[[as.character(j)]] <- 1 / (1 + exp(-(Z_grid[[j]] - qj) / 0.30))
      if (!is.null(Z)) {
        hot_pts[[as.character(j)]] <- 1 / (1 + exp(-(Z[, j] - qj) / 0.30))
      }
    }
    for (k in seq_len(K)) {
      if (univar_strength[k] == 0) {
        excl_p <- if (is.null(Z)) NULL else rep(0, n_pts)
        excl_g <- matrix(0, n_grid, n_grid)
        has_excl <- FALSE
        for (j in clustered_idx) {
          rho_kj <- cross_cor[k, j]
          if (rho_kj < -1e-6) {
            strength <- (-rho_kj) * 0.95
            excl_g <- 1 - (1 - excl_g) * (1 - strength * hot_grid[[as.character(j)]])
            if (!is.null(Z)) {
              excl_p <- 1 - (1 - excl_p) * (1 - strength * hot_pts[[as.character(j)]])
            }
            has_excl <- TRUE
          } else if (rho_kj > 1e-6) {
            m_grid[[k]] <- m_grid[[k]] * exp(rho_kj * univar_strength[j] * pmin(pmax(Z_grid[[j]], -4), 4))
            if (!is.null(Z)) {
              m_pts[, k] <- m_pts[, k] * exp(rho_kj * univar_strength[j] * pmin(pmax(Z[, j], -4), 4))
            }
          }
        }
        if (has_excl) {
          m_grid[[k]] <- m_grid[[k]] * (1 - excl_g)
          if (!is.null(Z)) m_pts[, k] <- m_pts[, k] * (1 - excl_p)
        }
      }
    }
  }
  list(m_pts = m_pts, m_grid = m_grid, hot_q = hot_q_out)
}

# ------------------------------------------------------------------------------
# 4. Main Multi-Type Point Pattern Simulator
# ------------------------------------------------------------------------------
simulate_multitype_cells <- function(
    win = spatstat.geom::owin(c(0, 10), c(0, 10)),
    lambda = 50,                            # total cell intensity per unit area
    abundances = c(0.10, 0.05, 0.01),       # target marginal proportions (sum < 1)
    univar_strength = c(1.2, 0.0, 0.0),     # sigma_k >= 0 (0 = no univ clustering)
    cluster_scale = 0.65,                   # scalar or length-K vector phi_k
    shift_mat = NULL,                       # K x K symmetric in [-1,1]; <0 indep, 0..1 R=1-2s
    cell_names = NULL,                      # optional character names
    base_pts = NULL,                        # optional real coordinates data.frame(x, y)
    gridded = FALSE,                        # optional gridded layout (e.g., Visium)
    n_grid = 128,                           # latent GRF resolution
    hotspot_quantile = 0.80,                # core area quantile for non-univ segregation
    seed = NULL,
    cores = 1,                              # reserved for the C++/OpenMP port
    store_grids = TRUE,                     # keep probability grids for plotting
    use_cpp = TRUE,                         # use compiled hot loops when available
    label_mode = c("exclusive", "independent"),
    n_cells = NULL,                         # exact total base points (optional)
    label_counts = NULL,                    # exact foreground counts (exclusive mode)
    min_dist = NULL,                        # hard-core inhibition distance (optional)
    extra_shift_mat = NULL,                 # extra pair-specific shift at another scale
    extra_scale = NULL,                     # scale for extra pair fields
    extra_factors = NULL                    # user-specified multi-scale covariance factors
) {
  if (!is.null(seed)) set.seed(seed)
  label_mode <- match.arg(label_mode)

  if (!spatstat.geom::is.owin(win)) stop("`win` must be a spatstat owin object.")
  if (!is.null(lambda) && (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda) || lambda <= 0)) {
    stop("`lambda` must be a single positive number.")
  }

  K <- length(abundances)
  if (K < 1) stop("`abundances` must contain at least one cell type.")
  if (any(!is.finite(abundances)) || any(abundances <= 0) || sum(abundances) > 1 + 1e-8) {
    stop("Each abundance must be > 0 and sum(abundances) must be <= 1.")
  }
  if (sum(abundances) >= 1 - 1e-8 && label_mode == "exclusive" && is.null(label_counts)) {
    stop("In exclusive mode sum(abundances) must be < 1 unless `label_counts` is supplied (no background).")
  }
  if (length(univar_strength) == 1) univar_strength <- rep(univar_strength, K)
  if (length(cluster_scale) == 1) cluster_scale <- rep(cluster_scale, K)
  if (length(univar_strength) != K || any(!is.finite(univar_strength)) || any(univar_strength < 0)) {
    stop("`univar_strength` must be a single value or a length-K vector of non-negative numbers.")
  }
  if (length(cluster_scale) != K || any(!is.finite(cluster_scale)) || any(cluster_scale <= 0)) {
    stop("`cluster_scale` must be a single value or a length-K vector of positive numbers.")
  }

  if (is.null(cell_names)) cell_names <- paste0("Type_", seq_len(K))
  if (length(cell_names) != K || anyDuplicated(cell_names) || any(cell_names == "Background")) {
    stop("`cell_names` must be K unique names and must not include \"Background\".")
  }

  if (is.null(shift_mat)) {
    shift_mat <- matrix(-1, K, K)
    diag(shift_mat) <- 0
  }
  if (!is.matrix(shift_mat) || nrow(shift_mat) != K || ncol(shift_mat) != K) {
    stop("`shift_mat` must be a K x K matrix.")
  }
  if (any(!is.finite(shift_mat)) || any(shift_mat < -1 | shift_mat > 1)) {
    stop("`shift_mat` entries must be in [-1, 1].")
  }
  if (max(abs(shift_mat - t(shift_mat))) > 1e-8) {
    stop("`shift_mat` must be symmetric.")
  }

  extra_factors <- .normalize_extra_factors(extra_factors, K)
  if (length(extra_factors) > 0 && !is.null(extra_shift_mat)) {
    stop("Use either `extra_factors` or the legacy `extra_shift_mat`/`extra_scale`, not both.")
  }
  if (length(extra_factors) > 0 && !is.null(extra_scale)) {
    stop("`extra_scale` only applies to the legacy `extra_shift_mat` interface; specify `scale` inside each `extra_factors` component.")
  }
  if (!is.null(extra_shift_mat)) {
    if (!is.matrix(extra_shift_mat) || nrow(extra_shift_mat) != K || ncol(extra_shift_mat) != K) {
      stop("`extra_shift_mat` must be a K x K matrix.")
    }
    if (any(!is.finite(extra_shift_mat)) || any(extra_shift_mat < -1 | extra_shift_mat > 1)) {
      stop("`extra_shift_mat` entries must be in [-1, 1].")
    }
    if (max(abs(extra_shift_mat - t(extra_shift_mat))) > 1e-8) {
      stop("`extra_shift_mat` must be symmetric.")
    }
    if (is.null(extra_scale)) stop("`extra_scale` is required when `extra_shift_mat` is supplied.")
    if (is.matrix(extra_scale)) {
      if (nrow(extra_scale) != K || ncol(extra_scale) != K) {
        stop("`extra_scale` matrix must be K x K.")
      }
      vals <- extra_scale[!is.na(extra_scale)]
      if (any(!is.finite(vals)) || any(vals <= 0)) stop("`extra_scale` entries must be positive.")
    } else if (!is.numeric(extra_scale) || length(extra_scale) != 1 ||
               !is.finite(extra_scale) || extra_scale <= 0) {
      stop("`extra_scale` must be a positive scalar or K x K matrix.")
    }
  }

  if (!is.null(min_dist)) {
    if (!is.numeric(min_dist) || length(min_dist) != 1 || !is.finite(min_dist) || min_dist < 0) {
      stop("`min_dist` must be a single non-negative number.")
    }
    if (min_dist == 0) min_dist <- NULL
  }

  if (!is.null(n_cells)) {
    if (!is.numeric(n_cells) || length(n_cells) != 1 || !is.finite(n_cells) || n_cells < 1) {
      stop("`n_cells` must be a single positive number.")
    }
    n_cells <- as.integer(round(n_cells))
    if (!is.null(base_pts)) stop("Use either `base_pts` or `n_cells`, not both.")
    if (label_mode == "independent") {
      stop("`n_cells` is not supported with `label_mode = 'independent'`; the Cox process determines its own point count.")
    }
  }

  if (!is.null(label_counts)) {
    if (label_mode == "independent") {
      stop("`label_counts` is not supported with `label_mode = 'independent'`.")
    }
    if (!is.numeric(label_counts) || length(label_counts) != K ||
        any(!is.finite(label_counts)) || any(label_counts < 0) ||
        any(label_counts != round(label_counts))) {
      stop("`label_counts` must be a length-K vector of non-negative integers.")
    }
    label_counts <- as.integer(round(label_counts))
    if (sum(label_counts) <= 0) stop("`label_counts` must contain at least one cell.")
    if (is.null(base_pts) && is.null(n_cells)) n_cells <- sum(label_counts)
    if (!is.null(n_cells) && sum(label_counts) > n_cells) {
      stop("`sum(label_counts)` must be <= `n_cells`.")
    }
  }

  if (label_mode == "independent") {
    if (!is.null(base_pts)) stop("`label_mode = 'independent'` does not use `base_pts`; omit it.")
    if (isTRUE(gridded)) stop("`label_mode = 'independent'` does not support `gridded = TRUE`.")
  }

  if (!is.numeric(n_grid) || length(n_grid) != 1 || !is.finite(n_grid) || n_grid < 16) {
    stop("`n_grid` must be a single number >= 16.")
  }
  n_grid <- as.integer(n_grid)
  if (!is.numeric(hotspot_quantile) || length(hotspot_quantile) != 1 ||
      !is.finite(hotspot_quantile) || hotspot_quantile <= 0 || hotspot_quantile >= 1) {
    stop("`hotspot_quantile` must be a single number in (0, 1).")
  }
  if (!is.numeric(cores) || length(cores) != 1 || !is.finite(cores) || cores < 1) {
    stop("`cores` must be a single positive number.")
  }
  cores <- as.integer(cores)
  if (!is.logical(store_grids) || length(store_grids) != 1 || is.na(store_grids)) {
    stop("`store_grids` must be TRUE or FALSE.")
  }
  if (use_cpp && !exists("interp_grid_pts_cpp", mode = "function")) {
    warning("Compiled C++ helpers are not loaded; falling back to the R implementation.")
    use_cpp <- FALSE
  }

  if (!is.null(base_pts)) {
    if (!is.data.frame(base_pts) || !all(c("x", "y") %in% names(base_pts))) {
      stop("`base_pts` must be a data.frame with columns `x` and `y`.")
    }
    if (any(!is.finite(base_pts$x)) || any(!is.finite(base_pts$y))) {
      stop("`base_pts` contains non-finite coordinates.")
    }
    if (any(!spatstat.geom::inside.owin(base_pts$x, base_pts$y, win))) {
      stop("`base_pts` contains points outside `win`.")
    }
  }

  grid_res <- max(diff(win$xrange), diff(win$yrange)) / n_grid
  min_scale <- min(cluster_scale)
  if (length(extra_factors) > 0) {
    min_scale <- min(min_scale, vapply(extra_factors, function(f) f$scale, numeric(1)))
  }
  if (min_scale < 2 * grid_res) {
    if (length(extra_factors) > 0) {
      warning("`n_grid` may be too coarse for the smallest `cluster_scale` or `extra_factors` scale; increase `n_grid`.")
    } else {
      warning("`n_grid` may be too coarse for the smallest `cluster_scale`; increase `n_grid`.")
    }
  }

  # 1. Convert shift matrix -> valid PSD correlation matrix
  cor_info <- shift_to_cor(shift_mat)
  R <- cor_info$R
  has_extra <- length(extra_factors) > 0

  # 1b. Independent-Cox (non-exclusive) mode: each type is its own Cox process
  # and the types are combined as a marked superposition with no Background
  # competition and no label saturation. The candidate process is homogeneous at
  # an upper-bound rate and is thinned by the summed type/background intensity.
  if (label_mode == "independent") {
    grf <- sample_correlated_grf(win = win, phi_vec = cluster_scale, R = R, n_grid = n_grid)
    extra_info <- list()
    if (has_extra) {
      grf <- sample_extra_factor_fields(grf, win, n_grid, extra_factors)
      extra_info <- lapply(extra_factors, function(f) {
        list(scale = f$scale, covariance = f$covariance)
      })
    } else if (!is.null(extra_shift_mat)) {
      ex <- add_extra_grf_components(grf, win, n_grid, extra_shift_mat, extra_scale)
      grf <- ex$grf
      extra_info <- ex$extra_info
    }
    Z_grid <- vector("list", K)
    if (has_extra) {
      total_var <- .extra_factor_total_variance(extra_factors, K)
      for (k in seq_len(K)) {
        Z_grid[[k]] <- grf$fields[[k]] / sqrt(total_var[k])
        grf$fields[[k]] <- Z_grid[[k]]
      }
    } else {
      for (k in seq_len(K)) {
        fk <- grf$fields[[k]]
        mu <- mean(fk)
        sd <- stats::sd(as.vector(fk))
        if (!is.finite(sd) || sd < 1e-12) sd <- 1
        Z_grid[[k]] <- (fk - mu) / sd
        grf$fields[[k]] <- Z_grid[[k]]
      }
    }
    # Independent labels are a marked superposition of the correlated Cox
    # fields: each type's intensity uses only its own field and sigma. The
    # hotspot-exclusion branch is an exclusive-label rule and is disabled here,
    # so sigma = 0 gives a flat homogeneous intensity consistent with the
    # analytic Gaussian-Cox L curves.
    mult_g <- build_multitype_multipliers(NULL, Z_grid, univar_strength, R,
                                          hotspot_quantile, use_hotspot = FALSE)
    norm_k <- vapply(seq_len(K), function(k) mean(mult_g$m_grid[[k]]), numeric(1))
    if (any(!is.finite(norm_k)) || any(norm_k <= 0)) stop("Could not normalize a type intensity field.")
    m_grid <- lapply(seq_len(K), function(k) mult_g$m_grid[[k]] / norm_k[k])
    lambda_bg <- lambda * max(0, 1 - sum(abundances))
    lambda_grid <- lambda_bg + lambda * Reduce("+", lapply(seq_len(K), function(k) abundances[k] * m_grid[[k]]))
    lambda_max <- max(lambda_grid)
    if (!is.finite(lambda_max) || lambda_max <= 0) stop("Could not determine a finite maximum candidate intensity.")
    pp_cand <- spatstat.random::rpoispp(lambda = lambda_max, win = win)
    x <- pp_cand$x
    y <- pp_cand$y
    n_pts <- length(x)
    if (n_pts == 0) stop("Independent mode produced no candidate points; check lambda.")
    Z_pts <- matrix(0, nrow = n_pts, ncol = K)
    for (k in seq_len(K)) {
      Z_pts[, k] <- if (use_cpp) {
        interp_grid_pts_cpp(grf$fields[[k]], x, y, grf$xr, grf$yr)
      } else {
        interp_grid_pts(grf$fields[[k]], x, y, grf$xr, grf$yr)
      }
    }
    mult_p <- build_multitype_multipliers(Z_pts, Z_grid, univar_strength, R,
                                          hotspot_quantile,
                                          hot_q = mult_g$hot_q,
                                          use_hotspot = FALSE)
    m_pts <- mult_p$m_pts
    for (k in seq_len(K)) m_pts[, k] <- m_pts[, k] / norm_k[k]
    int_types <- lambda * sweep(m_pts, 2, abundances, "*")
    total_lab <- lambda_bg + rowSums(int_types)
    p_type <- int_types / lambda_max
    p_bg <- rep(lambda_bg / lambda_max, n_pts)
    p_drop <- pmax(1 - p_bg - rowSums(p_type), 0)
    full_probs <- cbind(p_bg, p_type, p_drop)
    full_probs[full_probs < 0] <- 0
    full_probs <- full_probs / pmax(rowSums(full_probs), 1e-12)
    lab_idx <- if (use_cpp) {
      sample_labels_cpp(full_probs)
    } else {
      cum_p <- t(apply(full_probs, 1, cumsum))
      u <- stats::runif(nrow(full_probs))
      max.col(u < cum_p, ties.method = "first")
    }
    keep_cell <- lab_idx != (K + 2L)
    x <- x[keep_cell]
    y <- y[keep_cell]
    lab_idx <- lab_idx[keep_cell]
    n_pts <- length(x)
    if (n_pts == 0) stop("Independent mode produced no labeled cells; check lambda and abundances.")
    probs <- p_type[keep_cell, , drop = FALSE]
    all_levels <- c("Background", cell_names)
    labels <- factor(all_levels[lab_idx], levels = all_levels)
    # Hard-core thinning is applied after labels in independent mode. Thinning
    # the oversampled homogeneous candidate cloud before labels would starve
    # the realized counts because most candidates would later be dropped anyway.
    if (!is.null(min_dist) && n_pts > 0) {
      ord <- sample.int(n_pts)
      keep_hc <- if (use_cpp) {
        thin_hardcore_cpp(x[ord], y[ord], min_dist)
      } else {
        thin_hardcore_r(x[ord], y[ord], min_dist)
      }
      x <- x[ord][keep_hc]
      y <- y[ord][keep_hc]
      labels <- labels[ord][keep_hc]
      probs <- probs[ord, , drop = FALSE][keep_hc, , drop = FALSE]
      n_pts <- length(x)
      if (n_pts == 0) {
        stop("Independent mode produced no labeled cells after `min_dist` thinning; check lambda, abundances and min_dist.")
      }
    }
    if (store_grids) {
      prob_grids <- lapply(seq_len(K), function(k) {
        lambda * abundances[k] * m_grid[[k]] / pmax(lambda_grid, 1e-12)
      })
      names(prob_grids) <- cell_names
    } else {
      prob_grids <- NULL
    }
    pp <- spatstat.geom::ppp(x = x, y = y, window = win, marks = labels)
    df <- data.frame(x = x, y = y, cell_type = as.character(labels), stringsAsFactors = FALSE)
    for (k in seq_len(K)) df[[cell_names[k]]] <- as.integer(labels == cell_names[k])
    realized_abund <- prop.table(table(labels))
    return(list(
      ppp = pp,
      df = df,
      probs = probs,
      prob_grids = prob_grids,
      x_grid = grf$x_grid,
      y_grid = grf$y_grid,
      realized_abundances = realized_abund,
      cap_fraction = 0,
      converged = TRUE,
      n_points = n_pts,
      seed = seed,
      cor_info = cor_info,
      params = list(
        win = win,
        lambda = lambda,
        lambda_realized = n_pts / spatstat.geom::area.owin(win),
        abundances = abundances,
        univar_strength = univar_strength,
        cluster_scale = cluster_scale,
        shift_mat = shift_mat,
        cell_names = cell_names,
        n_grid = n_grid,
        hotspot_quantile = hotspot_quantile,
        gridded = gridded,
        cores = cores,
        store_grids = store_grids,
        use_cpp = use_cpp,
        label_mode = label_mode,
        min_dist = min_dist,
        extra_shift_mat = extra_shift_mat,
        extra_scale = extra_scale,
        extra_factors = extra_factors,
        extra_info = extra_info,
        seed = seed,
        call = match.call()
      )
    ))
  }

  # 2. Generate (or reuse) base cell locations
  if (!is.null(base_pts)) {
    x <- base_pts$x
    y <- base_pts$y
  } else if (!is.null(n_cells)) {
    pp_base <- spatstat.random::runifpoint(n = n_cells, win = win)
    x <- pp_base$x
    y <- pp_base$y
  } else if (gridded) {
    area_w <- spatstat.geom::area.owin(win)
    n_target <- round(lambda * area_w)
    side_n <- max(2, round(sqrt(n_target)))
    gx <- seq(win$xrange[1], win$xrange[2], length.out = side_n)
    gy <- seq(win$yrange[1], win$yrange[2], length.out = side_n)
    grid_df <- expand.grid(x = gx, y = gy)
    inside <- spatstat.geom::inside.owin(grid_df$x, grid_df$y, win)
    x <- grid_df$x[inside]
    y <- grid_df$y[inside]
  } else {
    pp_base <- spatstat.random::rpoispp(lambda = lambda, win = win)
    x <- pp_base$x
    y <- pp_base$y
  }
  if (!is.null(min_dist) && length(x) > 0) {
    ord <- sample.int(length(x))
    keep_hc <- if (use_cpp) {
      thin_hardcore_cpp(x[ord], y[ord], min_dist)
    } else {
      thin_hardcore_r(x[ord], y[ord], min_dist)
    }
    x <- x[ord][keep_hc]
    y <- y[ord][keep_hc]
  }
  if (!is.null(label_counts) && sum(label_counts) > length(x)) {
    stop("`sum(label_counts)` exceeds the number of base points after optional hard-core thinning.")
  }
  n_pts <- length(x)

  # 3. Sample correlated stationary GRFs and evaluate at cell locations & grid
  grf <- sample_correlated_grf(win = win, phi_vec = cluster_scale, R = R, n_grid = n_grid)
  extra_info <- list()
  if (has_extra) {
    grf <- sample_extra_factor_fields(grf, win, n_grid, extra_factors)
    extra_info <- lapply(extra_factors, function(f) {
      list(scale = f$scale, covariance = f$covariance)
    })
  } else if (!is.null(extra_shift_mat)) {
    ex <- add_extra_grf_components(grf, win, n_grid, extra_shift_mat, extra_scale)
    grf <- ex$grf
    extra_info <- ex$extra_info
  }
  Z <- matrix(0, nrow = n_pts, ncol = K)
  Z_grid <- vector("list", K)
  cross_cor <- R

  if (has_extra) {
    total_var <- .extra_factor_total_variance(extra_factors, K)
    for (k in seq_len(K)) grf$fields[[k]] <- grf$fields[[k]] / sqrt(total_var[k])
    for (k in seq_len(K)) {
      Z[, k] <- if (use_cpp) {
        interp_grid_pts_cpp(grf$fields[[k]], x, y, grf$xr, grf$yr)
      } else {
        interp_grid_pts(grf$fields[[k]], x, y, grf$xr, grf$yr)
      }
      Z_grid[[k]] <- grf$fields[[k]]
    }
    cross_cor <- .extra_factor_cor_zero(cluster_scale, R, extra_factors)
  } else {
    for (k in seq_len(K)) {
      zk <- if (use_cpp) {
        interp_grid_pts_cpp(grf$fields[[k]], x, y, grf$xr, grf$yr)
      } else {
        interp_grid_pts(grf$fields[[k]], x, y, grf$xr, grf$yr)
      }
      mu_z <- mean(zk)
      sd_z <- stats::sd(zk)
      if (sd_z < 1e-12) sd_z <- 1
      Z[, k] <- (zk - mu_z) / sd_z
      Z_grid[[k]] <- (grf$fields[[k]] - mu_z) / sd_z
    }
  }

  # 4-5. Build spatial intensity multipliers m_k(x) >= 0 on points and grid,
  # including hotspot-focused exclusion/attraction for non-clustered types.
  mult <- build_multitype_multipliers(Z, Z_grid, univar_strength, R, hotspot_quantile,
                                      cross_cor = cross_cor)
  m_pts <- mult$m_pts
  m_grid <- mult$m_grid

  # 6. Exact marginal abundance calibration (background absorbs variation; no softmax repulsion!)
  calib_abund <- if (!is.null(label_counts)) label_counts / n_pts else abundances
  if (use_cpp) {
    cal <- calibrate_probs_cpp(m_pts, calib_abund)
    probs <- cal$probs
    c_scale <- cal$c_scale
    cap_fraction <- cal$cap_fraction
    converged <- cal$converged
  } else {
    c_scale <- calib_abund / colMeans(m_pts)
    converged <- FALSE
    for (iter in seq_len(120)) {
      raw_p <- sweep(m_pts, 2, c_scale, "*")
      tot_p <- rowSums(raw_p)
      cap_factor <- ifelse(tot_p > 1, 1 / tot_p, 1)
      probs <- raw_p * cap_factor
      mean_p <- colMeans(probs)
      if (max(abs(mean_p - calib_abund)) < 1e-7) {
        converged <- TRUE
        break
      }
      c_scale <- c_scale * (calib_abund / pmax(mean_p, 1e-12))
    }
    cap_fraction <- mean(rowSums(sweep(m_pts, 2, c_scale, "*")) > 1)
  }
  if (!converged) warning("Marginal abundance calibration did not converge; check the target abundances.")

  # Grid probability surfaces for visualization
  if (store_grids) {
    prob_grids <- lapply(seq_len(K), function(k) m_grid[[k]] * c_scale[k])
    tot_g <- Reduce("+", prob_grids)
    cap_g <- ifelse(tot_g > 1, 1 / tot_g, 1)
    prob_grids <- lapply(prob_grids, function(pg) pg * cap_g)
    names(prob_grids) <- cell_names
  } else {
    prob_grids <- NULL
  }

  # 7. Sample mutually exclusive cell labels (Background + Type_1..Type_K)
  if (!is.null(label_counts)) {
    # Exact foreground counts by sequential weighted allocation without
    # replacement; remaining points become Background.
    labels_idx <- rep(1L, n_pts)
    remaining <- seq_len(n_pts)
    type_order <- if (K > 1) sample.int(K) else 1L
    for (k in type_order) {
      need <- label_counts[k]
      if (need <= 0) next
      if (need > length(remaining)) stop("Not enough remaining points for `label_counts`.")
      w <- pmax(m_pts[remaining, k], 0)
      if (sum(w) <= 0) stop("A type has zero selection weight for exact `label_counts`; check parameters.")
      pick <- if (need == length(remaining)) seq_along(remaining) else
        sample.int(length(remaining), size = need, replace = FALSE, prob = w)
      chosen <- remaining[pick]
      labels_idx[chosen] <- k + 1L
      remaining <- remaining[-pick]
    }
    lab_idx <- labels_idx
    cap_fraction <- 0
    converged <- TRUE
  } else {
    p_bg <- pmax(1 - rowSums(probs), 0)
    full_probs <- cbind(p_bg, probs)
    full_probs <- full_probs / rowSums(full_probs)
    lab_idx <- if (use_cpp) {
      sample_labels_cpp(full_probs)
    } else {
      cum_p <- t(apply(full_probs, 1, cumsum))
      u <- stats::runif(n_pts)
      max.col(u < cum_p, ties.method = "first")
    }
  }
  all_levels <- c("Background", cell_names)
  labels <- factor(all_levels[lab_idx], levels = all_levels)

  # 8. Package outputs (spatstat ppp + HALO/spatialTIME-compatible data.frame)
  pp <- spatstat.geom::ppp(x = x, y = y, window = win, marks = labels)

  df <- data.frame(x = x, y = y, cell_type = as.character(labels), stringsAsFactors = FALSE)
  for (k in seq_len(K)) {
    df[[cell_names[k]]] <- as.integer(labels == cell_names[k])
  }

  realized_abund <- prop.table(table(labels))

  list(
    ppp = pp,
    df = df,
    probs = probs,
    prob_grids = prob_grids,
    x_grid = grf$x_grid,
    y_grid = grf$y_grid,
    realized_abundances = realized_abund,
    cap_fraction = cap_fraction,
    converged = converged,
    n_points = n_pts,
    seed = seed,
    cor_info = cor_info,
    params = list(
      win = win,
      lambda = lambda,
      lambda_realized = n_pts / spatstat.geom::area.owin(win),
      abundances = abundances,
      univar_strength = univar_strength,
      cluster_scale = cluster_scale,
      shift_mat = shift_mat,
      cell_names = cell_names,
      n_grid = n_grid,
      hotspot_quantile = hotspot_quantile,
      gridded = gridded,
      cores = cores,
      store_grids = store_grids,
      use_cpp = use_cpp,
      label_mode = label_mode,
      n_cells = n_cells,
      label_counts = label_counts,
      min_dist = min_dist,
      extra_shift_mat = extra_shift_mat,
      extra_scale = extra_scale,
      extra_factors = extra_factors,
      extra_info = extra_info,
      seed = seed,
      call = match.call()
    )
  )
}

# ------------------------------------------------------------------------------
# 5. Theoretical M-LGCP L_ij(r) - r Curve (Fast Quadrature)
# ------------------------------------------------------------------------------
theoretical_L_minus_r <- function(r_vals, sigma_i, sigma_j, phi_i, phi_j, rho_ij) {
  r_max <- max(r_vals)
  if (r_max <= 0 || sigma_i == 0 || sigma_j == 0 || abs(rho_ij) < 1e-10) {
    return(rep(0, length(r_vals)))
  }
  u <- seq(0, r_max, length.out = 300)
  du <- u[2] - u[1]
  phi2_sum <- phi_i^2 + phi_j^2
  amp <- (2 * phi_i * phi_j) / phi2_sum
  c_u <- amp * exp(-(u^2) / phi2_sum)
  g_u <- exp(sigma_i * sigma_j * rho_ij * c_u)
  integrand <- 2 * pi * u * g_u
  K_u <- c(0, cumsum(0.5 * (integrand[-length(u)] + integrand[-1]) * du))
  L_minus_r_u <- sqrt(K_u / pi) - u
  stats::approx(u, L_minus_r_u, xout = r_vals)$y
}

.extra_scale_entry <- function(extra_scale, i, j) {
  if (is.matrix(extra_scale)) extra_scale[i, j] else extra_scale
}

.extended_base_cov <- function(u, a, b, phi, R) {
  if (a == b) {
    exp(-(u^2) / (2 * phi[a]^2))
  } else {
    phi2_sum <- phi[a]^2 + phi[b]^2
    amp <- (2 * phi[a] * phi[b]) / phi2_sum
    R[a, b] * amp * exp(-(u^2) / phi2_sum)
  }
}

.extended_extra_cov <- function(u, a, b, extra_shift_mat, extra_scale) {
  if (is.null(extra_shift_mat)) return(0)
  K <- nrow(extra_shift_mat)
  total <- 0
  if (a == b) {
    for (p in seq_len(K - 1)) {
      for (q in (p + 1):K) {
        if (!(p == a || q == a)) next
        rho <- .shift_to_rho(extra_shift_mat[p, q])
        if (abs(rho) < 1e-8) next
        s <- .extra_scale_entry(extra_scale, p, q)
        if (!is.finite(s) || s <= 0) stop("Invalid extra_scale for an active extra interaction.")
        total <- total + abs(rho) * exp(-(u^2) / (2 * s^2))
      }
    }
  } else {
    rho <- .shift_to_rho(extra_shift_mat[a, b])
    if (abs(rho) >= 1e-8) {
      s <- .extra_scale_entry(extra_scale, a, b)
      if (!is.finite(s) || s <= 0) stop("Invalid extra_scale for an active extra interaction.")
      total <- total + rho * exp(-(u^2) / (2 * s^2))
    }
  }
  total
}

# Analytical M-LGCP L(r) - r with optional extra pair-specific scale components.
# The extra components are standardized by the approximate total point variance
# (base variance 1 plus the absolute extra loadings incident on each type).
theoretical_L_minus_r_extended <- function(r_vals, sigma, phi, R,
                                           extra_shift_mat = NULL,
                                           extra_scale = NULL, i, j) {
  if (sigma[i] == 0 || sigma[j] == 0) return(rep(0, length(r_vals)))
  r_max <- max(r_vals)
  if (r_max <= 0) return(rep(0, length(r_vals)))
  v_i <- .extended_base_cov(0, i, i, phi, R) +
    .extended_extra_cov(0, i, i, extra_shift_mat, extra_scale)
  v_j <- .extended_base_cov(0, j, j, phi, R) +
    .extended_extra_cov(0, j, j, extra_shift_mat, extra_scale)
  u <- seq(0, r_max, length.out = 300)
  du <- u[2] - u[1]
  cov_raw <- .extended_base_cov(u, i, j, phi, R) +
    .extended_extra_cov(u, i, j, extra_shift_mat, extra_scale)
  cov_norm <- cov_raw / sqrt(v_i * v_j)
  g_u <- exp(sigma[i] * sigma[j] * cov_norm)
  integrand <- 2 * pi * u * g_u
  K_u <- c(0, cumsum(0.5 * (integrand[-length(u)] + integrand[-1]) * du))
  L_minus_r_u <- sqrt(K_u / pi) - u
  stats::approx(u, L_minus_r_u, xout = r_vals)$y
}

theoretical_pcf_extended <- function(r_vals, sigma, phi, R,
                                     extra_shift_mat = NULL,
                                     extra_scale = NULL, i, j) {
  if (sigma[i] == 0 || sigma[j] == 0) return(rep(1, length(r_vals)))
  v_i <- .extended_base_cov(0, i, i, phi, R) +
    .extended_extra_cov(0, i, i, extra_shift_mat, extra_scale)
  v_j <- .extended_base_cov(0, j, j, phi, R) +
    .extended_extra_cov(0, j, j, extra_shift_mat, extra_scale)
  cov_raw <- .extended_base_cov(r_vals, i, j, phi, R) +
    .extended_extra_cov(r_vals, i, j, extra_shift_mat, extra_scale)
  exp(sigma[i] * sigma[j] * cov_raw / sqrt(v_i * v_j))
}

# Analytical Gaussian-Cox L(r) - r for the base M-LGCP plus user-supplied
# multi-scale covariance factors B_s * exp(-r^2 / (2 * scale_s^2)). The total
# covariance is standardised by v_k = 1 + sum_s B_s,kk, matching the simulator's
# deterministic stationary field normalisation.
theoretical_L_minus_r_factors <- function(r_vals, sigma, phi, R,
                                          extra_factors, i, j) {
  extra_factors <- .normalize_extra_factors(extra_factors, length(sigma))
  if (sigma[i] == 0 || sigma[j] == 0) return(rep(0, length(r_vals)))
  r_max <- max(r_vals)
  if (r_max <= 0) return(rep(0, length(r_vals)))
  v_i <- .extended_base_cov(0, i, i, phi, R) +
    .extra_factor_cov(0, i, i, extra_factors)
  v_j <- .extended_base_cov(0, j, j, phi, R) +
    .extra_factor_cov(0, j, j, extra_factors)
  u <- seq(0, r_max, length.out = 300)
  du <- u[2] - u[1]
  cov_raw <- .extended_base_cov(u, i, j, phi, R) +
    .extra_factor_cov(u, i, j, extra_factors)
  cov_norm <- cov_raw / sqrt(v_i * v_j)
  g_u <- exp(sigma[i] * sigma[j] * cov_norm)
  integrand <- 2 * pi * u * g_u
  K_u <- c(0, cumsum(0.5 * (integrand[-length(u)] + integrand[-1]) * du))
  L_minus_r_u <- sqrt(K_u / pi) - u
  stats::approx(u, L_minus_r_u, xout = r_vals)$y
}

theoretical_pcf_factors <- function(r_vals, sigma, phi, R,
                                    extra_factors, i, j) {
  extra_factors <- .normalize_extra_factors(extra_factors, length(sigma))
  if (sigma[i] == 0 || sigma[j] == 0) return(rep(1, length(r_vals)))
  v_i <- .extended_base_cov(0, i, i, phi, R) +
    .extra_factor_cov(0, i, i, extra_factors)
  v_j <- .extended_base_cov(0, j, j, phi, R) +
    .extra_factor_cov(0, j, j, extra_factors)
  cov_raw <- .extended_base_cov(r_vals, i, j, phi, R) +
    .extra_factor_cov(r_vals, i, j, extra_factors)
  exp(sigma[i] * sigma[j] * cov_raw / sqrt(v_i * v_j))
}

# ------------------------------------------------------------------------------
# 6. Compute All Univariate & Bivariate L(r) - r Curves via spatstat
# ------------------------------------------------------------------------------
compute_all_L <- function(pp, cell_names, r_max = 2.0, n_r = 50, correction = "trans") {
  win <- spatstat.geom::Window(pp)
  safe_rmax <- min(r_max, min(diff(win$xrange), diff(win$yrange)) * 0.25)
  r_seq <- seq(0, safe_rmax, length.out = n_r)
  K_all <- compute_K_all_reference(pp, r_seq, correction = correction)
  L_reference_exact <- sqrt(pmax(K_all, 0) / pi)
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
        L_obj <- tryCatch(
          spatstat.explore::Lest(sub_pp, r = r_seq, correction = correction),
          error = function(e) NULL
        )
        l_vals <- .spatstat_correction_value(L_obj, correction)
        if (!is.null(l_vals)) val <- l_vals - L_obj$r
      } else if (i != j && ni >= 3 && nj >= 3) {
        L_obj <- tryCatch(
          spatstat.explore::Lcross(pp, i = ti, j = tj, r = r_seq, correction = correction),
          error = function(e) NULL
        )
        l_vals <- .spatstat_correction_value(L_obj, correction)
        if (!is.null(l_vals)) val <- l_vals - L_obj$r
      }

      results[[length(results) + 1]] <- data.frame(
        r = r_seq,
        L_minus_r = val,
        L_reference_exact = L_reference_exact,
        type_i = ti,
        type_j = tj,
        pair = pair_label,
        kind = kind,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, results)
}

# ------------------------------------------------------------------------------
# 7. Extract Simulation Parameters Directly from a Real Marked Sample
#    Accepts a spatstat `ppp` (or data.frame with x, y, cell_type)
# ------------------------------------------------------------------------------
extract_sim_params <- function(
    data,
    foreground_types = NULL,
    background_label = "Background",
    win = NULL,
    r_max = NULL,
    n_r = 40,
    sig_threshold = 0.20,
    rho_threshold = 0.12,
    correction = "trans",
    use_cpp = TRUE
) {
  theo_L <- function(r, si, sj, phi_i, phi_j, rho) {
    if (use_cpp && exists("theoretical_L_minus_r_cpp", mode = "function")) {
      theoretical_L_minus_r_cpp(r, si, sj, phi_i, phi_j, rho)
    } else {
      theoretical_L_minus_r(r, si, sj, phi_i, phi_j, rho)
    }
  }
  # Convert data.frame -> spatstat ppp if needed
  if (is.data.frame(data)) {
    stopifnot(all(c("x", "y", "cell_type") %in% names(data)))
    if (is.null(win)) {
      win <- spatstat.geom::owin(range(data$x), range(data$y))
    }
    pp <- spatstat.geom::ppp(
      x = data$x, y = data$y, window = win,
      marks = factor(data$cell_type)
    )
  } else {
    pp <- data
    win <- spatstat.geom::Window(pp)
  }

  all_marks <- levels(spatstat.geom::marks(pp))
  if (is.null(foreground_types)) {
    foreground_types <- setdiff(all_marks, background_label)
  }
  K <- length(foreground_types)
  stopifnot(K >= 1)

  # 1. Estimate intensity & marginal abundances
  area_w <- spatstat.geom::area.owin(win)
  lambda_hat <- spatstat.geom::npoints(pp) / area_w
  abund_hat <- vapply(foreground_types, function(ct) {
    mean(spatstat.geom::marks(pp) == ct)
  }, numeric(1))

  if (is.null(r_max)) {
    r_max <- min(diff(win$xrange), diff(win$yrange)) * 0.20
  }

  # 2. Compute empirical L(r) - r curves
  L_df <- compute_all_L(pp, foreground_types, r_max = r_max, n_r = n_r, correction = correction)

  # 3. Minimum-contrast fit for univariate (sigma_k, phi_k)
  sigma_hat <- numeric(K)
  phi_hat <- rep(NA_real_, K)
  W_min <- min(diff(win$xrange), diff(win$yrange))

  for (i in seq_len(K)) {
    ti <- foreground_types[i]
    sub <- L_df[L_df$type_i == ti & L_df$type_j == ti & is.finite(L_df$L_minus_r), ]
    if (nrow(sub) < 5 || max(sub$L_minus_r) < 0.03) {
      sigma_hat[i] <- 0
    } else {
      obj_fn <- function(par) {
        pred <- theo_L(sub$r, par[1], par[1], par[2], par[2], 1.0)
        sum((sub$L_minus_r - pred)^2)
      }
      fit <- stats::optim(
        par = c(1.0, W_min * 0.06),
        fn = obj_fn,
        method = "L-BFGS-B",
        lower = c(0.0, W_min * 0.01),
        upper = c(3.0, W_min * 0.25)
      )
      if (fit$par[1] >= sig_threshold) {
        sigma_hat[i] <- round(fit$par[1], 3)
        phi_hat[i] <- round(fit$par[2], 3)
      } else {
        sigma_hat[i] <- 0
      }
    }
  }

  valid_phis <- phi_hat[is.finite(phi_hat)]
  default_phi <- if (length(valid_phis) > 0) stats::median(valid_phis) else round(W_min * 0.065, 3)
  phi_hat[!is.finite(phi_hat)] <- default_phi

  # 4. Minimum-contrast fit for pairwise shift_mat[i, j]
  shift_hat <- matrix(-1, K, K, dimnames = list(foreground_types, foreground_types))
  diag(shift_hat) <- 0

  if (K >= 2) {
    for (i in seq_len(K - 1)) {
      for (j in (i + 1):K) {
        ti <- foreground_types[i]
        tj <- foreground_types[j]
        sub <- L_df[L_df$type_i == ti & L_df$type_j == tj & is.finite(L_df$L_minus_r), ]
        if (nrow(sub) < 5) next

        si <- sigma_hat[i]
        sj <- sigma_hat[j]

        if (si > 0 && sj > 0) {
          obj_biv <- function(rho) {
            pred <- theo_L(sub$r, si, sj, phi_hat[i], phi_hat[j], rho)
            sum((sub$L_minus_r - pred)^2)
          }
          fit_b <- stats::optimize(obj_biv, interval = c(-1, 1))
          rho_est <- fit_b$minimum
          if (abs(rho_est) >= rho_threshold) {
            s_est <- round(0.5 * (1 - rho_est), 3)
            shift_hat[i, j] <- shift_hat[j, i] <- s_est
          }
        } else if (xor(si > 0, sj > 0)) {
          # One clustered, one non-clustered: detect hotspot-exclusion segregation
          min_L <- min(sub$L_minus_r)
          if (min_L < -0.035) {
            s_clus <- max(si, sj)
            strength <- min(max(-min_L / (0.11 * s_clus), 0), 1)
            s_est <- round(0.5 + 0.5 * strength, 3)
            shift_hat[i, j] <- shift_hat[j, i] <- s_est
          }
        }
      }
    }
  }

  list(
    win = win,
    lambda = signif(lambda_hat, 4),
    abundances = round(abund_hat, 4),
    univar_strength = sigma_hat,
    cluster_scale = phi_hat,
    shift_mat = shift_hat,
    cell_names = foreground_types,
    empirical_L = L_df
  )
}

# ------------------------------------------------------------------------------
# 8. Built-in Preset Scenarios (All 5 User Scenarios + 5-Cell-Type TME Showcase)
# ------------------------------------------------------------------------------
get_preset_scenarios <- function() {
  list(
    "Scenario 1: All CSR (No Univ, No Biv)" = list(
      K = 3, lambda = 50,
      abundances = c(0.10, 0.05, 0.01),
      univar_strength = c(0.0, 0.0, 0.0),
      cluster_scale = c(0.65, 0.65, 0.65),
      shift_mat = matrix(c(
         0, -1, -1,
        -1,  0, -1,
        -1, -1,  0
      ), 3, 3, byrow = TRUE)
    ),
    "Scenario 2: T1 Univ Only; T2 & T3 Random" = list(
      K = 3, lambda = 50,
      abundances = c(0.10, 0.05, 0.01),
      univar_strength = c(1.2, 0.0, 0.0),
      cluster_scale = c(0.65, 0.65, 0.65),
      shift_mat = matrix(c(
         0, -1, -1,
        -1,  0, -1,
        -1, -1,  0
      ), 3, 3, byrow = TRUE)
    ),
    "Scenario 3: T1 Univ; T2 No Univ & Segregated from T1; T3 Random" = list(
      K = 3, lambda = 50,
      abundances = c(0.10, 0.05, 0.01),
      univar_strength = c(1.2, 0.0, 0.0),
      cluster_scale = c(0.65, 0.65, 0.65),
      shift_mat = matrix(c(
         0,  1.0, -1,
       1.0,    0, -1,
        -1,   -1,  0
      ), 3, 3, byrow = TRUE)
    ),
    "Scenario 4: T1 & T2 Univ+Biv; T3 Mod Segregated (No Univ)" = list(
      K = 3, lambda = 50,
      abundances = c(0.10, 0.05, 0.01),
      univar_strength = c(1.2, 1.2, 0.0),
      cluster_scale = c(0.65, 0.65, 0.65),
      shift_mat = matrix(c(
         0.0, 0.10, 0.80,
        0.10,  0.0, 0.80,
        0.80, 0.80,  0.0
      ), 3, 3, byrow = TRUE)
    ),
    "Scenario 5: T1,T2,T3 Univ; T2&T3 Mod Biv; Both Seg from T1" = list(
      K = 3, lambda = 50,
      abundances = c(0.10, 0.05, 0.01),
      univar_strength = c(1.2, 1.2, 1.2),
      cluster_scale = c(0.65, 0.65, 0.65),
      shift_mat = matrix(c(
         0.0, 0.90, 0.90,
        0.90,  0.0, 0.25,
        0.90, 0.25,  0.0
      ), 3, 3, byrow = TRUE)
    ),
    "Bonus (5 Types): Tumor + Immune Niches + Random Stromal" = list(
      K = 5, lambda = 60,
      abundances = c(0.15, 0.08, 0.05, 0.03, 0.02),
      univar_strength = c(1.3, 1.2, 1.1, 0.0, 0.0),
      cluster_scale = c(0.75, 0.65, 0.65, 0.65, 0.65),
      shift_mat = matrix(c(
         0.0, 0.90, 0.85, 0.95, -1.0,
        0.90,  0.0, 0.15,  -1.0, -1.0,
        0.85, 0.15,  0.0,  -1.0, -1.0,
        0.95, -1.0, -1.0,   0.0, -1.0,
        -1.0, -1.0, -1.0,  -1.0,  0.0
      ), 5, 5, byrow = TRUE)
    )
  )
}
