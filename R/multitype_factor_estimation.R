# Internal helpers for fitting user-specified multi-scale covariance factors.

.theoretical_clustering_factors <- function(stat, r, sigma, phi, R,
                                            extra_factors, i, j) {
  Lr <- theoretical_L_minus_r_factors(r, sigma, phi, R, extra_factors, i, j)
  if (stat == "L") return(Lr)
  if (stat == "K") return(pi * (Lr + r)^2 - pi * r^2)
  if (stat == "pcf") {
    return(theoretical_pcf_factors(r, sigma, phi, R, extra_factors, i, j) - 1)
  }
  stop("Unsupported statistic for extra-factor estimation.")
}

.validate_extra_scales <- function(extra_scales) {
  if (is.null(extra_scales)) return(NULL)
  if (!is.numeric(extra_scales) || length(extra_scales) < 1L ||
      any(!is.finite(extra_scales)) || any(extra_scales <= 0)) {
    stop("`extra_scales` must be a non-empty numeric vector of positive finite scales.")
  }
  if (anyDuplicated(extra_scales)) {
    stop("`extra_scales` must not contain duplicate scales.")
  }
  as.numeric(extra_scales)
}

.validate_loading_bounds <- function(extra_loading_bounds) {
  if (!is.numeric(extra_loading_bounds) || length(extra_loading_bounds) != 2L ||
      any(!is.finite(extra_loading_bounds)) ||
      extra_loading_bounds[1] >= extra_loading_bounds[2]) {
    stop("`extra_loading_bounds` must be a finite numeric vector c(lower, upper) with lower < upper.")
  }
  as.numeric(extra_loading_bounds)
}

.fit_extra_factor_loadings <- function(pp, foreground_types, r_max, n_r, stat,
                                       correction, sigma_start, phi_start, R,
                                       extra_scales, loading_bounds) {
  K <- length(foreground_types)
  S <- length(extra_scales)
  win <- spatstat.geom::Window(pp)
  W_min <- min(diff(win$xrange), diff(win$yrange))

  obs <- CalculateSpatialStats(
    pp, stats = stat, cell_names = foreground_types,
    r_max = r_max, n_r = n_r,
    correction_L = correction, correction_K = correction,
    correction_pcf = correction
  )

  curves <- list()
  for (i in seq_len(K)) {
    for (j in i:K) {
      ti <- foreground_types[i]
      tj <- foreground_types[j]
      # Exclusive-label hotspot pairs (one clustered, one flat type) have no
      # analytic Gaussian-Cox target; do not fit loadings against a flat proxy.
      if (i != j && xor(sigma_start[i] > 0, sigma_start[j] > 0) &&
          is.finite(R[i, j]) && abs(R[i, j]) > 1e-6) next
      d <- obs[obs$type_i == ti & obs$type_j == tj, , drop = FALSE]
      if (nrow(d) == 0L) next
      y <- d$clustering
      r <- d$r
      ok <- is.finite(y) & is.finite(r)
      if (!any(ok)) next
      rms <- sqrt(mean(y[ok]^2))
      if (!is.finite(rms) || rms < 1e-8) next
      curves[[length(curves) + 1L]] <- list(
        i = i, j = j, r = r[ok], y = y[ok], w = 1 / rms
      )
    }
  }
  if (length(curves) == 0L) {
    stop("No finite empirical curves are available to fit extra_factors.")
  }

  as_factors <- function(loading_mat) {
    lapply(seq_len(S), function(s) {
      list(scale = extra_scales[s], loading = as.numeric(loading_mat[, s]))
    })
  }

  objective <- function(par) {
    sigma <- par[seq_len(K)]
    phi <- par[K + seq_len(K)]
    loadings <- matrix(par[2L * K + seq_len(S * K)], nrow = K, ncol = S)
    factors <- as_factors(loadings)
    total <- 0
    n <- 0L
    for (cv in curves) {
      pred <- .theoretical_clustering_factors(
        stat, cv$r, sigma, phi, R, factors, cv$i, cv$j
      )
      resid <- (cv$y - pred) * cv$w
      if (any(!is.finite(resid))) return(1e12)
      total <- total + sum(resid^2)
      n <- n + length(resid)
    }
    if (!is.finite(total) || n == 0L) return(1e12)
    total / n
  }

  phi_lo <- W_min * 0.01
  phi_hi <- W_min * 0.25
  active <- sigma_start > 0
  active_mat <- matrix(rep(active, S), nrow = K, ncol = S)
  active_vec <- as.vector(active_mat)
  load_lower <- ifelse(active_vec, loading_bounds[1], 0)
  load_upper <- ifelse(active_vec, loading_bounds[2], 0)
  lower <- c(rep(0, K), rep(phi_lo, K), load_lower)
  upper <- c(rep(4, K), rep(phi_hi, K), load_upper)

  base_par <- c(
    pmin(pmax(sigma_start, 0), 4),
    pmin(pmax(phi_start, phi_lo), phi_hi)
  )
  starts <- list(
    matrix(0.3, nrow = K, ncol = S),
    matrix(rep(ifelse(seq_len(K) %% 2L == 1L, 0.35, -0.35), times = S),
           nrow = K, ncol = S),
    matrix(0.35 * sin(outer(seq_len(K), seq_len(S)) + 0.7),
           nrow = K, ncol = S)
  )

  best <- NULL
  for (st in starts) {
    st <- st * active_mat
    fit <- tryCatch(
      stats::optim(
        par = c(base_par, as.vector(st)),
        fn = objective,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = list(maxit = 300)
      ),
      error = function(e) NULL
    )
    if (!is.null(fit) && is.finite(fit$value) &&
        (is.null(best) || fit$value < best$value)) {
      best <- fit
    }
  }
  if (is.null(best)) stop("Failed to fit extra_factors.")

  sigma_new <- best$par[seq_len(K)]
  phi_new <- best$par[K + seq_len(K)]
  loading_mat <- matrix(best$par[2L * K + seq_len(S * K)], nrow = K, ncol = S)

  list(
    univar_strength = sigma_new,
    cluster_scale = phi_new,
    loadings = loading_mat,
    extra_factors = as_factors(loading_mat),
    objective = best$value,
    convergence = best$convergence
  )
}
