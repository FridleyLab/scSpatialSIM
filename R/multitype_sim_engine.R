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

# ------------------------------------------------------------------------------
# 4. Main Multi-Type Point Pattern Simulator
# ------------------------------------------------------------------------------
simulate_multitype_cells <- function(
    win = spatstat.geom::owin(c(0, 10), c(0, 10)),
    lambda = 50,                            # total cell intensity per unit area
    abundances = c(0.10, 0.05, 0.01),       # target marginal proportions (sum < 1)
    univar_strength = c(1.2, 0.0, 0.0),     # sigma_k >= 0 (0 = no univ clustering)
    cluster_scale = 0.65,                   # scalar or length-K vector phi_k
    shift_mat = NULL,                       # K x K symmetric: [0,1] or -1 (indep)
    cell_names = NULL,                      # optional character names
    base_pts = NULL,                        # optional real coordinates data.frame(x, y)
    gridded = FALSE,                        # optional gridded layout (e.g., Visium)
    n_grid = 128,                           # latent GRF resolution
    hotspot_quantile = 0.80,                # core area quantile for non-univ segregation
    seed = NULL,
    cores = 1,                              # reserved for the C++/OpenMP port
    store_grids = TRUE,                     # keep probability grids for plotting
    use_cpp = TRUE                          # use compiled hot loops when available
) {
  if (!is.null(seed)) set.seed(seed)

  if (!spatstat.geom::is.owin(win)) stop("`win` must be a spatstat owin object.")
  if (!is.null(lambda) && (!is.numeric(lambda) || length(lambda) != 1 || !is.finite(lambda) || lambda <= 0)) {
    stop("`lambda` must be a single positive number.")
  }

  K <- length(abundances)
  if (K < 1) stop("`abundances` must contain at least one cell type.")
  if (any(!is.finite(abundances)) || any(abundances <= 0) || sum(abundances) >= 1) {
    stop("Each abundance must be > 0 and sum(abundances) must be < 1 (for background).")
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
  if (min(cluster_scale) < 2 * grid_res) {
    warning("`n_grid` may be too coarse for the smallest `cluster_scale`; increase `n_grid`.")
  }

  # 1. Convert shift matrix -> valid PSD correlation matrix
  cor_info <- shift_to_cor(shift_mat)
  R <- cor_info$R

  # 2. Generate (or reuse) base cell locations
  if (!is.null(base_pts)) {
    x <- base_pts$x
    y <- base_pts$y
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
  n_pts <- length(x)

  # 3. Sample correlated stationary GRFs and evaluate at cell locations & grid
  grf <- sample_correlated_grf(win = win, phi_vec = cluster_scale, R = R, n_grid = n_grid)
  Z <- matrix(0, nrow = n_pts, ncol = K)
  Z_grid <- vector("list", K)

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

  # 4. Build spatial intensity multipliers m_k(x) >= 0 (on points AND on heatmap grid)
  m_pts <- matrix(1, nrow = n_pts, ncol = K)
  m_grid <- lapply(seq_len(K), function(k) matrix(1, n_grid, n_grid))

  for (k in seq_len(K)) {
    if (univar_strength[k] > 0) {
      m_pts[, k] <- exp(univar_strength[k] * pmin(pmax(Z[, k], -4), 4))
      m_grid[[k]] <- exp(univar_strength[k] * pmin(pmax(Z_grid[[k]], -4), 4))
    }
  }

  # 5. Hotspot-focused exclusion/attraction for non-clustered types (sigma_k == 0)
  #    Allows strong segregation from clustered types WITHOUT inducing univariate clustering!
  clustered_idx <- which(univar_strength > 0)
  if (length(clustered_idx) > 0) {
    hot_pts <- list()
    hot_grid <- list()
    for (j in clustered_idx) {
      qj <- as.numeric(stats::quantile(Z[, j], probs = hotspot_quantile))
      hot_pts[[as.character(j)]] <- 1 / (1 + exp(-(Z[, j] - qj) / 0.30))
      hot_grid[[as.character(j)]] <- 1 / (1 + exp(-(Z_grid[[j]] - qj) / 0.30))
    }

    for (k in seq_len(K)) {
      if (univar_strength[k] == 0) {
        excl_p <- rep(0, n_pts)
        excl_g <- matrix(0, n_grid, n_grid)
        has_excl <- FALSE

        for (j in clustered_idx) {
          rho_kj <- R[k, j]
          if (rho_kj < -1e-6) {
            # Union of exclusions avoids over-widening holes when j1 & j2 colocalize
            strength <- (-rho_kj) * 0.95
            excl_p <- 1 - (1 - excl_p) * (1 - strength * hot_pts[[as.character(j)]])
            excl_g <- 1 - (1 - excl_g) * (1 - strength * hot_grid[[as.character(j)]])
            has_excl <- TRUE
          } else if (rho_kj > 1e-6) {
            # Colocalizing a non-clustered type with a clustered type inherits clustering
            m_pts[, k] <- m_pts[, k] * exp(rho_kj * univar_strength[j] * pmin(pmax(Z[, j], -4), 4))
            m_grid[[k]] <- m_grid[[k]] * exp(rho_kj * univar_strength[j] * pmin(pmax(Z_grid[[j]], -4), 4))
          }
        }
        if (has_excl) {
          m_pts[, k] <- m_pts[, k] * (1 - excl_p)
          m_grid[[k]] <- m_grid[[k]] * (1 - excl_g)
        }
      }
    }
  }

  # 6. Exact marginal abundance calibration (background absorbs variation; no softmax repulsion!)
  if (use_cpp) {
    cal <- calibrate_probs_cpp(m_pts, abundances)
    probs <- cal$probs
    c_scale <- cal$c_scale
    cap_fraction <- cal$cap_fraction
    converged <- cal$converged
  } else {
    c_scale <- abundances / colMeans(m_pts)
    converged <- FALSE
    for (iter in seq_len(120)) {
      raw_p <- sweep(m_pts, 2, c_scale, "*")
      tot_p <- rowSums(raw_p)
      cap_factor <- ifelse(tot_p > 1, 1 / tot_p, 1)
      probs <- raw_p * cap_factor
      mean_p <- colMeans(probs)
      if (max(abs(mean_p - abundances)) < 1e-7) {
        converged <- TRUE
        break
      }
      c_scale <- c_scale * (abundances / pmax(mean_p, 1e-12))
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

# ------------------------------------------------------------------------------
# 6. Compute All Univariate & Bivariate L(r) - r Curves via spatstat
# ------------------------------------------------------------------------------
compute_all_L <- function(pp, cell_names, r_max = 2.0, n_r = 50, correction = "trans") {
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
        L_obj <- tryCatch(
          spatstat.explore::Lest(sub_pp, r = r_seq, correction = correction),
          error = function(e) NULL
        )
        if (!is.null(L_obj)) val <- L_obj[[correction]] - L_obj$r
      } else if (i != j && ni >= 3 && nj >= 3) {
        L_obj <- tryCatch(
          spatstat.explore::Lcross(pp, i = ti, j = tj, r = r_seq, correction = correction),
          error = function(e) NULL
        )
        if (!is.null(L_obj)) val <- L_obj[[correction]] - L_obj$r
      }

      results[[length(results) + 1]] <- data.frame(
        r = r_seq,
        L_minus_r = val,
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
