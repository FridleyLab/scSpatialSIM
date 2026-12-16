# ==============================================================================
# multitype_integration.R
# S4 integration of the Gemini Neon multitype engine into SpatSimObj.
# ==============================================================================

multitype_palette <- function(cell_names) {
  types <- setdiff(cell_names, "Background")
  cols <- c("Background" = "grey70", grDevices::hcl.colors(length(types), "Dark 3"))
  stats::setNames(cols, c("Background", types))
}

#' Generate cell-type assignments for a spatial point pattern
#'
#' Simulates cell-type labels for one or more cell types on the base point
#' pattern of a \code{SpatSimObj} using a multivariate log-Gaussian Cox process
#' (M-LGCP) with optional hotspot-focused exclusion/attraction. A single cell
#' type is the \code{K = 1} case of the same engine. This replaces the previous
#' Gaussian-kernel/Dirichlet cell-type model.
#'
#' @param sim_object A \code{SpatSimObj} created with
#'   \code{\link{CreateSimulationObject}}.
#' @param lambda Total cell intensity (points per unit area). Defaults to the
#'   stored multitype parameter, or 25 if that is not finite.
#' @param abundances Length-K vector of target foreground proportions. Each must
#'   be positive and the sum must be less than 1; the remainder becomes
#'   Background.
#' @param univar_strength Length-K (or scalar) non-negative univariate clustering
#'   strengths \code{sigma}. This is a dimensionless contrast parameter, not a
#'   probability: \code{sigma = 0} means no univariate clustering, and larger
#'   values make cells concentrate more strongly in hot regions (intensity
#'   multiplier \code{exp(sigma * Z)}).
#' @param cluster_scale Length-K (or scalar) positive cluster scales \code{phi}
#'   in the units of the simulation window. This controls the spatial
#'   correlation length (roughly the width of hot/cold patches); larger values
#'   give broader, smoother patches. It is isotropic and is the closest analogue
#'   to the standard deviation of the old Gaussian kernels.
#' @param shift_mat K x K symmetric matrix with entries in \code{[-1, 1]}.
#'   Entries below 0 (including -1) encode independence (correlation 0). Entries
#'   between 0 and 1 map to correlation \code{1 - 2 * shift}: 0 is strongest
#'   colocalization, 0.5 is independence, and 1 is strongest segregation. See
#'   Details.
#' @param cell_names Character vector of K unique cell-type names. Cannot include
#'   \code{"Background"}.
#' @param n_grid Integer latent-field grid resolution.
#' @param hotspot_quantile Quantile in (0, 1) defining hotspots of clustered
#'   types for hotspot-focused segregation. Used only in exclusive-label mode;
#'   ignored when \code{label_mode = "independent"}.
#' @param seed Optional integer seed.
#' @param overwrite Logical; replace existing multitype assignments if present.
#' @param base_pts Optional data.frame or list of data.frames with columns
#'   \code{x} and \code{y} to use as base points instead of the generated
#'   patterns.
#' @param cores Integer number of cores (reserved; currently single-threaded).
#' @param store_grids Logical; store probability grids for plotting.
#' @param use_cpp Logical; use compiled hot loops when available.
#' @param label_mode Either \code{"exclusive"} (default; mutually exclusive
#'   labels with a Background class) or \code{"independent"} (a non-exclusive
#'   marked superposition of the correlated Cox fields without Background
#'   competition or label saturation). Independent mode is not statistically
#'   independent across types when \code{shift_mat} or \code{extra_shift_mat}
#'   correlates fields and both types have \code{sigma > 0}; a type with
#'   \code{sigma = 0} has flat intensity and is homogeneous. Independent mode
#'   generates its own point locations, so it requires a fresh object without
#'   Patterns/Spatial Files and does not accept \code{n_cells}, \code{counts}, or
#'   \code{base_pts}. If \code{label_mode} is omitted and the supplied
#'   abundances sum to 1 (a fully classified sample with no Background), the
#'   function uses \code{"independent"} with a message; otherwise it uses
#'   \code{"exclusive"}.
#' @param n_cells Optional exact total number of base cells per simulation. Only
#'   used when no base points already exist (no Patterns/Spatial Files/base_pts).
#'   This is an alternative to the Poisson total governed by \code{lambda}; the
#'   window can be any \code{owin}, including a circular TMA-core window.
#' @param counts Optional exact foreground counts: a length-K vector (same
#'   targets for every simulation) or a Sims x K matrix, one row per simulation.
#'   Remaining cells become Background. Requires exclusive mode. When no base
#'   points exist and \code{n_cells} is omitted, the total cells equal the row
#'   sums (no Background); pass \code{n_cells} to leave a Background remainder.
#' @param min_dist Optional non-negative hard-core inhibition distance. Base
#'   points are thinned in random order so that no two accepted cells are closer
#'   than \code{min_dist}. In exclusive mode thinning occurs before labels; in
#'   independent mode it occurs after labels, so oversampled candidate points do
#'   not starve the realized counts. This reduces realized cell count relative to
#'   \code{lambda}/\code{n_cells}; count the actual cells in the result. The
#'   Gaussian-Cox analytic L/K curves do not include hard-core inhibition.
#' @param extra_shift_mat Optional K x K symmetric matrix for an additional
#'   short/spatial-scale interaction component, using the same convention as
#'   \code{shift_mat} (negative/-1 = independent, 0 = strongest attraction,
#'   0.5 = independence, 1 = strongest segregation). This is an experimental
#'   multi-scale bivariate extension:
#'   a negative short-range component combined with a positive large-scale
#'   component allows cross-type L(r) curves that change sign with radius.
#' @param extra_scale Positive scalar or K x K matrix giving the spatial scale
#'   for the components in \code{extra_shift_mat}; required when that matrix is
#'   supplied.
#' @param extra_factors Optional list of user-specified multi-scale covariance
#'   components. Each component is a list with a positive \code{scale} (in the
#'   units of the simulation window) and either a length-K \code{loading} vector
#'   (rank-one component) or a K x K symmetric positive-semidefinite
#'   \code{covariance} matrix. Component covariance matrices at the same scale
#'   are summed. The total latent covariance is the base M-LGCP covariance plus
#'   \eqn{B_s \exp(-r^2/(2 scale_s^2))}, so opposite-signed loadings can produce
#'   negative short-range and positive long-range associations. Fields are
#'   standardised deterministically by the total variance; no per-realisation
#'   recentring or rescaling is used. Cannot be combined with
#'   \code{extra_shift_mat} or \code{extra_scale}. The scales are Gaussian
#'   correlation lengths, not hard interaction radii; small scales require a
#'   sufficiently large \code{n_grid}.
#'
#' @return The updated \code{SpatSimObj} with multitype columns added to each
#'   element of the \code{Spatial Files} slot and diagnostics in the
#'   \code{CellTypes} slot.
#'
#' @details The engine builds K correlated stationary Gaussian random fields and
#'   turns them into type-specific intensity multipliers. For a type with
#'   \code{sigma > 0}, the multiplier is \code{exp(sigma * Z)}. When a
#'   non-clustered type has a negative correlation with a clustered type, the
#'   clustered type's hotspots are excluded from that type using the
#'   \code{hotspot_quantile} threshold. Labels are assigned exclusively, with an
#'   explicit Background class, and the calibration step matches the requested
#'   marginal abundances. Because this hotspot-exclusion/attraction rule is not
#'   part of the analytic Gaussian-Cox model, theoretical L/K/pcf curves for a
#'   pair with one \code{sigma = 0} type and nonzero cross-correlation return
#'   \code{NA} in exclusive mode. In independent mode the rule is bypassed, so
#'   those theoretical curves are available (flat for the zero-sigma type).
#'
#'   In plain language, \code{phi} controls how wide the hot and cold regions
#'   are, while \code{sigma} controls how strongly cells sort into the hot parts
#'   of that terrain. With the target abundance held fixed, increasing
#'   \code{phi} spreads the clustered cells over larger, more diffuse patches;
#'   increasing \code{sigma} squeezes the same cells into denser cores with
#'   emptier surroundings. If \code{sigma = 0}, \code{phi} has no visible effect
#'   on that type's placement. Absolute hotspot probabilities also depend on the
#'   target abundance; \code{sigma} sets the relative hot-versus-cold contrast,
#'   not a probability ceiling. The engine has no direct equivalent of the old
#'   fixed number of kernel centers \code{k}, and \code{phi} is isotropic rather
#'   than separate x/y standard deviations.
#'
#'   Each simulated pattern gains column \code{cell_type}, one
#'   \code{Cell k Probability} and \code{Cell k Assignment} pair, and one binary
#'   column per cell type named by \code{cell_names}. Existing tissue and hole
#'   columns are preserved.
#'
#'   A single cell type (\code{K = 1}) uses the same engine; there is no
#'   separate kernel path for univariate simulations. The total point process is
#'   controlled either by \code{lambda} (intensity) or \code{n_cells} (exact
#'   total), so a user can supply e.g. a circular window of width 1 and either a
#'   target count or an intensity. Counts can also be supplied per type
#'   (\code{counts}); the exact-count allocator uses sequential weighted
#'   sampling without replacement, so counts are guaranteed but the spatial
#'   pattern is slightly different from the probability-based exclusive draw.
#'   \code{\link{DrawCellTypeCounts}} can draw bounded count targets for rare
#'   types, and \code{\link{GenerateCellTypeCores}} can crop a larger field
#'   into multiple core samples.
#'
#'   In independent mode the intensity multiplier for type \code{k} is
#'   \code{exp(sigma_k * Z_k)}; hotspot-exclusion rules are not applied. Thus a
#'   type with \code{sigma = 0} is homogeneous and cross-type association arises
#'   only when correlated fields act through positive \code{sigma} values. This
#'   matches the package's analytic Gaussian-Cox L curves. Hard-core thinning is
#'   applied to the labeled cells, after the marked superposition is drawn.
#'
#'   \code{extra_factors} is the package's multi-scale covariance interface. It
#'   accepts any number of user-specified scales, but each scale adds a K x K
#'   covariance matrix (or a rank-one loading vector); more scales and full
#'   matrices are more difficult to identify from a single core, so they are
#'   intended for simulation or for carefully constrained fitting, not automatic
#'   estimation. The legacy \code{extra_shift_mat}/\code{extra_scale} prototype
#'   is retained for compatibility and is mutually exclusive with
#'   \code{extra_factors}.
#'
#' @export
#'
#' @examples
#' sim <- CreateSimulationObject(sims = 2, cell_types = 2)
#' sim <- GenerateSpatialPattern(sim, lambda = 30)
#' sim <- GenerateCellTypes(sim, abundances = c(0.15, 0.05),
#'   univar_strength = c(1.0, 0.0), cluster_scale = c(0.8, 0.8),
#'   cell_names = c("Tumor", "Immune"),
#'   shift_mat = matrix(c(0, 0.8, 0.8, 0), 2, 2))
#' summary(sim)
GenerateCellTypes <- function(sim_object, lambda = NULL, abundances = NULL,
                                     univar_strength = NULL, cluster_scale = NULL,
                                     shift_mat = NULL, cell_names = NULL,
                                     n_grid = NULL, hotspot_quantile = NULL,
                                     seed = NULL, overwrite = FALSE,
                                     base_pts = NULL, cores = 1,
                                     store_grids = TRUE, use_cpp = TRUE,
                                     label_mode = c("exclusive", "independent"),
                                     n_cells = NULL, counts = NULL,
                                     min_dist = NULL,
                                     extra_shift_mat = NULL, extra_scale = NULL,
                                     extra_factors = NULL) {
  if (!methods::is(sim_object, "SpatSimObj")) {
    stop("`sim_object` must be of class 'SpatSimObj'.")
  }
  label_mode_missing <- missing(label_mode)
  label_mode <- match.arg(label_mode)
  p <- sim_object@CellTypes@Parameters
  counts_mat <- NULL
  if (!is.null(counts)) {
    if (label_mode == "independent") {
      stop("`counts` is not supported with `label_mode = 'independent'`.")
    }
    if (!is.null(abundances)) {
      stop("Provide either `abundances` or `counts`, not both.")
    }
    if (is.matrix(counts)) {
      counts_mat <- counts
    } else if (is.numeric(counts) && is.null(dim(counts))) {
      counts_mat <- matrix(counts, nrow = sim_object@Sims, ncol = length(counts), byrow = TRUE)
    } else {
      stop("`counts` must be a numeric length-K vector or a Sims x K matrix.")
    }
    if (nrow(counts_mat) != sim_object@Sims || ncol(counts_mat) < 1) {
      stop("`counts` must have one row per simulation and at least one column.")
    }
    if (any(!is.finite(counts_mat)) || any(counts_mat < 0) || any(counts_mat != round(counts_mat))) {
      stop("`counts` must contain non-negative integers.")
    }
    counts_mat <- matrix(as.integer(round(counts_mat)), nrow = nrow(counts_mat), ncol = ncol(counts_mat))
    K <- ncol(counts_mat)
    if (is.null(n_cells) && !is.null(attr(counts, "total_cells"))) {
      n_cells <- attr(counts, "total_cells")
    }
  } else {
    if (is.null(abundances) && length(p$abundances) > 0L) abundances <- p$abundances
    if (is.null(abundances)) stop("`abundances` is required unless `counts` is supplied.")
    K <- length(abundances)
  }
  if (label_mode_missing && is.null(counts_mat) && is.numeric(abundances) &&
      sum(abundances) >= 1 - 1e-8) {
    label_mode <- "independent"
    message("`abundances` sum to 1; using `label_mode = 'independent'` because exclusive mode requires a Background class.")
  }
  if (is.null(lambda)) {
    p_lambda <- p$lambda
    lambda <- if (is.numeric(p_lambda) && length(p_lambda) == 1L &&
                   is.finite(p_lambda)) p_lambda else 25
  }
  if (is.null(univar_strength)) {
    univar_strength <- if (length(p$univar_strength) == K) p$univar_strength else rep(0, K)
  }
  if (is.null(cluster_scale)) {
    cluster_scale <- if (length(p$cluster_scale) == K) p$cluster_scale else rep(1, K)
  }
  if (is.null(shift_mat)) {
    shift_mat <- if (is.matrix(p$shift_mat) && nrow(p$shift_mat) == K) {
      p$shift_mat
    } else {
      m <- matrix(-1, K, K); diag(m) <- 0; m
    }
  }
  if (is.null(cell_names)) {
    cell_names <- if (length(p$cell_names) == K) p$cell_names else paste0("Type_", seq_len(K))
  }
  if (is.null(n_grid)) {
    p_n_grid <- p$n_grid
    n_grid <- if (is.numeric(p_n_grid) && length(p_n_grid) == 1L &&
                   is.finite(p_n_grid)) p_n_grid else 128
  }
  if (is.null(hotspot_quantile)) {
    p_hotspot <- p$hotspot_quantile
    hotspot_quantile <- if (is.numeric(p_hotspot) && length(p_hotspot) == 1L &&
                            is.finite(p_hotspot)) p_hotspot else 0.8
  }

  extra_factors <- .normalize_extra_factors(extra_factors, K)
  if (length(extra_factors) > 0 && !is.null(extra_shift_mat)) {
    stop("Use either `extra_factors` or the legacy `extra_shift_mat`/`extra_scale`, not both.")
  }
  if (length(extra_factors) > 0 && !is.null(extra_scale)) {
    stop("`extra_scale` only applies to the legacy `extra_shift_mat` interface; specify `scale` inside each `extra_factors` component.")
  }

  if (!is.null(seed)) set.seed(seed)

  # Resolve base point coordinates / generation strategy.
  n_cells_vec <- NULL
  if (!is.null(n_cells)) {
    if (label_mode == "independent") {
      stop("`n_cells` is not supported with `label_mode = 'independent'`.")
    }
    if (!is.numeric(n_cells) || any(!is.finite(n_cells)) || any(n_cells < 1) ||
        !(length(n_cells) %in% c(1, sim_object@Sims))) {
      stop("`n_cells` must be a positive number or a vector with one value per simulation.")
    }
    n_cells_vec <- as.integer(round(rep(n_cells, length.out = sim_object@Sims)))
  }
  existing_base <- !is.null(base_pts) || length(sim_object@`Spatial Files`) > 0 ||
    length(sim_object@Patterns) > 0
  use_engine_points <- FALSE
  if (label_mode == "independent") {
    if (existing_base) {
      stop("`label_mode = 'independent'` generates its own point locations; use a fresh SpatSimObj without Patterns/Spatial Files.")
    }
    use_engine_points <- TRUE
    coords_list <- NULL
  } else if (!is.null(base_pts)) {
    coords_list <- if (is.data.frame(base_pts)) {
      rep(list(data.frame(x = base_pts$x, y = base_pts$y)), sim_object@Sims)
    } else if (is.list(base_pts)) {
      if (length(base_pts) != sim_object@Sims) {
        stop("`base_pts` list must have length equal to `sim_object@Sims`.")
      }
      base_pts
    } else {
      stop("`base_pts` must be a data.frame or a list of data.frames.")
    }
    if (length(sim_object@`Spatial Files`) > 0) {
      for (i in seq_len(sim_object@Sims)) {
        old <- sim_object@`Spatial Files`[[i]]
        if (nrow(old) != nrow(coords_list[[i]]) ||
            !isTRUE(all.equal(old$x, coords_list[[i]]$x)) ||
            !isTRUE(all.equal(old$y, coords_list[[i]]$y))) {
          stop("`base_pts` must match the existing `Spatial Files` coordinates.")
        }
      }
    }
  } else if (length(sim_object@`Spatial Files`) > 0) {
    coords_list <- lapply(sim_object@`Spatial Files`, function(d) {
      data.frame(x = d$x, y = d$y)
    })
  } else if (length(sim_object@Patterns) > 0) {
    coords_list <- lapply(sim_object@Patterns, function(d) {
      data.frame(x = d$x, y = d$y)
    })
  } else if (!is.null(n_cells_vec) || !is.null(counts_mat)) {
    use_engine_points <- TRUE
    coords_list <- NULL
  } else {
    sim_object@Patterns <- lapply(seq_len(sim_object@Sims), function(i) {
      pp <- spatstat.random::rpoispp(lambda, win = sim_object@Window)
      data.frame(x = pp$x, y = pp$y)
    })
    coords_list <- lapply(sim_object@Patterns, function(d) {
      data.frame(x = d$x, y = d$y)
    })
  }

  if (!use_engine_points && !is.null(n_cells_vec)) {
    rows <- vapply(coords_list, nrow, integer(1))
    if (any(rows != n_cells_vec)) {
      stop("`n_cells` does not match the existing base point count; use GenerateCellTypes with the same point pattern or omit `n_cells`.")
    }
  }
  if (!use_engine_points && !is.null(counts_mat)) {
    rows <- vapply(coords_list, nrow, integer(1))
    if (any(rowSums(counts_mat) > rows)) {
      stop("`counts` rows must not exceed the number of base points in the corresponding simulation.")
    }
  }
  if (use_engine_points) {
    if (!is.null(counts_mat) && is.null(n_cells_vec)) {
      n_cells_vec <- as.integer(rowSums(counts_mat))
    }
    if (!is.null(counts_mat) && !is.null(n_cells_vec) && any(rowSums(counts_mat) > n_cells_vec)) {
      stop("Each row of `counts` must sum to no more than `n_cells`.")
    }
  }

  if (!use_engine_points && length(sim_object@`Spatial Files`) == 0) {
    sim_object@`Spatial Files` <- lapply(coords_list, function(d) {
      data.frame(x = d$x, y = d$y)
    })
  }

  has_existing <- length(sim_object@CellTypes@`Probability Grids`) > 0 ||
    length(sim_object@CellTypes@Diagnostics) > 0
  if (has_existing && !overwrite) {
    stop("Cell-type simulation already exists and `overwrite == FALSE`.")
  }
  if (has_existing && overwrite) {
    old_names <- p$cell_names
    sim_object@`Spatial Files` <- lapply(sim_object@`Spatial Files`, function(df) {
      drop <- c("cell_type",
                grep("^Cell [0-9]+ (Probability|Assignment)$", names(df), value = TRUE),
                old_names)
      df[, setdiff(names(df), drop), drop = FALSE]
    })
  }

  grids <- vector("list", sim_object@Sims)
  cors <- vector("list", sim_object@Sims)
  realized <- vector("list", sim_object@Sims)
  caps <- numeric(sim_object@Sims)
  conv <- logical(sim_object@Sims)
  npts <- integer(sim_object@Sims)
  x_grid <- NULL
  y_grid <- NULL

  for (i in seq_len(sim_object@Sims)) {
    base <- if (!use_engine_points) {
      data.frame(x = coords_list[[i]]$x, y = coords_list[[i]]$y)
    } else {
      NULL
    }
    if (!is.null(counts_mat)) {
      denom <- if (!is.null(n_cells_vec)) n_cells_vec[i] else nrow(base)
      if (is.null(denom) || denom <= 0) stop("Could not determine the total cell count for exact `counts`.")
      abund_i <- as.numeric(counts_mat[i, ]) / denom
    } else {
      abund_i <- abundances
    }
    sim_args <- list(
      win = sim_object@Window, lambda = lambda, abundances = abund_i,
      univar_strength = univar_strength, cluster_scale = cluster_scale,
      shift_mat = shift_mat, cell_names = cell_names,
      n_grid = n_grid, hotspot_quantile = hotspot_quantile,
      seed = if (!is.null(seed)) seed + i - 1 else NULL,
      cores = cores, store_grids = store_grids, use_cpp = use_cpp,
      label_mode = label_mode, min_dist = min_dist,
      extra_shift_mat = extra_shift_mat, extra_scale = extra_scale,
      extra_factors = extra_factors
    )
    if (!is.null(base)) sim_args$base_pts <- base
    if (is.null(base) && !is.null(n_cells_vec)) sim_args$n_cells <- n_cells_vec[i]
    if (!is.null(counts_mat)) sim_args$label_counts <- counts_mat[i, ]
    sim <- do.call(simulate_multitype_cells, sim_args)
    if (i == 1) {
      x_grid <- sim$x_grid
      y_grid <- sim$y_grid
    }
    if (use_engine_points) {
      sim_object@Patterns[[i]] <- data.frame(x = sim$df$x, y = sim$df$y)
    }
    if (length(sim_object@`Spatial Files`) < i) {
      df <- data.frame(x = sim$df$x, y = sim$df$y)
    } else {
      df <- sim_object@`Spatial Files`[[i]]
    }
    collision <- intersect(cell_names, names(df))
    if (length(collision) > 0) {
      stop("Cell type names conflict with existing `Spatial Files` columns: ",
           paste(collision, collapse = ", "))
    }
    df$cell_type <- as.character(sim$df$cell_type)
    for (k in seq_len(K)) {
      df[[paste0("Cell ", k, " Probability")]] <- sim$probs[, k]
      df[[paste0("Cell ", k, " Assignment")]] <-
        ifelse(sim$df$cell_type == cell_names[k], "Positive", "Negative")
      df[[cell_names[k]]] <- as.integer(sim$df$cell_type == cell_names[k])
    }
    sim_object@`Spatial Files`[[i]] <- df
    grids[i] <- list(sim$prob_grids)
    cors[[i]] <- sim$cor_info
    realized[[i]] <- sim$realized_abundances
    caps[i] <- sim$cap_fraction
    conv[i] <- sim$converged
    npts[i] <- sim$n_points
  }

  realized_mat <- do.call(rbind, lapply(realized, function(x) {
    out <- rep(0, K + 1)
    names(out) <- c("Background", cell_names)
    out[names(x)] <- as.numeric(x)
    out
  }))
    sim_object@CellTypes <- methods::new("CellTypes",
    Parameters = list(
      lambda = lambda,
      abundances = if (!is.null(abundances)) abundances else {
        denom <- if (!is.null(n_cells_vec)) n_cells_vec else pmax(rowSums(counts_mat), 1)
        as.numeric(colMeans(sweep(counts_mat, 1, denom, "/")))
      },
      univar_strength = univar_strength, cluster_scale = cluster_scale,
      shift_mat = shift_mat, R = cors[[1]]$R, cell_names = cell_names,
      n_grid = n_grid, hotspot_quantile = hotspot_quantile,
      label_mode = label_mode, n_cells = n_cells_vec, counts = counts_mat,
      min_dist = min_dist, extra_shift_mat = extra_shift_mat,
      extra_scale = extra_scale,
      extra_factors = extra_factors,
      x_grid = x_grid, y_grid = y_grid
    ),
    `Probability Grids` = grids,
    Correlation = cors,
    Diagnostics = list(
      realized_abundances = realized_mat,
      cap_fraction = caps, converged = conv, n_points = npts,
      seed = seed, call = match.call()
    )
  )
  sim_object
}
