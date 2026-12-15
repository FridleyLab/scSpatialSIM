# ==============================================================================
# multitype_integration.R
# S4 integration of the Gemini Neon multitype engine into SpatSimObj.
# ==============================================================================

multitype_palette <- function(cell_names) {
  types <- setdiff(cell_names, "Background")
  cols <- c("Background" = "grey70", grDevices::hcl.colors(length(types), "Dark 3"))
  stats::setNames(cols, c("Background", types))
}

#' Generate a multitype spatial pattern
#'
#' Simulates mutually exclusive cell-type labels on the base point pattern of a
#' \code{SpatSimObj} using a multivariate log-Gaussian Cox process (M-LGCP) with
#' optional hotspot-focused exclusion/attraction. This replaces the previous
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
#'   Positive values shift types apart (segregation), negative values indicate
#'   independence, and zero means colocalization. See Details.
#' @param cell_names Character vector of K unique cell-type names. Cannot include
#'   \code{"Background"}.
#' @param n_grid Integer latent-field grid resolution.
#' @param hotspot_quantile Quantile in (0, 1) defining hotspots of clustered
#'   types for hotspot-focused segregation.
#' @param seed Optional integer seed.
#' @param overwrite Logical; replace existing multitype assignments if present.
#' @param base_pts Optional data.frame or list of data.frames with columns
#'   \code{x} and \code{y} to use as base points instead of the generated
#'   patterns.
#' @param cores Integer number of cores (reserved; currently single-threaded).
#' @param store_grids Logical; store probability grids for plotting.
#' @param use_cpp Logical; use compiled hot loops when available.
#'
#' @return The updated \code{SpatSimObj} with multitype columns added to each
#'   element of the \code{Spatial Files} slot and diagnostics in the
#'   \code{Multitype} slot.
#'
#' @details The engine builds K correlated stationary Gaussian random fields and
#'   turns them into type-specific intensity multipliers. For a type with
#'   \code{sigma > 0}, the multiplier is \code{exp(sigma * Z)}. When a
#'   non-clustered type has a negative correlation with a clustered type, the
#'   clustered type's hotspots are excluded from that type using the
#'   \code{hotspot_quantile} threshold. Labels are assigned exclusively, with an
#'   explicit Background class, and the calibration step matches the requested
#'   marginal abundances.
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
#' @export
#'
#' @examples
#' sim <- CreateSimulationObject(sims = 2, cell_types = 2)
#' sim <- GenerateSpatialPattern(sim, lambda = 30)
#' sim <- GenerateMultitypePattern(sim, abundances = c(0.15, 0.05),
#'   univar_strength = c(1.0, 0.0), cluster_scale = c(0.8, 0.8),
#'   cell_names = c("Tumor", "Immune"),
#'   shift_mat = matrix(c(0, 0.8, 0.8, 0), 2, 2))
#' summary(sim)
GenerateMultitypePattern <- function(sim_object, lambda = NULL, abundances = NULL,
                                     univar_strength = NULL, cluster_scale = NULL,
                                     shift_mat = NULL, cell_names = NULL,
                                     n_grid = NULL, hotspot_quantile = NULL,
                                     seed = NULL, overwrite = FALSE,
                                     base_pts = NULL, cores = 1,
                                     store_grids = TRUE, use_cpp = TRUE) {
  if (!methods::is(sim_object, "SpatSimObj")) {
    stop("`sim_object` must be of class 'SpatSimObj'.")
  }
  p <- sim_object@Multitype@Parameters
  if (is.null(abundances)) abundances <- p$abundances
  if (is.null(abundances)) stop("`abundances` is required.")
  K <- length(abundances)
  if (is.null(lambda)) lambda <- if (is.finite(p$lambda)) p$lambda else 25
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
  if (is.null(n_grid)) n_grid <- if (is.finite(p$n_grid)) p$n_grid else 128
  if (is.null(hotspot_quantile)) {
    hotspot_quantile <- if (is.finite(p$hotspot_quantile)) p$hotspot_quantile else 0.8
  }

  if (!is.null(seed)) set.seed(seed)

  # Resolve base point coordinates for each simulation.
  if (!is.null(base_pts)) {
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
  } else {
    sim_object@Patterns <- lapply(seq_len(sim_object@Sims), function(i) {
      pp <- spatstat.random::rpoispp(lambda, win = sim_object@Window)
      data.frame(x = pp$x, y = pp$y)
    })
    coords_list <- lapply(sim_object@Patterns, function(d) {
      data.frame(x = d$x, y = d$y)
    })
  }

  if (length(sim_object@`Spatial Files`) == 0) {
    sim_object@`Spatial Files` <- lapply(coords_list, function(d) {
      data.frame(x = d$x, y = d$y)
    })
  }

  has_existing <- length(sim_object@Multitype@`Probability Grids`) > 0 ||
    length(sim_object@Multitype@Diagnostics) > 0
  if (has_existing && !overwrite) {
    stop("Multitype simulation already exists and `overwrite == FALSE`.")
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
    base <- data.frame(x = coords_list[[i]]$x, y = coords_list[[i]]$y)
    sim <- simulate_multitype_cells(
      win = sim_object@Window, lambda = lambda, abundances = abundances,
      univar_strength = univar_strength, cluster_scale = cluster_scale,
      shift_mat = shift_mat, cell_names = cell_names, base_pts = base,
      n_grid = n_grid, hotspot_quantile = hotspot_quantile,
      seed = if (!is.null(seed)) seed + i - 1 else NULL,
      cores = cores, store_grids = store_grids, use_cpp = use_cpp
    )
    if (i == 1) {
      x_grid <- sim$x_grid
      y_grid <- sim$y_grid
    }
    df <- sim_object@`Spatial Files`[[i]]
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
    grids[[i]] <- sim$prob_grids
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
  sim_object@Multitype <- methods::new("Multitype",
    Parameters = list(
      lambda = lambda, abundances = abundances,
      univar_strength = univar_strength, cluster_scale = cluster_scale,
      shift_mat = shift_mat, cell_names = cell_names,
      n_grid = n_grid, hotspot_quantile = hotspot_quantile,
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
