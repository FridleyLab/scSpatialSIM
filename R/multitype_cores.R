# ==============================================================================
# multitype_cores.R
# Crop a larger simulated multitype field into multiple core samples. This
# preserves large-scale heterogeneity from the parent field while producing
# independent-looking core-level data frames in a common local window.
# ==============================================================================

# Check whether a core of the given shape/size centred at (cx, cy) lies
# completely inside the parent window. This is a conservative outline check.
core_inside_window <- function(large_win, cx, cy, core_size, shape) {
  half <- core_size / 2
  if (shape == "square") {
    xs <- c(cx - half, cx + half, cx - half, cx + half)
    ys <- c(cy - half, cy - half, cy + half, cy + half)
  } else {
    ang <- seq(0, 2 * pi, length.out = 33)[-33]
    xs <- cx + half * cos(ang)
    ys <- cy + half * sin(ang)
  }
  all(spatstat.geom::inside.owin(xs, ys, large_win))
}

#' Crop a simulated multitype field into core samples
#'
#' Takes a \code{SpatSimObj} containing a larger simulated field (from
#' \code{\link{GenerateCellTypes}}) and extracts one or more core
#' samples, returning a new \code{SpatSimObj} whose simulations are the cores
#' in a common local window. This models core-to-core heterogeneity caused by
#' sampling a larger tissue field and avoids re-simulating each core from
#' scratch.
#'
#' @param sim_object A \code{SpatSimObj} with multitype assignments in
#'   \code{Spatial Files} (run \code{GenerateCellTypes()} first).
#' @param core_size Side length for square cores or diameter for circular
#'   cores, in the units of the parent window.
#' @param n_cores Number of cores to extract. Defaults to 1.
#' @param shape Core shape: \code{"square"} or \code{"circle"}.
#' @param seed Optional integer seed for reproducible core placement.
#' @param non_overlap Logical; try to place cores without overlap within the
#'   same parent simulation. Falls back to allowing overlap with a warning if
#'   placement fails.
#' @param max_attempts Maximum placement attempts per core.
#'
#' @return A new \code{SpatSimObj} with \code{Sims = n_cores}; each element of
#'   \code{Spatial Files} is a core in local coordinates. Core metadata is
#'   stored in \code{CellTypes@Diagnostics$cores}. Per-point columns from the
#'   parent (tissue, holes, probabilities, assignments) are retained.
#'
#' @details Cores are centered uniformly at random inside the parent window
#'   subject to the full core fitting inside it. Parent simulations are cycled
#'   by core index. Points are selected by the core shape and translated to a
#'   common local window with lower-left corner (0, 0). The parent latent
#'   fields are not re-simulated, so cores from the same parent share its
#'   large-scale field structure; if parent simulations come from independent
#'   seeds they are independent. Multiple cores from one parent are not
#'   independent replicates for Monte Carlo error.
#'
#' @export
#' @examples
#' win <- spatstat.geom::owin(c(0, 20), c(0, 20))
#' sim <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
#' sim <- GenerateCellTypes(sim, n_cells = 2000,
#'   abundances = c(0.15, 0.05), univar_strength = c(1.0, 0),
#'   cluster_scale = c(1, 1), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
#'   cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 1)
#' cores <- GenerateCellTypeCores(sim, core_size = 5, n_cores = 2, seed = 2)
#' summary(cores)
GenerateCellTypeCores <- function(sim_object, core_size, n_cores = 1L,
                                   shape = c("square", "circle"), seed = NULL,
                                   non_overlap = TRUE, max_attempts = 1000L) {
  if (!methods::is(sim_object, "SpatSimObj")) {
    stop("`sim_object` must be of class 'SpatSimObj'.")
  }
  if (length(sim_object@`Spatial Files`) == 0 ||
      !"cell_type" %in% names(sim_object@`Spatial Files`[[1]])) {
    stop("Run GenerateCellTypes() first so the object has `cell_type` assignments.")
  }
  shape <- match.arg(shape)
  if (!is.numeric(core_size) || length(core_size) != 1 || !is.finite(core_size) || core_size <= 0) {
    stop("`core_size` must be a single positive number.")
  }
  if (!is.numeric(n_cores) || length(n_cores) != 1 || !is.finite(n_cores) || n_cores < 1) {
    stop("`n_cores` must be a positive integer.")
  }
  n_cores <- as.integer(round(n_cores))
  if (!is.numeric(max_attempts) || length(max_attempts) != 1 || max_attempts < 1) {
    stop("`max_attempts` must be a positive integer.")
  }
  max_attempts <- as.integer(round(max_attempts))
  if (!is.logical(non_overlap) || length(non_overlap) != 1 || is.na(non_overlap)) {
    stop("`non_overlap` must be TRUE or FALSE.")
  }
  if (!is.null(seed)) set.seed(seed)

  large_win <- sim_object@Window
  area_large <- spatstat.geom::area.owin(large_win)
  if (core_size > diff(large_win$xrange) || core_size > diff(large_win$yrange)) {
    stop("`core_size` is larger than the parent window.")
  }
  if (shape == "square") {
    local_window <- spatstat.geom::owin(c(0, core_size), c(0, core_size))
  } else {
    local_window <- spatstat.geom::disc(radius = core_size / 2,
                                        centre = c(core_size / 2, core_size / 2),
                                        npoly = 256)
  }

  n_parent <- length(sim_object@`Spatial Files`)
  cell_names <- sim_object@CellTypes@Parameters$cell_names
  if (is.null(cell_names)) {
    cell_names <- setdiff(unique(as.character(sim_object@`Spatial Files`[[1]]$cell_type)), "Background")
  }
  half <- core_size / 2
  xr <- large_win$xrange
  yr <- large_win$yrange
  accepted <- list()
  spatial_files <- vector("list", n_cores)
  patterns <- vector("list", n_cores)
  cores_meta <- vector("list", n_cores)

  for (core in seq_len(n_cores)) {
    src <- ((core - 1L) %% n_parent) + 1L
    placed <- FALSE
    allow_overlap <- !non_overlap
    for (attempt in seq_len(max_attempts)) {
      cx <- stats::runif(1, xr[1] + half, xr[2] - half)
      cy <- stats::runif(1, yr[1] + half, yr[2] - half)
      if (!core_inside_window(large_win, cx, cy, core_size, shape)) next
      if (!allow_overlap) {
        conflict <- FALSE
        for (prev in accepted) {
          if (prev$src != src) next
          if (shape == "square") {
            if (abs(prev$cx - cx) < core_size && abs(prev$cy - cy) < core_size) {
              conflict <- TRUE
              break
            }
          } else {
            if ((prev$cx - cx)^2 + (prev$cy - cy)^2 < core_size^2) {
              conflict <- TRUE
              break
            }
          }
        }
        if (conflict) next
      }
      placed <- TRUE
      break
    }
    if (!placed && !non_overlap) stop("Could not place a core fully inside the parent window.")
    if (!placed) {
      warning("Could not place a non-overlapping core after `max_attempts`; allowing overlap for remaining cores.")
      non_overlap <- FALSE
      for (attempt in seq_len(max_attempts)) {
        cx <- stats::runif(1, xr[1] + half, xr[2] - half)
        cy <- stats::runif(1, yr[1] + half, yr[2] - half)
        if (core_inside_window(large_win, cx, cy, core_size, shape)) {
          placed <- TRUE
          break
        }
      }
    }
    if (!placed) stop("Could not place a core fully inside the parent window.")
    accepted[[length(accepted) + 1L]] <- list(cx = cx, cy = cy, src = src)

    if (shape == "square") {
      core_win <- spatstat.geom::owin(c(cx - half, cx + half), c(cy - half, cy + half))
    } else {
      core_win <- spatstat.geom::disc(radius = half, centre = c(cx, cy), npoly = 256)
    }
    src_df <- sim_object@`Spatial Files`[[src]]
    inside <- spatstat.geom::inside.owin(src_df$x, src_df$y, core_win)
    cropped <- src_df[inside, , drop = FALSE]
    origin_x <- cx - half
    origin_y <- cy - half
    cropped$x <- cropped$x - origin_x
    cropped$y <- cropped$y - origin_y
    spatial_files[[core]] <- cropped
    patterns[[core]] <- data.frame(x = cropped$x, y = cropped$y)
    cores_meta[[core]] <- data.frame(
      core = core, source_sim = src, center_x = cx, center_y = cy,
      n_points = nrow(cropped)
    )
  }

  realized <- lapply(spatial_files, function(df) {
    counts <- table(factor(df$cell_type, levels = c("Background", cell_names)))
    if (sum(counts) == 0) return(rep(0, length(counts)) / length(counts))
    as.numeric(counts) / sum(counts)
  })
  realized_mat <- do.call(rbind, realized)
  colnames(realized_mat) <- c("Background", cell_names)
  caps <- vapply(seq_len(n_cores), function(i) {
    src <- cores_meta[[i]]$source_sim
    vals <- sim_object@CellTypes@Diagnostics$cap_fraction
    if (length(vals) >= src) vals[src] else NA_real_
  }, numeric(1))
  conv <- vapply(seq_len(n_cores), function(i) {
    src <- cores_meta[[i]]$source_sim
    vals <- sim_object@CellTypes@Diagnostics$converged
    if (length(vals) >= src) vals[src] else NA
  }, logical(1))
  npts <- vapply(spatial_files, nrow, integer(1))
  source_cor <- sim_object@CellTypes@Correlation
  cors <- lapply(seq_len(n_cores), function(i) {
    src <- cores_meta[[i]]$source_sim
    if (length(source_cor) >= src) source_cor[[src]] else list()
  })
  prob_grids <- vector("list", n_cores)
  p <- sim_object@CellTypes@Parameters
  new_obj <- methods::new("SpatSimObj",
    Window = local_window,
    Sims = n_cores,
    Patterns = patterns,
    Tissue = methods::new("Tissue1/Tissue2", Parameters = sim_object@Tissue@Parameters),
    Holes = methods::new("Holes", Parameters = sim_object@Holes@Parameters),
    `Spatial Files` = spatial_files
  )
  new_obj@CellTypes <- methods::new("CellTypes",
    Parameters = list(
      lambda = p$lambda, abundances = p$abundances,
      univar_strength = p$univar_strength, cluster_scale = p$cluster_scale,
      shift_mat = p$shift_mat,
      R = if (length(source_cor) > 0L) source_cor[[1]]$R else NULL,
      cell_names = cell_names,
      n_grid = p$n_grid, hotspot_quantile = p$hotspot_quantile,
      label_mode = p$label_mode,
      min_dist = p$min_dist,
      extra_shift_mat = p$extra_shift_mat,
      extra_scale = p$extra_scale,
      extra_factors = p$extra_factors,
      x_grid = NULL, y_grid = NULL,
      core_size = core_size, core_shape = shape,
      source_window = large_win, parent_sims = n_parent
    ),
    `Probability Grids` = prob_grids,
    Correlation = cors,
    Diagnostics = list(
      realized_abundances = realized_mat,
      cap_fraction = caps, converged = conv, n_points = npts,
      seed = seed, cores = do.call(rbind, cores_meta), call = match.call()
    )
  )
  new_obj
}
