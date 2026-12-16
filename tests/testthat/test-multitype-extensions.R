test_that("single cell type uses the multitype engine", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  obj <- CreateSimulationObject(sims = 1, cell_types = 1, window = win)
  obj <- GenerateCellTypes(obj, n_cells = 200, abundances = 0.2,
    univar_strength = 1.2, cluster_scale = 0.65, cell_names = "Tumor",
    n_grid = 64, seed = 1)
  expect_equal(nrow(obj@`Spatial Files`[[1]]), 200)
  expect_true(all(c("cell_type", "Cell 1 Assignment", "Tumor") %in% names(obj@`Spatial Files`[[1]])))
  expect_true(all(obj@`Spatial Files`[[1]]$cell_type %in% c("Tumor", "Background")))
})

test_that("exact counts and exact n_cells are honoured", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  obj <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
  obj <- GenerateCellTypes(obj, counts = c(3, 8), n_cells = 100,
    univar_strength = c(1.2, 0), cluster_scale = c(0.65, 0.65),
    cell_names = c("A", "B"), shift_mat = matrix(c(0, -1, -1, 0), 2, 2),
    n_grid = 64, seed = 2)
  tab <- table(obj@`Spatial Files`[[1]]$cell_type)
  expect_equal(nrow(obj@`Spatial Files`[[1]]), 100)
  expect_equal(as.integer(tab["A"]), 3)
  expect_equal(as.integer(tab["B"]), 8)
  expect_equal(as.integer(tab["Background"]), 89)
})

test_that("n_cells works with a circular TMA-like window", {
  skip_on_cran()
  win <- spatstat.geom::disc(radius = 0.5, centre = c(0, 0))
  obj <- CreateSimulationObject(sims = 1, cell_types = 1, window = win)
  obj <- GenerateCellTypes(obj, n_cells = 50, abundances = 0.2,
    univar_strength = 1.2, cluster_scale = 0.1, cell_names = "Tumor",
    n_grid = 64, seed = 3)
  expect_equal(nrow(obj@`Spatial Files`[[1]]), 50)
  expect_true(all(spatstat.geom::inside.owin(
    obj@`Spatial Files`[[1]]$x, obj@`Spatial Files`[[1]]$y, win)))
  expect_equal(spatstat.geom::area.owin(obj@Window), pi * 0.25, tolerance = 1e-3)
})

test_that("hard-core min_dist is respected", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  s <- simulate_multitype_cells(win = win, lambda = 30,
    abundances = c(0.1, 0.05), univar_strength = c(1.2, 0),
    cluster_scale = c(0.65, 0.65), shift_mat = matrix(c(0, -1, -1, 0), 2, 2),
    cell_names = c("A", "B"), n_grid = 64, seed = 4, min_dist = 0.5,
    store_grids = FALSE)
  d <- stats::dist(s$df[, c("x", "y")])
  expect_gte(min(d), 0.5 - 1e-8)
  expect_lt(s$n_points, 3000)
})

test_that("independent-Cox mode avoids background competition", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  s <- simulate_multitype_cells(win = win, lambda = 30,
    abundances = c(0.6, 0.4), univar_strength = c(1.2, 0.8),
    cluster_scale = c(0.65, 0.65), shift_mat = matrix(c(0, 0.2, 0.2, 0), 2, 2),
    cell_names = c("A", "B"), n_grid = 64, seed = 5,
    label_mode = "independent", store_grids = FALSE)
  expect_equal(s$cap_fraction, 0)
  expect_true(s$converged)
  expect_true(all(s$df$cell_type %in% c("A", "B")))
  expect_gt(s$n_points, 1000)
})

test_that("independent mode ignores hotspot exclusion for sigma = 0", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  s <- simulate_multitype_cells(win = win, lambda = 30,
    abundances = c(0.5, 0.5), univar_strength = c(1.2, 0),
    cluster_scale = c(0.65, 0.65),
    shift_mat = matrix(c(0, 0.8, 0.8, 0), 2, 2),
    cell_names = c("A", "B"), n_grid = 64, seed = 12,
    label_mode = "independent", store_grids = FALSE)
  # A sigma = 0 type has a flat multiplier; its per-candidate probability
  # must not vary with the other type's hotspots.
  expect_lt(diff(range(s$probs[, 2])), 1e-12)
})

test_that("independent-mode hard-core thinning preserves realized counts", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  s <- simulate_multitype_cells(win = win, lambda = 30,
    abundances = c(0.5, 0.5), univar_strength = c(1.2, 0.8),
    cluster_scale = c(0.65, 0.65),
    shift_mat = matrix(c(0, 0.2, 0.2, 0), 2, 2),
    cell_names = c("A", "B"), n_grid = 64, seed = 11,
    label_mode = "independent", min_dist = 0.5, store_grids = FALSE)
  d <- stats::dist(s$df[, c("x", "y")])
  expect_gte(min(d), 0.5 - 1e-8)
  expect_gt(s$n_points, 150)
  expect_equal(nrow(s$probs), s$n_points)
  expect_equal(nrow(s$df), s$n_points)
})

test_that("independent-mode hard-core thinning keeps probability columns aligned", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  obj <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
  obj <- GenerateCellTypes(obj, lambda = 30,
    abundances = c(0.5, 0.5), univar_strength = c(1.2, 0.8),
    cluster_scale = c(0.65, 0.65),
    shift_mat = matrix(c(0, 0.2, 0.2, 0), 2, 2),
    cell_names = c("A", "B"), n_grid = 64, seed = 11,
    label_mode = "independent", min_dist = 0.5, store_grids = FALSE)
  df <- obj@`Spatial Files`[[1]]
  expect_equal(nrow(df), length(df$x))
  expect_equal(nrow(df), obj@CellTypes@Diagnostics$n_points)
  expect_true(all(is.finite(df[["Cell 1 Probability"]])))
  expect_true(all(is.finite(df[["Cell 2 Probability"]])))
})

test_that("extra short-range component can change bivariate sign", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 20), c(0, 20))
  vals <- lapply(1:3, function(rep) {
    s <- simulate_multitype_cells(win = win, lambda = 20,
      abundances = c(0.2, 0.1), univar_strength = c(1.2, 1.2),
      cluster_scale = c(1.5, 1.5), shift_mat = matrix(c(0, 0.4, 0.4, 0), 2, 2),
      extra_shift_mat = matrix(c(0, 1, 1, 0), 2, 2), extra_scale = 0.5,
      cell_names = c("Type_1", "Type_2"), n_grid = 64, seed = rep,
      store_grids = FALSE)
    L <- compute_all_L(s$ppp, c("Type_1", "Type_2"), r_max = 3, n_r = 16)
    L[L$kind == "Bivariate", ]
  })
  mean_L <- rowMeans(do.call(cbind, lapply(vals, function(d) d$L_minus_r)))
  r <- vals[[1]]$r
  expect_lt(mean_L[which.min(abs(r - 0.6))], 0)
  expect_gt(mean_L[which.min(abs(r - 3.0))], 0)
})

test_that("extra_factors validates and combines multi-scale components", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  args <- list(
    win = win, lambda = 20, abundances = c(0.2, 0.1),
    univar_strength = c(1.2, 1.2), cluster_scale = c(1.5, 1.5),
    shift_mat = matrix(c(0, 0.4, 0.4, 0), 2, 2),
    cell_names = c("Type_1", "Type_2"), n_grid = 64,
    label_mode = "independent", store_grids = FALSE, seed = 2
  )
  expect_error(do.call(simulate_multitype_cells, c(args, list(
    extra_factors = list(list(scale = 0.5, loading = c(1, 1, 1)))))),
    "length K")
  expect_error(do.call(simulate_multitype_cells, c(args, list(
    extra_factors = list(list(scale = 0.5, covariance = matrix(c(1, 2, 2, 1), 2, 2)))))),
    "positive semidefinite")
  factors <- list(
    list(scale = 0.5, loading = c(-1, 1)),
    list(scale = 0.5, loading = c(0.5, 0.5)),
    list(scale = 2, covariance = matrix(c(0.25, 0.1, 0.1, 0.25), 2, 2))
  )
  s1 <- do.call(simulate_multitype_cells, c(args, list(extra_factors = factors)))
  s2 <- do.call(simulate_multitype_cells, c(args, list(extra_factors = factors)))
  expect_identical(s1$df, s2$df)
  expect_length(s1$params$extra_factors, 2)
  expect_equal(s1$params$extra_factors[[1]]$scale, 0.5)
  expect_equal(s1$params$extra_factors[[1]]$covariance,
    tcrossprod(c(-1, 1)) + tcrossprod(c(0.5, 0.5)), tolerance = 1e-10)
  expect_equal(s1$params$extra_factors[[2]]$scale, 2)

  obj <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
  obj <- GenerateCellTypes(obj, abundances = c(0.2, 0.1),
    univar_strength = c(1.2, 1.2), cluster_scale = c(1.5, 1.5),
    shift_mat = args$shift_mat, cell_names = c("Type_1", "Type_2"),
    n_grid = 64, seed = 3, label_mode = "independent",
    extra_factors = factors)
  expect_equal(obj@CellTypes@Parameters$extra_factors,
    s1$params$extra_factors)
  expect_error(GenerateCellTypes(obj, extra_shift_mat = args$shift_mat,
    extra_scale = 0.5, extra_factors = factors, overwrite = TRUE),
    "not both")
})

test_that("extra_factors produce sign-changing bivariate L and theoretical curves", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 20), c(0, 20))
  factors <- list(list(scale = 1, loading = c(-1, 1)))
  sims <- lapply(1:3, function(rep) {
    s <- simulate_multitype_cells(win = win, lambda = 20,
      abundances = c(0.2, 0.1), univar_strength = c(1.4, 1.4),
      cluster_scale = c(2.5, 2.5),
      shift_mat = matrix(c(0, 0.3, 0.3, 0), 2, 2),
      extra_factors = factors, cell_names = c("Type_1", "Type_2"),
      n_grid = 96, seed = rep, store_grids = FALSE,
      label_mode = "independent")
    L <- compute_all_L(s$ppp, c("Type_1", "Type_2"), r_max = 3, n_r = 16)
    list(s = s, L = L[L$kind == "Bivariate", ])
  })
  mean_L <- rowMeans(do.call(cbind, lapply(sims, function(x) x$L$L_minus_r)))
  r <- sims[[1]]$L$r
  expect_lt(mean_L[which.min(abs(r - 0.6))], 0)
  expect_gt(mean_L[which.min(abs(r - 3.0))], 0)

  R <- matrix(c(1, 0.4, 0.4, 1), 2, 2)
  r_theo <- seq(0, 3, length.out = 40)
  L_theo <- theoretical_L_minus_r_factors(
    r_theo, c(1.4, 1.4), c(2.5, 2.5), R, factors, 1, 2)
  expect_lt(L_theo[which.min(abs(r_theo - 0.4))], 0)
  expect_gt(L_theo[length(r_theo)], 0)

  params <- list(
    cell_names = c("Type_1", "Type_2"),
    univar_strength = c(1.4, 1.4), cluster_scale = c(2.5, 2.5),
    R = R, extra_factors = sims[[1]]$s$params$extra_factors
  )
  stats <- CalculateSpatialStats(sims[[1]]$s$ppp, stats = "L",
    cell_names = c("Type_1", "Type_2"), win = win, r_max = 3, n_r = 12,
    params = params)
  expect_true(all(is.finite(stats$theoretical)))
})

test_that("EstimateSimulationParameters reports extra factors and min_dist", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 20), c(0, 20))
  s <- simulate_multitype_cells(
    win = win, lambda = 30, abundances = c(0.2, 0.1),
    univar_strength = c(1.2, 1.2), cluster_scale = c(2.5, 2.5),
    shift_mat = matrix(c(0, 0.4, 0.4, 0), 2, 2),
    extra_factors = list(list(scale = 1.5, loading = c(-1, 1))),
    cell_names = c("Type_1", "Type_2"), n_grid = 96, seed = 2,
    store_grids = FALSE, label_mode = "independent"
  )
  est <- suppressWarnings(EstimateSimulationParameters(
    s$ppp, stat = "L", r_max = 5, n_r = 14, extra_scales = 1.5
  ))
  expect_length(est$extra_factors, 1)
  expect_equal(est$extra_factors[[1]]$scale, 1.5)
  expect_length(est$extra_factors[[1]]$loading, 2)
  expect_true(is.finite(est$R[1, 2]))
  expect_equal(est$min_dist, min(spatstat.geom::nndist(s$ppp)), tolerance = 1e-12)
  expect_true(all(is.finite(CalculateSpatialStats(
    s$ppp, stats = "L", cell_names = c("Type_1", "Type_2"),
    r_max = 5, n_r = 14, params = est
  )$theoretical)))
  expect_null(suppressWarnings(EstimateSimulationParameters(
    s$ppp, stat = "L", r_max = 5, n_r = 14
  ))$extra_factors)
  expect_error(EstimateSimulationParameters(
    s$ppp, stat = "L", r_max = 5, n_r = 14, extra_scales = c(1, 1)
  ), "duplicate")
  expect_error(EstimateSimulationParameters(
    s$ppp, stat = "L", r_max = 5, n_r = 14, extra_scales = 1,
    extra_loading_bounds = c(1, -1)
  ), "lower < upper")
})

test_that("GenerateCellTypeCores crops fields and is reproducible", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 20), c(0, 20))
  sim <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
  sim <- GenerateCellTypes(sim, n_cells = 1200,
    abundances = c(0.15, 0.05), univar_strength = c(1, 0),
    cluster_scale = c(1, 1), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
    cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 1)
  cores1 <- GenerateCellTypeCores(sim, core_size = 5, n_cores = 2, seed = 2)
  cores2 <- GenerateCellTypeCores(sim, core_size = 5, n_cores = 2, seed = 2)
  expect_s4_class(cores1, "SpatSimObj")
  expect_equal(cores1@Sims, 2)
  expect_equal(nrow(cores1@CellTypes@Diagnostics$cores), 2)
  expect_true(all(vapply(cores1@`Spatial Files`, function(d) all(d$x >= 0 & d$x <= 5 & d$y >= 0 & d$y <= 5), logical(1))))
  expect_identical(cores1@`Spatial Files`, cores2@`Spatial Files`)
  cores_circle <- GenerateCellTypeCores(sim, core_size = 5, n_cores = 1,
    shape = "circle", seed = 2)
  expect_equal(spatstat.geom::area.owin(cores_circle@Window), pi * 2.5^2,
    tolerance = 1e-2)
})

test_that("DrawCellTypeCounts respects bounds and seed", {
  specs <- list(Tumor = 10, Immune = list(min = 3, max = 10, mean = 8))
  c1 <- DrawCellTypeCounts(9, specs, total_cells = 100, seed = 1)
  c2 <- DrawCellTypeCounts(9, specs, total_cells = 100, seed = 1)
  expect_identical(c1, c2)
  expect_equal(dim(c1), c(9, 2))
  expect_true(all(c1[, "Immune"] >= 3 & c1[, "Immune"] <= 10))
  expect_true(all(c1[, "Tumor"] == 10))
  expect_equal(attr(c1, "total_cells"), rep(100L, 9))
})

test_that("same seed reproduces the same multitype simulation", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  make_one <- function() {
    obj <- CreateSimulationObject(sims = 2, cell_types = 2, window = win)
    obj <- GenerateCellTypes(obj, n_cells = 500,
      abundances = c(0.15, 0.05), univar_strength = c(1.2, 0),
      cluster_scale = c(0.65, 0.65), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
      cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 7)
    obj@`Spatial Files`
  }
  expect_identical(make_one(), make_one())
})
