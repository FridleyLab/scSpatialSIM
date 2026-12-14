test_that("CreateSimulationObject initializes multitype defaults", {
  obj <- CreateSimulationObject(sims = 2, cell_types = 3, window = spatstat.geom::owin(c(0, 10), c(0, 10)))
  expect_s4_class(obj, "SpatSimObj")
  expect_s4_class(obj@Multitype, "Multitype")
  p <- obj@Multitype@Parameters
  expect_equal(length(p$abundances), 3)
  expect_equal(dim(p$shift_mat), c(3, 3))
  expect_true(all(diag(p$shift_mat) == 0))
  expect_equal(p$cell_names, paste0("Type_", 1:3))
})

test_that("GenerateMultitypePattern populates slots and preserves columns", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  obj <- CreateSimulationObject(sims = 2, cell_types = 2, window = win)
  obj <- GenerateSpatialPattern(obj, lambda = 20)
  obj <- GenerateTissue(obj, density_heatmap = FALSE)
  obj <- GenerateHoles(obj, density_heatmap = FALSE)
  obj <- GenerateMultitypePattern(
    obj, abundances = c(0.15, 0.05), univar_strength = c(1.0, 0.0),
    cluster_scale = c(1, 1), shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
    cell_names = c("Tumor", "Immune"), n_grid = 64, seed = 42
  )
  expect_length(obj@Multitype@`Probability Grids`, 2)
  expect_length(obj@Multitype@Correlation, 2)
  expect_equal(length(obj@Multitype@Parameters$x_grid), 64)
  expect_true(all(c("cell_type", "Cell 1 Assignment", "Cell 2 Assignment",
                    "Tumor", "Immune") %in% names(obj@`Spatial Files`[[1]])))
  expect_true(all(c("Tissue Assignment", "Hole Assignment") %in% names(obj@`Spatial Files`[[1]])))
  for (d in obj@`Spatial Files`) {
    expect_true(all(d$Tumor + d$Immune <= 1))
    expect_lt(abs(mean(d$cell_type == "Tumor") - 0.15), 0.03)
    expect_lt(abs(mean(d$cell_type == "Immune") - 0.05), 0.02)
  }
  expect_lt(mean(obj@Multitype@Diagnostics$cap_fraction), 0.01)
  expect_error(GenerateMultitypePattern(obj, abundances = c(0.15, 0.05),
                                        cell_names = c("Tumor", "Immune")),
               "already exists")
  obj2 <- GenerateMultitypePattern(obj, abundances = c(0.1, 0.1),
    univar_strength = c(0, 0), cluster_scale = c(1, 1),
    cell_names = c("Tumor", "Immune"), n_grid = 64, overwrite = TRUE, seed = 7)
  expect_equal(length(obj2@Multitype@Parameters$abundances), 2)
})

test_that("EstimateSimulationParameters keeps small lambda precision", {
  skip_on_cran()
  set.seed(11)
  win <- spatstat.geom::owin(c(0, 100), c(0, 100))
  x <- stats::runif(50, 0, 100)
  y <- stats::runif(50, 0, 100)
  marks <- factor(rep(c("A", "B"), each = 25))
  pp <- spatstat.geom::ppp(x, y, window = win, marks = marks)
  est <- suppressWarnings(EstimateSimulationParameters(pp, stat = "L", r_max = 20, n_r = 20))
  expect_equal(est$lambda, 0.005, tolerance = 1e-8)
  expect_equal(est$cell_names, c("A", "B"))
  expect_true(all(c("univar_strength", "cluster_scale", "shift_mat") %in% names(est)))
})

test_that("C++ helpers match R implementations", {
  set.seed(1)
  field <- matrix(stats::rnorm(64 * 64), 64, 64)
  xr <- c(0, 10); yr <- c(0, 10)
  x <- stats::runif(200, 0, 10); y <- stats::runif(200, 0, 10)
  r_interp <- scSpatialSIM:::interp_grid_pts(field, x, y, xr, yr)
  cpp_interp <- scSpatialSIM:::interp_grid_pts_cpp(field, x, y, xr, yr)
  expect_equal(cpp_interp, r_interp, tolerance = 1e-10)

  set.seed(2)
  m_pts <- matrix(stats::runif(500 * 3, 0.2, 3), 500, 3)
  abundances <- c(0.10, 0.05, 0.01)
  calibrate_r <- function(m, a) {
    c_scale <- a / colMeans(m)
    for (iter in seq_len(120)) {
      raw_p <- sweep(m, 2, c_scale, "*")
      tot_p <- rowSums(raw_p)
      probs <- raw_p * ifelse(tot_p > 1, 1 / tot_p, 1)
      mean_p <- colMeans(probs)
      if (max(abs(mean_p - a)) < 1e-7) break
      c_scale <- c_scale * (a / pmax(mean_p, 1e-12))
    }
    list(probs = probs, c_scale = c_scale,
         cap_fraction = mean(rowSums(sweep(m, 2, c_scale, "*")) > 1))
  }
  r_cal <- calibrate_r(m_pts, abundances)
  cpp_cal <- scSpatialSIM:::calibrate_probs_cpp(m_pts, abundances)
  expect_equal(cpp_cal$probs, r_cal$probs, tolerance = 1e-8)
  expect_equal(cpp_cal$c_scale, r_cal$c_scale, tolerance = 1e-8)
  expect_equal(cpp_cal$cap_fraction, r_cal$cap_fraction, tolerance = 1e-8)

  set.seed(3)
  full_probs <- matrix(stats::runif(300 * 4), 300, 4)
  full_probs <- full_probs / rowSums(full_probs)
  set.seed(123)
  u <- stats::runif(nrow(full_probs))
  lab_r <- max.col(u < t(apply(full_probs, 1, cumsum)), ties.method = "first")
  set.seed(123)
  lab_cpp <- scSpatialSIM:::sample_labels_cpp(full_probs)
  expect_equal(lab_cpp, lab_r)

  r <- seq(0, 2, length.out = 50)
  expect_equal(scSpatialSIM:::theoretical_L_minus_r_cpp(r, 1.2, 1.2, 0.65, 0.65, 1.0),
               scSpatialSIM:::theoretical_L_minus_r(r, 1.2, 1.2, 0.65, 0.65, 1.0),
               tolerance = 1e-8)
})

test_that("Spatial statistics and downstream helpers work on multitype output", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  obj <- CreateSimulationObject(sims = 1, cell_types = 2, window = win)
  obj <- GenerateSpatialPattern(obj, lambda = 30)
  obj <- GenerateMultitypePattern(obj, abundances = c(0.2, 0.05),
    univar_strength = c(1.2, 0), cluster_scale = c(1, 1),
    shift_mat = matrix(c(0, 0.5, 0.5, 0), 2, 2),
    cell_names = c("A", "B"), n_grid = 64, seed = 5)
  params <- list(cell_names = c("A", "B"),
                 univar_strength = c(1.2, 0),
                 cluster_scale = c(1, 1),
                 R = obj@Multitype@Correlation[[1]]$R)
  stats <- CalculateSpatialStats(obj@`Spatial Files`[[1]], stats = c("K", "L"),
                                 cell_names = c("A", "B"), win = win, params = params)
  expect_true(all(c("K", "L") %in% stats$stat))
  expect_true(any(is.finite(stats$value)))

  spatial <- CreateSpatialList(obj, single_df = FALSE)
  expect_equal(nrow(spatial[[1]]), nrow(obj@`Spatial Files`[[1]]))
  expect_true(all(spatial[[1]]$`Cell 1 Assignment` %in% c(0, 1)))
  dist <- GenerateDistributions(spatial, positive_mean = 10, negative_mean = 2)
  expect_true("Cell 1 Var" %in% names(dist[[1]]))
  expect_true("Cell 2 Var" %in% names(dist[[1]]))
  smry <- SummariseSpatial(spatial, markers = c("A", "B"))
  expect_equal(nrow(smry), 1)
})
