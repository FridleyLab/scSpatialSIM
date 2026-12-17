test_that("shift_mat convention matches documentation", {
  R0 <- scSpatialSIM:::shift_to_cor(matrix(c(0, 0, 0, 0), 2, 2))$R
  expect_equal(R0[1, 2], 1)
  R_half <- scSpatialSIM:::shift_to_cor(matrix(c(0, 0.5, 0.5, 0), 2, 2))$R
  expect_equal(R_half[1, 2], 0)
  R_one <- scSpatialSIM:::shift_to_cor(matrix(c(0, 1, 1, 0), 2, 2))$R
  expect_equal(R_one[1, 2], -1)
  R_ind <- scSpatialSIM:::shift_to_cor(matrix(c(0, -1, -1, 0), 2, 2))$R
  expect_equal(R_ind[1, 2], 0)
})

test_that("sigma-zero hotspot pairs have unavailable theoretical targets in exclusive mode", {
  set.seed(10)
  pp <- spatstat.geom::ppp(
    x = runif(60, 0, 10), y = runif(60, 0, 10),
    window = spatstat.geom::owin(c(0, 10), c(0, 10)),
    marks = factor(rep(c("A", "B"), each = 30))
  )
  params <- list(
    cell_names = c("A", "B"), univar_strength = c(1, 0),
    cluster_scale = c(1, 1), R = matrix(c(1, -0.6, -0.6, 1), 2, 2),
    shift_mat = matrix(c(0, 0.8, 0.8, 0), 2, 2)
  )
  st <- suppressWarnings(CalculateSpatialStats(
    pp, stats = c("L", "K", "pcf"), cell_names = c("A", "B"),
    r_max = 2, n_r = 5, params = params
  ))
  biv <- st[st$type_i == "A" & st$type_j == "B", ]
  expect_true(nrow(biv) > 0)
  expect_true(all(is.na(biv$theoretical)))
  params_ind <- params
  params_ind$label_mode <- "independent"
  st_ind <- suppressWarnings(CalculateSpatialStats(
    pp, stats = c("L", "K"), cell_names = c("A", "B"),
    r_max = 2, n_r = 5, params = params_ind
  ))
  biv_ind <- st_ind[st_ind$type_i == "A" & st_ind$type_j == "B", ]
  expect_true(all(is.finite(biv_ind$theoretical)))
})

test_that("EstimateSimulationParameters respects the requested edge correction", {
  set.seed(11)
  pp <- spatstat.geom::ppp(
    x = runif(80, 0, 10), y = runif(80, 0, 10),
    window = spatstat.geom::owin(c(0, 10), c(0, 10)),
    marks = factor(sample(c("A", "B"), 80, replace = TRUE))
  )
  est <- EstimateSimulationParameters(
    pp, foreground_types = c("A", "B"), r_max = 2, n_r = 5,
    stat = "K", correction = "isot", use_cpp = FALSE
  )
  direct <- CalculateSpatialStats(
    pp, stats = "K", cell_names = c("A", "B"), r_max = 2, n_r = 5,
    correction_K = "isot"
  )
  expect_equal(est$empirical_stats$value, direct$value, tolerance = 1e-8)
  expect_equal(sum(est$abundances), 1, tolerance = 1e-8)
  expect_true(is.finite(est$min_dist))
  expect_true(is.matrix(est$R))
  # Fully classified abundances (no Background) round-trip on a fresh object
  sim <- CreateSimulationObject(sims = 1, cell_types = 2)
  sim <- GenerateCellTypes(
    sim, lambda = 50, abundances = est$abundances,
    univar_strength = est$univar_strength, cluster_scale = est$cluster_scale,
    shift_mat = est$shift_mat, cell_names = est$cell_names,
    n_grid = 32, seed = 1
  )
  expect_equal(sim@CellTypes@Parameters$label_mode, "independent")
})

test_that("exact K/L references fall back and report theoretical when unavailable", {
  pp <- spatstat.geom::ppp(
    x = c(1, 2), y = c(1, 2),
    window = spatstat.geom::owin(c(0, 10), c(0, 10)),
    marks = factor(c("A", "A"))
  )
  st <- CalculateSpatialStats(
    pp, stats = c("K", "L"), cell_names = "A", r_max = 3, n_r = 4,
    reference = "exact"
  )
  expect_true(all(st$reference_used != "exact"))
  expect_true(all(is.finite(st$csr)))
})

test_that("overwrite and window updates cannot leave stale geometry", {
  sim <- CreateSimulationObject(sims = 1, cell_types = 2)
  sim <- GenerateSpatialPattern(sim, lambda = 20, seed = 1)
  sim <- GenerateCellTypes(
    sim, abundances = c(0.2, 0.1), univar_strength = c(1, 0),
    cluster_scale = c(1, 1), cell_names = c("A", "B"),
    shift_mat = matrix(c(0, 0.8, 0.8, 0), 2, 2),
    n_grid = 32, seed = 1
  )
  expect_error(
    UpdateSimulationWindow(sim, spatstat.geom::owin(c(0, 5), c(0, 5))),
    "Cannot update the window"
  )
  sim2 <- GenerateSpatialPattern(sim, lambda = 30, overwrite = TRUE, seed = 2)
  expect_equal(length(sim2@`Spatial Files`), 0)
  expect_false(length(sim2@CellTypes@Parameters) == 0)
  expect_equal(length(sim2@CellTypes@Parameters$cell_names), 2)
  expect_true(length(sim2@Patterns[[1]]$x) > 0)
  # The default restart workflow must work after overwrite clears downstream state.
  sim2 <- GenerateCellTypes(sim2, lambda = 30, abundances = c(0.2, 0.1), seed = 1)
  expect_true(nrow(sim2@`Spatial Files`[[1]]) > 0)
  expect_true("cell_type" %in% names(sim2@`Spatial Files`[[1]]))
  # A truly empty CellTypes slot (e.g. legacy object) must also fall back safely.
  sim_empty <- CreateSimulationObject(sims = 1, cell_types = 2)
  sim_empty <- GenerateSpatialPattern(sim_empty, lambda = 20, seed = 1)
  sim_empty@CellTypes <- methods::new("CellTypes")
  sim_empty <- GenerateCellTypes(sim_empty, lambda = 20,
    abundances = c(0.2, 0.1), n_grid = 32, seed = 1)
  expect_true(nrow(sim_empty@`Spatial Files`[[1]]) > 0)
  # base_pts creates downstream files without Patterns; overwrite must still guard them.
  sim_bp <- CreateSimulationObject(sims = 1, cell_types = 2)
  base <- data.frame(x = stats::runif(40, 0, 10), y = stats::runif(40, 0, 10))
  sim_bp <- GenerateCellTypes(sim_bp, base_pts = base,
    abundances = c(0.2, 0.1), univar_strength = c(0, 0),
    cluster_scale = c(1, 1), cell_names = c("A", "B"),
    shift_mat = matrix(c(0, -1, -1, 0), 2, 2), n_grid = 32, seed = 1)
  expect_equal(length(sim_bp@Patterns), 0)
  expect_error(GenerateSpatialPattern(sim_bp, lambda = 10), "downstream")
  sim_bp2 <- GenerateSpatialPattern(sim_bp, lambda = 10, overwrite = TRUE, seed = 1)
  expect_equal(length(sim_bp2@`Spatial Files`), 0)
  fresh <- UpdateSimulationWindow(
    CreateSimulationObject(), spatstat.geom::owin(c(0, 5), c(0, 5))
  )
  expect_s4_class(fresh, "SpatSimObj")
})

test_that("stored parameters support theory and independent labels propagate to plots", {
  sim <- CreateSimulationObject(sims = 1, cell_types = 2)
  sim <- GenerateCellTypes(
    sim, abundances = c(0.2, 0.1), univar_strength = c(1.1, 0),
    cluster_scale = c(0.65, 0.65),
    shift_mat = matrix(c(0, 0.8, 0.8, 0), 2, 2),
    cell_names = c("A", "B"), n_grid = 64,
    label_mode = "independent", seed = 1
  )
  expect_true(is.matrix(sim@CellTypes@Parameters$R))
  expect_equal(sim@CellTypes@Parameters$label_mode, "independent")
  direct <- suppressWarnings(CalculateSpatialStats(
    sim@`Spatial Files`, stats = "L", r_max = 2, n_r = 8,
    win = sim@Window, params = sim@CellTypes@Parameters
  ))
  biv <- direct[direct$kind == "Bivariate", ]
  expect_true(nrow(biv) > 0)
  expect_true(all(is.finite(biv$theoretical)))
  p <- suppressWarnings(PlotSimulation(sim, which = 1, what = "L curves",
                                       r_max = 2, n_r = 8))
  expect_true(inherits(p, "ggplot"))
  expect_true(all(is.finite(p$data$theoretical[p$data$kind == "Bivariate"])))
  expect_equal(p$data$plot_y, p$data$diff)
  pk <- suppressWarnings(PlotSimulation(sim, which = 1, what = "K curves",
                                        r_max = 2, n_r = 8))
  expect_equal(pk$data$plot_y, pk$data$diff)
})

test_that("simulation summaries, defaults, and validation are consistent", {
  sim <- CreateSimulationObject(sims = 2, cell_types = 1)
  sim <- GenerateCellTypes(sim, lambda = 20, abundances = 0.2,
    univar_strength = 0, cluster_scale = 1, cell_names = "A",
    n_grid = 32, store_grids = FALSE, seed = 1)
  out <- capture.output(summary(sim))
  expect_true(any(grepl("2 multitype simulations", out)))

  expect_error(CreateSimulationObject(window = "not a window"), "owin")
  obj <- CreateSimulationObject(cell_types = 2)
  expect_named(ExtractParameters(obj), c("Tissue", "Holes", "CellTypes"))
  expect_s4_class(suppressMessages(CalculateDensity(obj)), "SpatSimObj")
  expect_error(PlotSimulation(obj, what = "not a plot"), "Unknown")
})

test_that("miscellaneous contract fixes behave as documented", {
  # Default plot method works
  sim <- CreateSimulationObject(sims = 1, cell_types = 1)
  sim <- GenerateSpatialPattern(sim, lambda = 10, seed = 1)
  expect_true(inherits(plot(sim), "ggplot"))
  # Gridded points respect a circular window
  win <- spatstat.geom::disc(radius = 5, centre = c(5, 5))
  sim_disc <- CreateSimulationObject(window = win, sims = 1, cell_types = 1)
  sim_disc <- GenerateSpatialPattern(sim_disc, lambda = 0.5, gridded = TRUE)
  pts <- sim_disc@Patterns[[1]]
  expect_true(nrow(pts) > 0)
  expect_true(all(spatstat.geom::inside.owin(pts$x, pts$y, win)))
  # Empty Spatial Files and invalid stats produce clear errors
  expect_error(CreateSpatialList(CreateSimulationObject()), "There are no")
  pp <- spatstat.geom::ppp(
    x = c(1, 2, 3), y = c(1, 2, 3),
    window = spatstat.geom::owin(c(0, 10), c(0, 10)),
    marks = factor(c("A", "A", "A"))
  )
  expect_error(CalculateSpatialStats(pp, stats = "notastat"), "`stats`")
  # Multihit random handles cells positive for more than two types
  df <- data.frame(
    `Cell 1 Assignment` = 1L, `Cell 2 Assignment` = 1L,
    `Cell 3 Assignment` = 1L, x = 1, check.names = FALSE
  )
  cols <- c("Cell 1 Assignment", "Cell 2 Assignment", "Cell 3 Assignment")
  out <- scSpatialSIM:::multihit_random(df, cols)
  expect_equal(sum(as.matrix(out[, cols])), 1)
  # Fully classified simulation uses independent labels automatically
  sim_full <- CreateSimulationObject(sims = 1, cell_types = 2)
  expect_message(
    sim_full <- GenerateCellTypes(
      sim_full, abundances = c(0.5, 0.5), univar_strength = c(0, 0),
      cluster_scale = c(1, 1), cell_names = c("A", "B"),
      shift_mat = matrix(c(0, -1, -1, 0), 2, 2),
      n_grid = 32, seed = 1
    ),
    "independent"
  )
  expect_equal(sim_full@CellTypes@Parameters$label_mode, "independent")
  # Absent foreground types are rejected clearly
  expect_error(
    EstimateSimulationParameters(
      pp, foreground_types = c("A", "Missing"), r_max = 2, n_r = 4,
      stat = "L", use_cpp = FALSE
    ),
    "not present in the data"
  )
})
