app_test_inputs <- function(...) {
  base <- list(
    K = 2, W = 10, shape = "square", N = 600,
    totalMode = "poisson", labelMode = "exclusive", countMode = "pct",
    nRep = 1, rMax = 2, seed = 11, minDist = 0, nGrid = "auto",
    statistic = "L", reference = "theoretical", heatType = 0,
    showBg = TRUE, showTheory = TRUE, showReal = TRUE,
    abund_1 = 10, abund_2 = 5, count_1 = 60, count_2 = 30,
    sigma_1 = 1.1, sigma_2 = 0, phi_1 = 0.65, phi_2 = 0.65,
    shift_1_2 = -1,
    abund_3 = 1, abund_4 = 3, abund_5 = 2,
    count_3 = 35, count_4 = 105, count_5 = 70,
    sigma_3 = 1.2, sigma_4 = 0, sigma_5 = 0,
    phi_3 = 0.65, phi_4 = 0.65, phi_5 = 0.65,
    shift_1_3 = -1, shift_1_4 = -1, shift_1_5 = -1,
    shift_2_3 = -1, shift_2_4 = -1, shift_2_5 = -1,
    shift_3_4 = -1, shift_3_5 = -1, shift_4_5 = -1
  )
  utils::modifyList(base, list(...))
}

test_that("CellTypeApp and compatibility aliases build Shiny apps", {
  app <- CellTypeApp()
  expect_s3_class(app, "shiny.appobj")
  expect_s3_class(MultitypeApp(), "shiny.appobj")
  presets <- scSpatialSIM:::multitype_app_presets()
  expect_length(presets, 6)
  expect_equal(presets[[5]]$K, 3)
  expect_equal(presets[[6]]$K, 5)
  expect_equal(dim(presets[[6]]$shift), c(5, 5))
})

test_that("automatic grid resolution scales with window and smallest phi", {
  expect_equal(scSpatialSIM:::multitype_app_grid(10, c(0.65, 0.65))$n_grid, 64L)
  expect_equal(scSpatialSIM:::multitype_app_grid(100, c(0.65, 0.65))$n_grid, 512L)
  expect_equal(scSpatialSIM:::multitype_app_grid(100, c(5, 5))$n_grid, 64L)
  coarse <- scSpatialSIM:::multitype_app_grid(100, 0.65, requested = "64")
  expect_equal(coarse$n_grid, 64L)
  expect_true(nzchar(coarse$warning))
  capped <- scSpatialSIM:::multitype_app_grid(1000, 0.1, requested = "auto")
  expect_equal(capped$n_grid, 512L)
  expect_true(nzchar(capped$warning))
})

test_that("app parameters support fixed total, exact counts, and independent mode", {
  p <- scSpatialSIM:::multitype_app_prepare_params(app_test_inputs())
  expect_true(p$valid)
  expect_equal(p$n_grid, 64L)
  expect_equal(p$background, 0.85)

  p_count <- scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    countMode = "count", totalMode = "fixed"
  ))
  expect_true(p_count$valid)
  expect_equal(p_count$n_cells, 600)
  expect_equal(p_count$label_counts, c(60L, 30L))
  expect_equal(p_count$background, 510 / 600)

  expect_false(scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    countMode = "count"
  ))$valid)
  expect_false(scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    countMode = "count", totalMode = "fixed", labelMode = "independent"
  ))$valid)

  p_ind <- scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    labelMode = "independent", abund_1 = 50, abund_2 = 50
  ))
  expect_true(p_ind$valid)
  expect_null(p_ind$n_cells)
  expect_equal(p_ind$background, 0)
  expect_false(scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    labelMode = "independent", totalMode = "fixed"
  ))$valid)

  expect_false(scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    abund_1 = 60, abund_2 = 40
  ))$valid)
  expect_true(scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    labelMode = "independent", abund_1 = 60, abund_2 = 40
  ))$valid)

  p_circle <- scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    shape = "circle"
  ))
  expect_true(p_circle$valid)
  expect_equal(p_circle$area, pi * 25, tolerance = 1e-8)
})

test_that("app simulation honours exact counts and independent-Cox labels", {
  p_count <- scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    countMode = "count", totalMode = "fixed", shape = "circle"
  ))
  res <- scSpatialSIM:::multitype_app_simulate(p_count, "K", "exact")
  expect_true(res$ok)
  expect_equal(res$sims[[1]]$n_points, 600)
  tab <- table(res$sims[[1]]$df$cell_type)
  expect_equal(as.integer(tab["Type_1"]), 60L)
  expect_equal(as.integer(tab["Type_2"]), 30L)
  expect_equal(as.integer(tab["Background"]), 510L)
  expect_true(all(spatstat.geom::inside.owin(res$sims[[1]]$df$x,
                                             res$sims[[1]]$df$y, res$win)))
  expect_true(all(res$curves$reference_used == "exact"))
  expect_true(all(c("pair_display", "mean", "sd", "theory") %in% names(res$curves)))

  p_ind <- scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    labelMode = "independent", abund_1 = 50, abund_2 = 50
  ))
  res_ind <- scSpatialSIM:::multitype_app_simulate(p_ind, "G", "exact")
  expect_true(res_ind$ok)
  expect_equal(res_ind$sims[[1]]$cap_fraction, 0)
  expect_true(all(res_ind$sims[[1]]$df$cell_type %in% c("Type_1", "Type_2")))
  expect_true(all(res_ind$curves$reference_used == "exact"))
})

test_that("independent zero-sigma hotspot pairs keep finite theoretical app curves", {
  p_ind <- scSpatialSIM:::multitype_app_prepare_params(app_test_inputs(
    labelMode = "independent", abund_1 = 50, abund_2 = 50,
    sigma_1 = 1.1, sigma_2 = 0, shift_1_2 = 0.8
  ))
  expect_true(p_ind$valid)
  res <- scSpatialSIM:::multitype_app_simulate(p_ind, "L", "theoretical")
  expect_true(res$ok)
  biv <- res$curves[res$curves$kind == "Bivariate", ]
  expect_true(nrow(biv) > 0)
  expect_true(all(is.finite(biv$theory)))
})

test_that("CSV import maps foreground types and chooses a matching label mode", {
  set.seed(31)
  dat <- data.frame(
    x = stats::runif(300), y = stats::runif(300),
    cell_type = sample(c("A", "B", "Background"), 300, TRUE,
                       prob = c(0.2, 0.1, 0.7))
  )
  imp <- scSpatialSIM:::multitype_app_import_data(dat, "test.csv")
  expect_equal(imp$K, 2)
  expect_equal(imp$label_mode, "exclusive")
  expect_equal(imp$cell_names, c("Type_1", "Type_2"))
  expect_true("Background" %in% levels(spatstat.geom::marks(imp$pp)))

  dat_fg <- dat[dat$cell_type != "Background", ]
  dat_fg$cell_type[dat_fg$cell_type == "B"] <- "C"
  imp_fg <- scSpatialSIM:::multitype_app_import_data(dat_fg, "test2.csv")
  expect_equal(imp_fg$label_mode, "independent")
  expect_equal(sum(imp_fg$abund_pct), 100, tolerance = 1e-8)
})

test_that("Shiny server responds to statistic, reference, and count controls", {
  shiny::testServer(multitype_app_server, {
    args <- app_test_inputs()
    do.call(session[["setInputs"]], args)
    session[["flushReact"]]()
    expect_match(output[["LMeta"]], "L\\(r\\)-r \\| theoretical CSR")
    expect_match(output[["patMeta"]], "Realized N")

    session[["setInputs"]](statistic = "G", reference = "exact")
    session[["flushReact"]]()
    expect_match(output[["LMeta"]], "G\\(r\\) \\| exact permutation-free")

    session[["setInputs"]](countMode = "count", totalMode = "fixed")
    session[["flushReact"]]()
    expect_match(output[["LMeta"]], "G\\(r\\)")
    table_html <- output[["abundTable"]]
    expect_match(table_html, "Background")
    expect_match(table_html, "85.00%")
  })
})
