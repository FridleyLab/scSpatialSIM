test_that("MultitypeApp builds a Shiny app object", {
  app <- MultitypeApp()
  expect_s3_class(app, "shiny.appobj")
  presets <- scSpatialSIM:::multitype_app_presets()
  expect_length(presets, 6)
  expect_equal(presets[[5]]$K, 3)
  expect_equal(presets[[6]]$K, 5)
  expect_equal(dim(presets[[6]]$shift), c(5, 5))
})

test_that("multitype_app_simulate returns Monte Carlo and theory L curves", {
  skip_on_cran()
  p <- list(K = 2, W = 10, N = 800, nRep = 2, rMax = 2, seed = 11,
            abund = c(0.15, 0.05), sigma = c(1.1, 0), phi = c(0.65, 0.65),
            shift = matrix(c(0, -1, -1, 0), 2, 2), valid = TRUE, msg = "")
  res <- scSpatialSIM:::multitype_app_simulate(p)
  expect_true(res$ok)
  expect_true(all(c("pair_display", "mean", "sd", "theory") %in% names(res$L)))
  expect_setequal(unique(res$L$pair_display),
                  c("T1 (Univariate)", "T1 vs T2 (Bivariate)", "T2 (Univariate)"))
  expect_true(all(is.finite(res$L$mean)))
  expect_true(all(is.finite(res$L$theory)))
})
