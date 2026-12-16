test_that("spatstat edge-correction aliases are resolved", {
  skip_on_cran()
  set.seed(1)
  win <- spatstat.geom::owin(c(0, 10), c(0, 10))
  pp <- spatstat.geom::ppp(
    stats::runif(60), stats::runif(60), window = win,
    marks = factor(rep(c("A", "B"), each = 30))
  )

  r <- seq(0, 2, length.out = 20)
  L_iso <- compute_all_L(pp, c("A", "B"), r_max = 2, n_r = 20,
                         correction = "isot")
  L_best <- compute_all_L(pp, c("A", "B"), r_max = 2, n_r = 20,
                          correction = "best")
  expect_true(all(is.finite(L_iso$L_minus_r)))
  expect_true(all(is.finite(L_best$L_minus_r)))
  sub_pp <- pp[spatstat.geom::marks(pp) == "A"]
  direct_obj <- spatstat.explore::Lest(sub_pp, r = r, correction = "isot")
  direct <- direct_obj[["iso"]] - direct_obj$r
  expect_equal(L_iso$L_minus_r[L_iso$pair == "A (Univariate)"], direct)

  stats <- suppressWarnings(CalculateSpatialStats(pp, stats = c("K", "G", "L", "pcf"),
    r_max = 2, n_r = 20, correction_K = "isot", correction_G = "best",
    correction_L = "best", correction_pcf = "isot"))
  expect_true(all(is.finite(stats$value[stats$r > 0])))

  est <- EstimateSimulationParameters(pp, stat = "K", correction = "isot",
                                      n_r = 12)
  expect_equal(est$method, "K")
  expect_true(all(is.finite(est$empirical_stats$value[est$empirical_stats$r > 0])))
})
