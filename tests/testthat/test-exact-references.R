test_that("exact K reference is the all-cell K statistic", {
  skip_on_cran()
  set.seed(21)
  win <- spatstat.geom::owin(c(0, 1), c(0, 1))
  pp <- spatstat.geom::ppp(
    stats::runif(90), stats::runif(90), window = win,
    marks = factor(sample(c("A", "B", "Background"), 90, TRUE))
  )
  r <- seq(0, min(0.3, 0.25), length.out = 12)
  ref <- scSpatialSIM:::compute_K_all_reference(pp, r, correction = "trans")
  expect_equal(ref, as.numeric(spatstat.explore::Kest(pp, r = r, correction = "trans")[["trans"]]))

  kstats <- CalculateSpatialStats(pp, stats = "K", cell_names = c("A", "B"),
                                  reference = "exact", r_max = 0.3, n_r = 12)
  expect_true(all(kstats$reference_used == "exact"))
  expect_equal(kstats$csr, rep(ref, times = 3L))
  expect_equal(kstats$clustering, kstats$value - kstats$csr)
})

test_that("closed-form exact G reference equals exhaustive permutation mean", {
  skip_on_cran()
  set.seed(22)
  N <- 8
  n <- 4
  x <- stats::runif(N)
  y <- stats::runif(N)
  pp <- spatstat.geom::ppp(x, y, window = spatstat.geom::owin(c(0, 1), c(0, 1)))
  r <- seq(0, 0.6, length.out = 7)
  exact <- scSpatialSIM:::compute_exact_G_reference(pp, r, n)

  combos <- utils::combn(N, n, simplify = FALSE)
  brute <- t(vapply(combos, function(idx) {
    d <- as.matrix(stats::dist(cbind(x[idx], y[idx])))
    diag(d) <- Inf
    nnd <- apply(d, 1, min)
    vapply(r, function(rr) mean(nnd <= rr), numeric(1))
  }, numeric(length(r))))
  expect_equal(as.numeric(exact[1, ]), colMeans(brute), tolerance = 1e-12)
})

test_that("exact bivariate G reference equals exhaustive disjoint-label mean", {
  skip_on_cran()
  set.seed(24)
  N <- 7
  n_i <- 3
  n_j <- 3
  x <- stats::runif(N)
  y <- stats::runif(N)
  pp <- spatstat.geom::ppp(x, y, window = spatstat.geom::owin(c(0, 1), c(0, 1)))
  r <- seq(0, 0.6, length.out = 6)
  exact <- scSpatialSIM:::compute_exact_G_reference(
    pp, r, n_j, cross = TRUE
  )

  combos_i <- utils::combn(N, n_i, simplify = FALSE)
  brute <- list()
  for (ii in combos_i) {
    remaining <- setdiff(seq_len(N), ii)
    combos_j <- utils::combn(remaining, n_j, simplify = FALSE)
    for (jj in combos_j) {
      d <- as.matrix(stats::dist(cbind(x, y)))
      brute[[length(brute) + 1L]] <- vapply(r, function(rr) {
        mean(apply(d[ii, jj, drop = FALSE] <= rr, 1, any))
      }, numeric(1))
    }
  }
  expect_equal(as.numeric(exact[1, ]), colMeans(do.call(rbind, brute)),
               tolerance = 1e-12)
})

test_that("exact statistics expose references and G fallback explicitly", {
  skip_on_cran()
  set.seed(23)
  win <- spatstat.geom::owin(c(0, 1), c(0, 1))
  pp <- spatstat.geom::ppp(
    stats::runif(100), stats::runif(100), window = win,
    marks = factor(sample(c("A", "B", "Background"), 100, TRUE,
                          prob = c(0.2, 0.15, 0.65)))
  )
  st <- CalculateSpatialStats(pp, stats = c("K", "G", "L"),
                              cell_names = c("A", "B"), reference = "exact",
                              r_max = 0.3, n_r = 10)
  k <- st[st$stat == "K", ]
  l <- st[st$stat == "L", ]
  g <- st[st$stat == "G", ]

  expect_true(all(k$reference_used == "exact"))
  expect_true(all(l$reference_used == "exact"))
  expect_equal(l$csr_exact,
               rep(sqrt(pmax(k$csr_exact[1:10], 0) / pi), times = 3L))
  expect_true(all(g$reference_used[g$kind == "Univariate"] == "exact"))
  expect_true(all(g$reference_used[g$kind == "Bivariate"] == "exact"))
  expect_true(all(is.finite(g$csr_exact)))
  expect_equal(g$clustering, g$value - g$csr)

  warns <- character()
  withCallingHandlers(
    CalculateSpatialStats(pp, stats = "pcf", cell_names = c("A", "B"),
                          reference = "exact", r_max = 0.3, n_r = 6),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("not implemented for the pair correlation function", warns)))
})

test_that("exact G requires the raw nearest-neighbour correction", {
  skip_on_cran()
  win <- spatstat.geom::owin(c(0, 1), c(0, 1))
  pp <- spatstat.geom::ppp(
    stats::runif(30), stats::runif(30), window = win,
    marks = factor(sample(c("A", "Background"), 30, TRUE))
  )
  expect_error(
    CalculateSpatialStats(pp, stats = "G", cell_names = "A",
                          correction_G = "rs", reference = "exact"),
    "correction = 'none'"
  )
})
