# Expected values: tools/helpers/make_tests_m7c.py (Python, independent of the
# R code; see the header of that file).

test_that("dropout_fast gives the Weibull distribution through two times", {
  x <- dropout_fast(time = c(12, 24), prob = c(0.05, 0.15))
  expect_s3_class(x, "simargs_fast")
  expect_identical(names(x), c("d.dist", "d.shape", "d.scale"))
  expect_identical(x$d.dist, "weibull")
  expect_equal(x$d.shape, 1.6637656281468769, tolerance = 1e-12)
  expect_equal(x$d.scale, 71.53102004002595, tolerance = 1e-12)
  # The cumulative proportions of dropout at the times
  expect_equal(stats::pweibull(c(12, 24), x$d.shape, x$d.scale), c(0.05, 0.15),
               tolerance = 1e-12)
  d <- attr(x, "details")
  expect_identical(names(d), c("time1", "prob1", "time2", "prob2", "shape", "scale",
                               "median"))
  expect_equal(d$median, 57.388274533174723, tolerance = 1e-12)
  # A hazard of dropout that decreases with time (shape below 1)
  y <- dropout_fast(time = c(6, 24), prob = c(0.08, 0.15))
  expect_equal(y$d.shape, 0.48140332543395575, tolerance = 1e-12)
  expect_equal(y$d.scale, 1045.6085033779841, tolerance = 1e-12)
  expect_lt(y$d.shape, 1)
})

test_that("dropout_fast gives the exponential and the piecewise exponential dropout", {
  x <- dropout_fast(time = 12, prob = 0.1, dist = "exponential")
  expect_identical(names(x), "d.hazard")
  expect_equal(x$d.hazard, 0.0087800429714855258, tolerance = 1e-12)
  expect_identical(names(attr(x, "details")), c("time", "prob", "hazard", "median"))
  expect_equal(attr(x, "details")$median, 78.945761747527001, tolerance = 1e-12)
  y <- dropout_fast(time = c(6, 12, 24), prob = c(0.02, 0.05, 0.15),
                    dist = "piecewise")
  expect_identical(names(y), c("d.hazard", "d.time"))
  expect_equal(y$d.hazard, c(0.0033671178862532442, 0.0051817645116718518, 0.0092688029258520301), tolerance = 1e-12)
  expect_identical(y$d.time, c(0, 6, 12, Inf))
  expect_identical(names(attr(y, "details")), c("start", "end", "prob", "hazard"))
  # The hazards of pwexp_fast() with the survival probabilities 1 - prob
  z <- pwexp_fast(c(6, 12, 24), 1 - c(0.02, 0.05, 0.15), prefix = "d")
  expect_identical(y$d.hazard, z$d.hazard)
  # One time: the exponential dropout, without breakpoints
  w <- dropout_fast(time = 12, prob = 0.1, dist = "piecewise")
  expect_identical(names(w), "d.hazard")
  expect_equal(w$d.hazard, 0.008780042971485524, tolerance = 1e-12)
  # No dropout in an interval: a zero hazard
  v <- dropout_fast(time = c(6, 12), prob = c(0, 0.05), dist = "piecewise")
  expect_equal(v$d.hazard, c(0, -log(0.95) / 6), tolerance = 1e-12)
  u <- dropout_fast(time = c(6, 12), prob = c(0.05, 0.05), dist = "piecewise")
  expect_equal(u$d.hazard, c(-log(0.95) / 6, 0), tolerance = 1e-12)
})

test_that("dropout_fast keeps the structure of groups and subgroup cells", {
  x <- dropout_fast(c(12, 24), list(c(0.05, 0.15), c(0.10, 0.20)))
  expect_identical(x$d.dist, "weibull")
  expect_equal(x$d.shape, list(1.6637656281468769, 1.0826378027632051), tolerance = 1e-12)
  expect_equal(x$d.scale, list(71.53102004002595, 95.91892618849505), tolerance = 1e-12)
  expect_identical(attr(x, "details")$group, 1:2)
  expect_false("cell" %in% names(attr(x, "details")))
  y <- dropout_fast(list(c(12, 24), c(6, 24)),
                    list(c(0.05, 0.15), list(c(0.08, 0.15), c(0.05, 0.15))))
  expect_equal(y$d.shape, list(1.6637656281468769, list(0.48140332543395575, 0.83188281407343845)),
               tolerance = 1e-12)
  expect_equal(y$d.scale, list(71.53102004002595, list(1045.6085033779841, 213.19528449860809)),
               tolerance = 1e-12)
  expect_identical(attr(y, "details")$group, c(1L, 2L, 2L))
  expect_identical(attr(y, "details")$cell, c(NA, 1L, 2L))
  e <- dropout_fast(12, list(0.10, 0.05), dist = "exponential")
  expect_equal(e$d.hazard, list(0.0087800429714855258, 0.0042744411989625447), tolerance = 1e-12)
  p <- dropout_fast(list(12, c(6, 12)), list(0.1, c(0.02, 0.05)), dist = "piecewise")
  expect_equal(p$d.hazard, list(0.008780042971485524, c(0.0033671178862532442, 0.0051817645116718518)), tolerance = 1e-12)
  expect_identical(p$d.time, list(c(0, Inf), c(0, 6, Inf)))
})

test_that("dropout_fast gives arguments of simdata_fast()", {
  x <- dropout_fast(c(12, 24), list(c(0.05, 0.15), c(0.10, 0.20)))
  base <- list(nsim = 20, n = c(50, 50), a.time = c(0, 10), a.rate = 10,
               e.median = list(12, 18), seed = 5)
  d1 <- do.call(simdata_fast, c(base, x))
  d2 <- do.call(simdata_fast, c(base, list(d.dist = "weibull", d.shape = x$d.shape,
                                            d.scale = x$d.scale)))
  expect_identical(d1, d2)
  expect_false(inherits(c(base, x), "simargs_fast"))
  y <- dropout_fast(c(6, 12, 24), c(0.02, 0.05, 0.15), dist = "piecewise")
  d3 <- do.call(simdata_fast, c(base, y))
  d4 <- do.call(simdata_fast, c(base, list(d.hazard = y$d.hazard, d.time = y$d.time)))
  expect_identical(d3, d4)
  # The illness-death model
  bi <- list(nsim = 5, n = c(50, 50), a.time = c(0, 10), a.rate = 10,
             h01.median = list(6, 9), h02.median = 30, seed = 6)
  d5 <- do.call(simdata_fast, c(bi, x))
  d6 <- do.call(simdata_fast, c(bi, list(d.dist = "weibull", d.shape = x$d.shape,
                                          d.scale = x$d.scale)))
  expect_identical(d5, d6)
})

test_that("dropout_fast checks its input", {
  expect_error(dropout_fast(12, 0.1), "two values")
  expect_error(dropout_fast(c(12, 24), c(0.1, 0.2), dist = "exponential"), "one value")
  expect_error(dropout_fast(c(12, 24), 0.1, dist = "piecewise"), "same length")
  expect_error(dropout_fast(c(24, 12), c(0.1, 0.2)), "increasing")
  expect_error(dropout_fast(c(0, 12), c(0.1, 0.2)), "positive")
  expect_error(dropout_fast(c(12, 24), c(0.2, 0.1)), "must increase")
  expect_error(dropout_fast(c(12, 24), c(0.1, 0.1)), "must increase")
  expect_error(dropout_fast(c(12, 24), c(0, 0.1)), "in \\(0, 1\\)")
  expect_error(dropout_fast(12, 1, dist = "exponential"), "in \\(0, 1\\)")
  expect_error(dropout_fast(c(6, 12), c(0.1, 0.05), dist = "piecewise"), "must not decrease")
  expect_error(dropout_fast(c(6, 12), c(0.1, 1), dist = "piecewise"), "\\[0, 1\\)")
  expect_error(dropout_fast(c(12, 24), c(0.1, 0.2), dist = "gamma"), "should be one of")
  expect_error(dropout_fast("a", c(0.1, 0.2)), "'time' must be a numeric vector")
  expect_error(dropout_fast(list(c(12, 24), c(12, 24)),
                            list(c(0.1, 0.2), c(0.1, 0.2), c(0.1, 0.2))),
               "same number of groups")
})

test_that("print.simargs_fast prints the arguments of dropout_fast()", {
  x <- dropout_fast(c(12, 24), c(0.05, 0.15))
  out <- capture.output(res <- print(x))
  expect_identical(res, x)
  expect_match(out[1], "from dropout_fast\\(dist = \"weibull\"\\)")
  expect_true(any(grepl('d.dist = "weibull"', out, fixed = TRUE)))
  expect_true(any(grepl("d.shape = 1.664", out, fixed = TRUE)))
  expect_true(any(grepl("d.scale = 71.53", out, fixed = TRUE)))
  expect_true(any(grepl("median", out)))
  y <- dropout_fast(c(12, 24), list(c(0.05, 0.15), c(0.10, 0.20)))
  out <- capture.output(print(y))
  expect_true(any(grepl("d.shape = list(1.664, 1.083)", out,
                         fixed = TRUE)))
})
