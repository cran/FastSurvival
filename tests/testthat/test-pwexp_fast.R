# Expected values: tools/helpers/make_tests_m7a.py (Python, independent of the
# R code; see the header of that file).

test_that("pwexp_fast gives the hazards of the survival probabilities", {
  x <- pwexp_fast(c(0.4, 1.2, 4, 5.5, 9), c(0.9, 0.75, 0.64, 0.42, 0.28))
  expect_s3_class(x, "simargs_fast")
  expect_identical(names(x), c("e.hazard", "e.time"))
  expect_equal(x$e.hazard, c(0.26340128914456568, 0.22790194599244329, 0.056644653634513778, 0.28080897671753574, 0.1158471737451898), tolerance = 1e-12)
  expect_identical(x$e.time, c(0, 0.4, 1.2, 4, 5.5, Inf))
  # the survival function of the hazards at the times
  s <- exp(-cumsum(x$e.hazard * diff(c(0, 0.4, 1.2, 4, 5.5, 9))))
  expect_equal(s, c(0.9, 0.75, 0.64, 0.42, 0.28), tolerance = 1e-12)
  d <- attr(x, "details")
  expect_identical(names(d), c("start", "end", "surv", "hazard"))
  y <- pwexp_fast(c(3, 6), c(0.9, 0.9), prefix = "d")
  expect_identical(names(y), c("d.hazard", "d.time"))
  expect_equal(y$d.hazard, c(0.035120171885942096, -0), tolerance = 1e-12)
  z <- pwexp_fast(12, 0.5)
  expect_identical(names(z), "e.hazard")
  expect_equal(z$e.hazard, log(2) / 12)
})

test_that("pwexp_fast keeps the structure of groups", {
  x <- pwexp_fast(c(6, 12), list(c(0.8, 0.5), c(0.85, 0.6)))
  expect_equal(x$e.hazard[[1]], c(0.037190591885701618, 0.078333938207622592), tolerance = 1e-12)
  expect_equal(x$e.hazard[[2]], c(0.027086488249629156, 0.058051115711369304), tolerance = 1e-12)
  expect_identical(x$e.time, list(c(0, 6, Inf), c(0, 6, Inf)))
  expect_identical(attr(x, "details")$group, c(1L, 1L, 2L, 2L))
  y <- pwexp_fast(list(12, c(6, 12)), list(0.5, c(0.85, 0.6)), prefix = "h01")
  expect_identical(names(y), c("h01.hazard", "h01.time"))
  expect_identical(y$h01.time[[1]], c(0, Inf))
})

test_that("pwexp_fast gives arguments of simdata_fast()", {
  x <- pwexp_fast(c(6, 12), list(c(0.8, 0.5), c(0.85, 0.6)))
  base <- list(nsim = 20, n = c(50, 50), a.time = c(0, 10), a.rate = 10, seed = 3)
  d1 <- do.call(simdata_fast, c(base, x))
  d2 <- do.call(simdata_fast, c(base, list(e.hazard = x$e.hazard, e.time = x$e.time)))
  expect_identical(d1, d2)
})

test_that("pwexp_fast checks its input", {
  expect_error(pwexp_fast(c(1, 2), 0.5), "same length")
  expect_error(pwexp_fast(c(2, 1), c(0.8, 0.5)), "increasing")
  expect_error(pwexp_fast(c(0, 1), c(0.8, 0.5)), "positive")
  expect_error(pwexp_fast(c(1, 2), c(0.5, 0.8)), "must not increase")
  expect_error(pwexp_fast(c(1, 2), c(0.5, 0)), "must not increase")
  expect_error(pwexp_fast(1, 0.5, prefix = "x"), "prefix")
  expect_error(pwexp_fast(list(1, 2, 3), list(0.5, 0.4)), "same number of groups")
})
