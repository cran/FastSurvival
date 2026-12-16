# Expected values: tools/helpers/make_tests_m7d.py (Python, independent of the
# R code; see the header of that file).

test_that("pfsos_fast gives the Gumbel copula from Kendall's tau", {
  x <- pfsos_fast(4, 12, model = "gumbel", tau = 0.6)
  expect_s3_class(x, "simargs_fast")
  expect_identical(names(x), c("h01.hazard", "h02.hazard", "gumbel.theta"))
  expect_equal(x$h01.hazard, 0.16712662135719777, tolerance = 1e-10)
  expect_equal(x$h02.hazard, 0.057762265046662105, tolerance = 1e-12)
  expect_equal(x$gumbel.theta, 2.3002764819337189, tolerance = 1e-10)
  d <- attr(x, "details")
  expect_identical(names(d), c("median.pfs", "median.os", "tau", "theta", "h01",
                               "h02", "prob.progression"))
  expect_equal(d$prob.progression, 0.9201105927734875, tolerance = 1e-10)
  expect_equal(d$tau, 0.6)
  y <- pfsos_fast(6, 16, model = "gumbel", tau = 0.59999999999999998)
  expect_equal(y$gumbel.theta, 2.2153872875344303, tolerance = 1e-10)
  expect_equal(y$h01.hazard, 0.10939076985361237, tolerance = 1e-10)
  expect_equal(attr(y, "details")$prob.progression, 0.88615491501377197,
               tolerance = 1e-10)
  y <- pfsos_fast(6, 16, model = "gumbel", tau = 0.90000000000000002)
  expect_equal(y$gumbel.theta, 9.9994497664601631, tolerance = 1e-10)
  expect_equal(y$h01.hazard, 0.11552389438789468, tolerance = 1e-10)
  expect_equal(attr(y, "details")$prob.progression, 0.999944976646016,
               tolerance = 1e-10)
  y <- pfsos_fast(6, 16, model = "gumbel", tau = 0.5)
  expect_equal(y$gumbel.theta, 1.5720621938714037, tolerance = 1e-10)
  expect_equal(y$h01.hazard, 0.099120315129141601, tolerance = 1e-10)
  expect_equal(attr(y, "details")$prob.progression, 0.78603109693570183,
               tolerance = 1e-10)
  # tau = median.pfs / median.os: independent latent times, as "fleischer"
  z <- pfsos_fast(4, 12, model = "gumbel", tau = 4 / 12)
  expect_identical(z$gumbel.theta, 1)
  expect_equal(z$h01.hazard, 0.11552453009332422, tolerance = 1e-12)
  expect_equal(z$h01.hazard, pfsos_fast(4, 12)$h01.hazard, tolerance = 1e-14)
})

test_that("pfsos_fast(model = \"gumbel\") keeps the structure of groups and subgroup cells", {
  x <- pfsos_fast(c(4, 6), c(12, 16), model = "gumbel", tau = list(0.6, list(0.5, 0.9)))
  expect_equal(x$gumbel.theta, list(2.3002764819337189, list(1.5720621938714037, 9.9994497664601631)),
               tolerance = 1e-10)
  expect_equal(x$h01.hazard, list(0.16712662135719777, list(0.099120315129141601, 0.11552389438789468)),
               tolerance = 1e-10)
  expect_equal(x$h02.hazard, list(0.057762265046662105, list(0.04332169878499658, 0.04332169878499658)),
               tolerance = 1e-12)
  d <- attr(x, "details")
  expect_identical(d$group, c(1L, 2L, 2L))
  expect_identical(d$cell, c(NA, 1L, 2L))
  expect_equal(d$tau, c(0.6, 0.5, 0.9))
})

test_that("pfsos_fast(model = \"gumbel\") gives arguments of simdata_fast()", {
  x <- pfsos_fast(c(4, 6), c(12, 16), model = "gumbel", tau = 0.6)
  base <- list(nsim = 5, n = c(50, 50), a.time = c(0, 10), a.rate = 10,
               seed = 7)
  d1 <- do.call(simdata_fast, c(base, x))
  d2 <- do.call(simdata_fast, c(base, list(h01.hazard = x$h01.hazard,
                                           h02.hazard = x$h02.hazard,
                                           gumbel.theta = x$gumbel.theta)))
  expect_identical(d1, d2)
  expect_true(all(d1$e1_surv_time <= d1$e2_surv_time))
})

test_that("pfsos_fast(model = \"gumbel\") checks its input", {
  expect_error(pfsos_fast(4, 12, model = "gumbel"), "Give 'tau'", fixed = TRUE)
  expect_error(pfsos_fast(4, 12, tau = 0.5), "'tau' is used only with model",
               fixed = TRUE)
  expect_error(pfsos_fast(4, 12, model = "markov", h12 = 0.1, tau = 0.5),
               "'tau' is used only with model", fixed = TRUE)
  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = 0.5, corr = 0.5),
               "'corr' and 'h12' are used only", fixed = TRUE)
  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = 0.3),
               "'tau' must be in", fixed = TRUE)
  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = 1),
               "'tau' must be in", fixed = TRUE)
  expect_error(pfsos_fast(4, 12, model = "gumbel", tau = NA_real_),
               "tau")
  expect_error(pfsos_fast(6, 6, model = "gumbel", tau = 0.9),
               "must be larger than 'median.pfs'", fixed = TRUE)
})

test_that("print.simargs_fast prints the arguments of pfsos_fast(model = \"gumbel\")", {
  x <- pfsos_fast(4, 12, model = "gumbel", tau = 0.6)
  out <- capture.output(res <- print(x))
  expect_identical(res, x)
  expect_true(grepl('from pfsos_fast(model = "gumbel")', out[1], fixed = TRUE))
  expect_true(any(grepl("gumbel.theta = 2.3", out, fixed = TRUE)))
  expect_true(any(grepl("h01.hazard = 0.1671", out, fixed = TRUE)))
})
