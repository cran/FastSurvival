test_that("plot.gsbound_fast returns the plotted values on each scale", {
  b <- gsbound_fast(c(0.5, 0.75, 1), futility = "beta", sf.fut = "HSD",
                    param.fut = -2, mean = c(0.8, 1.9, 2.8))
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)

  v <- withVisible(plot(b))
  expect_false(v$visible)
  d <- v$value
  expect_identical(names(d), c("look", "x", "upper", "lower"))
  expect_equal(d$x, b$info.frac)
  expect_equal(d$upper, b$upper)
  expect_equal(d$lower, b$lower)

  dp <- plot(b, scale = "p", main = "Nominal p-values")
  expect_equal(dp$upper, b$nominal.p)
  expect_equal(dp$lower, pnorm(b$lower, lower.tail = FALSE))

  ev <- c(100, 150, 200)
  dh <- plot(b, scale = "hr", events = ev, alloc = c(1, 2))
  expect_equal(dh$x, ev)
  expect_equal(dh$upper, exp(-b$upper / sqrt((1 / 3) * (2 / 3) * ev)))
  expect_true(all(dh$upper < 1))

  # Without futility bounds the lower bound is shown only at the last look
  d0 <- plot(gsbound_fast(c(0.5, 1)))
  expect_identical(is.na(d0$lower), c(TRUE, FALSE))
  # An efficacy bound of Inf (no alpha spent) is not drawn
  du <- plot(gsbound_fast(c(0.5, 1), sf.eff = "user", param.eff = c(0, 1)))
  expect_true(is.na(du$upper[1L]))
})

test_that("plot.gsbound_fast checks its input", {
  b <- gsbound_fast(c(0.5, 1))
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_error(plot(b, scale = "hr"), "'events' must be given")
  expect_error(plot(b, events = 100), "one positive value per look")
  expect_error(plot(b, alloc = 1), "two positive numbers")
})

test_that("plot.gsbound_fast uses the hazard ratios of gsbound_fast() with events", {
  ev <- c(100, 150, 200)
  b <- gsbound_fast(c(0.5, 0.75, 1), futility = "fixed", fut.bound = c(1, 0.9),
                    fut.scale = "hr", events = ev, alloc = c(1, 2))
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  dh <- plot(b, scale = "hr")
  expect_equal(dh$x, ev)
  expect_identical(dh$upper, b$hr.upper)
  expect_identical(dh$lower, b$hr.lower)
  expect_lt(max(abs(dh$lower[1:2] - c(1, 0.9))), 1e-12)
  # events given to plot() are used with the allocation of plot()
  d11 <- plot(b, scale = "hr", events = ev)
  expect_equal(d11$upper, exp(-b$upper / sqrt(0.25 * ev)))
  expect_equal(plot(b)$x, ev)
})

test_that("plot.gsbound_fast shows the bounds at the observed information", {
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  # an interim look past the maximum information spends all of alpha: the
  # final look has the bound Inf, which is not drawn
  b <- gsbound_fast(info = c(200, 400, 450), info.max = 387)
  expect_true(attr(b, "final"))
  d <- plot(b)
  expect_equal(d$x, c(200, 400, 450) / 387)
  expect_equal(d$upper, c(b$upper[1:2], NA))
  # with final = FALSE all the looks are interim looks
  bf <- gsbound_fast(info = c(100, 200), info.max = 400, final = FALSE, futility = "fixed",
                     fut.bound = c(0, 0.5))
  expect_false(attr(bf, "final"))
  df <- plot(bf, scale = "p")
  expect_equal(df$lower, pnorm(c(0, 0.5), lower.tail = FALSE))
  expect_equal(df$upper, bf$nominal.p)
})
