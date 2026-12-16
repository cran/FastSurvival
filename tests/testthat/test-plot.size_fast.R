test_that("plot.size_fast draws the candidates near the solution with their intervals", {
  cv <- data.frame(value = c(20, 80, 90, 100, 110, 400),
                   events = c(20, 80, 90, 100, 110, 400),
                   power = c(0.2, 0.71, 0.76, 0.81, 0.84, 1),
                   se = c(0.02, 0.03, 0.03, 0.03, 0.03, 0))
  x <- structure(list(solve.for = "events", solution = 100,
                      interval = c(lower = 90, upper = NA), curve = cv, target = "H1",
                      target.power = 0.8, conf.level = 0.9),
                 class = "size_fast")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  v <- withVisible(plot(x))
  expect_false(v$visible)
  d <- v$value
  expect_identical(names(d), c("value", "power", "se", "lower", "upper"))
  # the candidates between half and one and a half times the solution
  expect_equal(d$value, c(80, 90, 100, 110))
  q <- stats::qnorm(0.95)
  expect_equal(d$lower, c(0.71, 0.76, 0.81, 0.84) - q * 0.03)
  expect_equal(d$upper, c(0.71, 0.76, 0.81, 0.84) + q * 0.03)

  # xlim selects the candidates; one without standard error draws no warning
  expect_silent(d2 <- plot(x, xlim = c(300, 500), main = "Far candidate"))
  expect_equal(d2$value, 400)
  expect_equal(c(d2$lower, d2$upper), c(1, 1))
  expect_error(plot(x, xlim = c(1000, 2000)), "No evaluated candidate")

  # fewer than three candidates in the default range: all of them
  x4 <- x
  x4$solution <- 400
  expect_equal(plot(x4)$value, cv$value)

  # the follow-up as the unknown
  x3 <- x
  x3$solve.for <- "followup"
  x3$curve$followup <- c(1, 4, 5, 6, 7, 30)
  x3$solution <- 6
  x3$interval <- c(lower = 5, upper = 7)
  d3 <- plot(x3)
  expect_equal(d3$value, c(4, 5, 6, 7))
  expect_equal(d3$power, c(0.71, 0.76, 0.81, 0.84))
})

test_that("plot.size_fast plots the candidates of size_fast()", {
  gen <- list(nsim = 200, n = c(80, 80), a.time = c(0, 8), a.rate = 20,
              e.median = list(10, 16), seed = 11)
  r <- size_fast(gen, looks = list(fraction = c(0.5, 1)), power = 0.7)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  d <- plot(r)
  expect_true(r$solution %in% d$value)
  i <- match(d$value, r$curve$value)
  expect_false(anyNA(i))
  expect_equal(d$power, r$curve$power[i])
  expect_equal(d$se, r$curve$se[i])
  inside <- d$value >= 0.5 * r$solution & d$value <= 1.5 * r$solution
  expect_true(all(inside) || nrow(d) == nrow(r$curve))
})
