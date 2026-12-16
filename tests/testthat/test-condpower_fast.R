# Expected values: tools/condpower/test_expected.py (the recursion of
# Armitage, McPherson and Rowe on a fine uniform grid, written independently
# of src/condpower_algo.h, and the normal probability for one later look);
# output in tools/condpower/test_expected_output.txt.

cp_data <- data.frame(
  sim = rep(1:4, each = 3), look = rep(1:3, 4), look.value = rep(c(100, 200, 300), 4),
  n.event = c(100, 200, 300, 100, 200, 300, 103, 201, 300, 100, 200, 300),
  logrank.z = c(-1.2, -1.8, -2.3, 0.3, -0.5, -0.9, -2.0, -2.2, -2.6, -4.5, -5.0, -5.5))
cp_bounds <- data.frame(upper = c(3.7, 2.5, 2.0), lower = c(-0.2, 0.6, 2.0))

test_that("condpower_fast matches the independent recursion with two later looks", {
  ex <- list(trend = list(c(0.5421632708488184, 0.0009211352216880246, 0.9621912943732831), c(0.5445981182891433, 0.0010236675730407254, 0.9623497360434177)),
             hr = list(c(0.6703475518880743, 0.2476887182331486, 0.8501720726030564), c(0.6728184542588483, 0.26551129501590737, 0.8505087809537937)),
             null = list(c(0.05765793191116736, 0.003535206036241007, 0.1735807716949125), c(0.05810402045017349, 0.003912308556460074, 0.17377412630468064)))
  for (u in names(ex)) {
    hr <- if (u == "hr") 0.75 else NULL
    x <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, under = u, hr = hr, r = 48L)
    expect_lt(max(abs(x$cond.power[1:3] - ex[[u]][[1]])), 1e-8, label = u)
    expect_lt(max(abs(x$cond.power.nonbinding[1:3] - ex[[u]][[2]])), 1e-8, label = u)
    expect_true(is.na(x$cond.power[4]) && is.na(x$cond.power.nonbinding[4]))
    x18 <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, under = u, hr = hr)
    expect_lt(max(abs(x18$cond.power[1:3] - ex[[u]][[1]])), 1e-6, label = u)
    expect_lt(max(abs(x18$cond.power.nonbinding[1:3] - ex[[u]][[2]])), 1e-6, label = u)
  }
  expect_identical(x$crossed, c("none", "futility", "none", "efficacy"))
  expect_equal(x$z, c(1.2, -0.3, 2.0, 4.5))
  expect_equal(x$events, c(100, 100, 103, 100))
  expect_identical(attr(x, "look"), 1L)
  expect_identical(attr(x, "under"), "null")
})

test_that("condpower_fast gives the hazard ratio of the trend and uses the allocation", {
  x <- condpower_fast(cp_data, look = 1, bounds = cp_bounds)
  expect_lt(max(abs(x$hr - c(0.7866278610665534, 1.0618365465453596, 0.6742652420631974, 0.4065696597405991))), 1e-12)
  y <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, under = "hr", hr = 0.75,
                      alloc = c(2, 1), r = 48L)
  expect_lt(max(abs(y$cond.power[1:3] - c(0.6275116133682013, 0.21293791936933504, 0.8220191007796227))), 1e-8)
  expect_lt(max(abs(y$cond.power.nonbinding[1:3] - c(0.6299993974758457, 0.22881607239612514, 0.8223806572587358))), 1e-8)
  expect_equal(y$hr, rep(0.75, 4))
  expect_true(all(is.na(condpower_fast(cp_data, 1, cp_bounds, under = "null")$hr)))
})

test_that("condpower_fast agrees with the ported .cond_probs() of DesignComplexSurvival", {
  # Independent increments: the Miwa integration of .cond_probs() and the grid
  # of condpower_fast() (r = 48) agree within 1e-8; trials 1 and 2 have 100
  # events at look 1
  d <- c(100, 200, 300)
  corr <- sqrt(outer(d, d, pmin) / outer(d, d, pmax))
  x <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, r = 48L)
  xn <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, under = "null", r = 48L)
  for (i in 1:2) {
    z <- x$z[i]
    ref <- .cond_probs(z * sqrt(d / d[1]), corr, 1L, z, cp_bounds$lower, cp_bounds$upper)
    expect_lt(abs(x$cond.power[i] - ref$cond.power), 1e-8)
    expect_lt(abs(x$cond.power.nonbinding[i] - ref$cond.power.nonbinding), 1e-8)
    ref0 <- .cond_probs(rep(0, 3), corr, 1L, z, cp_bounds$lower, cp_bounds$upper)
    expect_lt(abs(xn$cond.power[i] - ref0$cond.power), 1e-8)
  }
  # under = "mean" uses .cond_probs() itself
  m <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, under = "mean",
                      mean = rep(0, 3), sigma = corr)
  for (i in 1:3) {
    ref0 <- .cond_probs(rep(0, 3), corr, 1L, m$z[i], cp_bounds$lower, cp_bounds$upper)
    expect_identical(m$cond.power[i], ref0$cond.power)
    expect_identical(m$cond.power.nonbinding[i], ref0$cond.power.nonbinding)
  }
  expect_true(is.na(m$cond.power[4]))
  expect_lt(max(abs(m$cond.power[1:2] - xn$cond.power[1:2])), 1e-6)
})

test_that("condpower_fast with one later look is a normal probability", {
  x <- condpower_fast(cp_data, look = 2, bounds = cp_bounds)
  expect_lt(max(abs(x$cond.power[1:3] - c(0.638433600494828, 0.008120783970204517, 0.8843818745260287))), 1e-12)
  expect_identical(x$cond.power, x$cond.power.nonbinding)
  expect_identical(x$crossed, c("none", "futility", "none", "efficacy"))
  expect_equal(x$events, c(200, 200, 201, 200))
})

test_that("condpower_fast takes the events of the later looks from 'events'", {
  x <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, events = c(210, 320),
                      r = 48L)
  expect_lt(max(abs(x$cond.power[1:3] - c(0.5740354128092288, 0.0010104284851943533, 0.9702232690015755))), 1e-8)
  expect_lt(max(abs(x$cond.power.nonbinding[1:3] - c(0.5768553191444734, 0.0011222288840310281, 0.9703997916316467))), 1e-8)
  xm <- condpower_fast(cp_data, look = 1, bounds = cp_bounds, r = 48L,
                       events = matrix(c(210, 320), 4, 2, byrow = TRUE))
  expect_identical(xm, x)
  expect_warning(w <- condpower_fast(cp_data, look = 1, bounds = cp_bounds,
                                     events = matrix(c(210, 320, 100, 320, 210, 320,
                                                       210, 320), 4, 2, byrow = TRUE)),
                 "For 1 simulated trials")
  expect_true(is.na(w$cond.power[2]) && !is.na(w$cond.power[1]))
})

test_that("condpower_fast handles the direction and missing statistics", {
  up <- cp_data
  up$logrank.z <- -up$logrank.z
  expect_identical(condpower_fast(up, 1, cp_bounds, direction = "upper"),
                   condpower_fast(cp_data, 1, cp_bounds))
  na <- cp_data
  na$logrank.z[na$sim == 1 & na$look == 1] <- NA
  x <- condpower_fast(na, 1, cp_bounds)
  expect_true(is.na(x$cond.power[1]) && is.na(x$z[1]))
  expect_identical(x$cond.power[2:3], condpower_fast(cp_data, 1, cp_bounds)$cond.power[2:3])
})

test_that("condpower_fast checks its inputs", {
  expect_error(condpower_fast(cp_data, 3, cp_bounds), "'look' must be an interim look")
  expect_error(condpower_fast(cp_data, 1, data.frame(upper = 1:3)), "'bounds' must be")
  expect_error(condpower_fast(cp_data, 1, cp_bounds[1, ]), "at least two looks")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, under = "hr"), "'hr' must be")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, hr = 0.7), "used only with")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, under = "mean"), "'mean' must be")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, under = "mean", mean = rep(0, 3),
                              sigma = diag(2)), "'sigma' must be")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, mean = rep(0, 3)), "used only with")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, under = "mean", mean = rep(0, 3),
                              sigma = diag(3), events = c(200, 300)), "not used with")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, events = 200), "one value per later")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, events = matrix(1, 3, 2)),
               "one row per simulated")
  expect_error(condpower_fast(cp_data[, -4], 1, cp_bounds), "'n.event'")
  expect_error(condpower_fast(cp_data[, -3], 1, cp_bounds), "no column 'look.value'")
  expect_error(condpower_fast(cp_data[cp_data$look < 3, ], 1, cp_bounds),
               "must hold the looks after")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, r = 1), "'r' must be")
  expect_error(condpower_fast(cp_data, 1, cp_bounds, alloc = c(1, 0)), "'alloc' must")
  expect_error(condpower_fast(rbind(cp_data, cp_data), 1, cp_bounds), "at most one row")
  expect_error(condpower_fast(cbind(cp_data, population = rep(c("A", "B"), 6)), 1,
                              cp_bounds), "one population")
})

test_that("condpower_fast matches the independent recursion with three later looks", {
  # Expected values: tools/condpower/test_expected_three_later.py (recursion on
  # the score scale with scipy.integrate.quad, independent of the grid of the
  # C++ code)
  cp4_data <- data.frame(
    sim = rep(1:2, each = 4), look = rep(1:4, 2),
    look.value = rep(c(100, 200, 300, 400), 2), n.event = rep(c(100, 200, 300, 400), 2),
    logrank.z = c(-1.2, NA, NA, NA, -0.4, NA, NA, NA))
  cp4_bounds <- data.frame(upper = c(3.5, 2.8, 2.4, 2.0), lower = c(-0.5, 0.2, 0.8, 2.0))
  ex <- list(trend = list(c(0.6840704117603122, 0.08259375971585697),
                          c(0.6879174034652143, 0.08607494181911925)),
             hr = list(c(0.8126488309319841, 0.6498339307367568),
                       c(0.816030162293508, 0.664781836465288)),
             null = list(c(0.05825160171205758, 0.019162381562589044),
                         c(0.058926996203305146, 0.020053042904064518)))
  for (u in names(ex)) {
    hr <- if (u == "hr") 0.75 else NULL
    x <- condpower_fast(cp4_data, look = 1, bounds = cp4_bounds, under = u, hr = hr,
                        r = 48L)
    expect_lt(max(abs(x$cond.power - ex[[u]][[1]])), 1e-8, label = u)
    expect_lt(max(abs(x$cond.power.nonbinding - ex[[u]][[2]])), 1e-8, label = u)
    x18 <- condpower_fast(cp4_data, look = 1, bounds = cp4_bounds, under = u, hr = hr)
    expect_lt(max(abs(x18$cond.power - ex[[u]][[1]])), 1e-6, label = u)
    expect_lt(max(abs(x18$cond.power.nonbinding - ex[[u]][[2]])), 1e-6, label = u)
  }
})

test_that("condpower_fast asks for events when the looks are at calendar times", {
  d <- simdata_fast(nsim = 100, n = c(60, 60), a.time = c(0, 12), a.rate = 10,
                    e.median = list(12, 12), seed = 3)
  r <- analysis_fast(d, control = 1, time.looks = c(9, 30))
  expect_error(condpower_fast(r, look = 1, bounds = gsbound_fast(c(0.3, 1))),
               "'events' must be given: the looks of 'data' are at calendar times")
})
