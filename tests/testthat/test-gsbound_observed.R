# Expected values: tools/helpers/make_tests_m7e.py (Python: the recursion on
# a fine uniform grid of tools/gsbound/gsbound_reference.py, independent of
# the R and C++ code; see the header of that file).

expect_bounds <- function(b, expected, tol) {
  expect_identical(is.finite(b), is.finite(expected))
  f <- is.finite(expected)
  expect_lt(max(abs(b[f] - expected[f]), 0), tol)
}

test_that("gsbound_fast computes the bounds at the observed information", {
  b <- gsbound_fast(info = c(205, 285, 393), info.max = 387)
  expect_s3_class(b, "gsbound_fast")
  expect_identical(names(b), c("look", "info", "info.frac", "alpha.spent", "beta.spent",
                              "upper", "lower", "nominal.p"))
  expect_equal(b$info, c(205, 285, 393))
  expect_equal(b$info.frac, c(205, 285, 393) / 387)
  expect_identical(attr(b, "info.max"), 387)
  expect_equal(b$alpha.spent, c(0.0020725835882610491, 0.0090046284229713877, 0.025000000000000001), tolerance = 1e-12)
  expect_bounds(b$upper, c(2.8668978996942918, 2.392987497176128, 2.0136864003591848), 1e-6)
  expect_equal(b$lower, c(-Inf, -Inf, b$upper[3]))
  # over-running at an interim look
  b <- gsbound_fast(info = c(200, 400, 450), info.max = 387)
  expect_equal(b$alpha.spent, c(0.0018215258539482154, 0.025000000000000001, 0.025000000000000001), tolerance = 1e-12)
  expect_bounds(b$upper, c(2.9075216114580185, 1.9709074931887542, Inf), 1e-6)
  expect_identical(b$nominal.p[3], 0)
  expect_equal(b$info.frac, c(200, 400, 450) / 387)
  # under-running at the final look
  b <- gsbound_fast(info = c(100, 200, 300), info.max = 400)
  expect_equal(b$alpha.spent, c(7.36680843586949e-06, 0.0015253227579889112, 0.025000000000000001), tolerance = 1e-12)
  expect_bounds(b$upper, c(4.3326336460516117, 2.963131597679701, 1.9634023875635727), 1e-6)
  # Pocock
  b <- gsbound_fast(info = c(80, 170, 260, 330), info.max = 300, sf.eff = "Pocock")
  expect_equal(b$alpha.spent, c(0.009430215474162609, 0.01699766063593754, 0.022798809215910681, 0.025000000000000001), tolerance = 1e-12)
  expect_bounds(b$upper, c(2.3482781499984537, 2.3255492912680675, 2.3204292388373062, 2.4710104127842976), 1e-6)
  # HSD -2
  b <- gsbound_fast(info = c(80, 170, 260, 330), info.max = 300, sf.eff = "HSD", param.eff = -2)
  expect_equal(b$alpha.spent, c(0.0027570773147565742, 0.0082406248267807673, 0.018232299841274655, 0.025000000000000001), tolerance = 1e-12)
  expect_bounds(b$upper, c(2.7753546189694434, 2.4937538861907806, 2.2072032997790179, 2.1741807578406775), 1e-6)
  # power 3
  b <- gsbound_fast(info = c(80, 170, 260, 330), info.max = 300, sf.eff = "power", param.eff = 3)
  expect_equal(b$alpha.spent, c(0.00047407407407407408, 0.0045490740740740734, 0.016274074074074076, 0.025000000000000001), tolerance = 1e-12)
  expect_bounds(b$upper, c(3.305477208991968, 2.6302804596187555, 2.185969857987395, 2.1060599533292894), 1e-6)
  # the last given look is an interim look
  b <- gsbound_fast(info = c(100, 200), info.max = 400, final = FALSE)
  expect_equal(b$alpha.spent, c(7.36680843586949e-06, 0.0015253227579889112), tolerance = 1e-12)
  expect_bounds(b$upper, c(4.3326336460516117, 2.963131597679701), 1e-6)
  expect_identical(b$lower, c(-Inf, -Inf))
  # user: cumulative proportions of alpha at the looks
  b <- gsbound_fast(info = c(100, 200, 300), sf.eff = "user",
                    param.eff = c(0.1, 0.4, 1))
  expect_bounds(b$upper, c(2.8070337683438042, 2.3872808066503817, 2.0453308144545908), 1e-6)
  expect_equal(b$info.frac, c(1, 2, 3) / 3)
})

test_that("gsbound_fast with info equals the planned bounds at the planned information", {
  b1 <- gsbound_fast(info = c(100, 200, 300), info.max = 300)
  b2 <- gsbound_fast(info.frac = c(1, 2, 3) / 3)
  # with info the efficacy bounds come from the C++ integration, with
  # info.frac from the probabilities of mvtnorm
  expect_equal(b1$upper, b2$upper, tolerance = 1e-6)
  expect_equal(b1$alpha.spent, b2$alpha.spent, tolerance = 1e-14)
  b3 <- gsbound_fast(info = c(100, 200, 300), info.max = 300, futility = "fixed",
                     fut.bound = c(0, 1), events = c(100, 200, 300))
  b4 <- gsbound_fast(info.frac = c(1, 2, 3) / 3, futility = "fixed", fut.bound = c(0, 1),
                     events = c(100, 200, 300))
  expect_equal(b3$hr.upper, b4$hr.upper, tolerance = 1e-6)
  expect_equal(b3$lower, b4$lower)
  b5 <- gsbound_fast(info = c(100, 200), info.max = 300, final = FALSE,
                     futility = "fixed", fut.bound = c(0, 1))
  expect_equal(b5$lower, c(0, 1))
  expect_equal(b5$upper, b3$upper[1:2], tolerance = 1e-10)
})

test_that("gsbound_fast with info is accurate at close looks", {
  # Looks one event apart (P80 of the eighth independent review): the
  # expected values are those of mvtnorm::Miwa() with 4096 grid points,
  # which the probability of look 2 (GenzBretz and integrate()) confirms.
  b <- gsbound_fast(info = c(135, 136, 137), info.max = 590)
  expect_bounds(b$upper, c(4.5417560, 4.5750715, 1.9599640), 1e-5)
  expect_equal(b$nominal.p, stats::pnorm(b$upper, lower.tail = FALSE))
  expect_identical(b$upper,
                   gsbound_core(rbind(c(135, 136, 137)), rbind(b$alpha.spent), 48L)[1, ])
  # binding futility bounds keep the computation of mvtnorm
  bb <- gsbound_fast(info = c(100, 200, 300), info.max = 300, futility = "fixed",
                     fut.bound = c(0, 1), binding = TRUE)
  bf <- gsbound_fast(info.frac = c(1, 2, 3) / 3, futility = "fixed", fut.bound = c(0, 1),
                     binding = TRUE)
  expect_equal(bb$upper, bf$upper, tolerance = 1e-10)
})

test_that("gsbound_fast checks the arguments of the observed information", {
  expect_error(gsbound_fast(info.frac = c(0.5, 1), info = c(100, 200), info.max = 200),
               "either 'info.frac' or 'info'", fixed = TRUE)
  expect_error(gsbound_fast(), "Give 'info.frac'", fixed = TRUE)
  expect_error(gsbound_fast(info.frac = c(0.5, 1), info.max = 200),
               "used only with 'info'", fixed = TRUE)
  expect_error(gsbound_fast(info.frac = c(0.5, 1), final = FALSE),
               "used only with 'info'", fixed = TRUE)
  expect_error(gsbound_fast(info = c(200, 100), info.max = 200),
               "strictly increasing", fixed = TRUE)
  expect_error(gsbound_fast(info = c(0, 100), info.max = 200),
               "positive", fixed = TRUE)
  expect_error(gsbound_fast(info = c(100, 200)), "'info.max' must be a positive number",
               fixed = TRUE)
  expect_error(gsbound_fast(info = c(100, 200), info.max = 200, futility = "beta",
                          mean = c(1, 2)), "not available with 'info'", fixed = TRUE)
  expect_error(gsbound_fast(info = c(100, 200), info.max = 200, corr = diag(2)),
               "do not give it", fixed = TRUE)
  expect_error(gsbound_fast(info = c(100, 200), sf.eff = "user", param.eff = c(0.3, 0.9)),
               "must end at 1", fixed = TRUE)
  expect_error(gsbound_fast(info = c(100, 200), info.max = 200, final = NA),
               "TRUE or FALSE", fixed = TRUE)
})

test_that("the C++ bounds at the observed information agree with the reference", {
  core <- gsbound_core
  # same information at look 2
  info <- c(100, 100, 250)
  acum <- c(0.01, 0.02, 0.025000000000000001)
  expected <- c(2.3263478740408412, 2.0537489106318239, 2.4249884655965817)
  for (r in c(18L, 48L)) {
    got <- core(matrix(info, 1), matrix(acum, 1), r)[1, ]
    expect_identical(is.finite(got), is.finite(expected))
    f <- is.finite(expected)
    tol <- if (r == 18L) ifelse(expected[f] >= 4.5, 1e-3, 1e-4) else
      ifelse(expected[f] >= 4.5, 3e-4, 1e-5)
    expect_true(all(abs(got[f] - expected[f]) < tol))
  }
  # no data at look 1
  info <- c(0, 150, 300)
  acum <- c(0, 0.0015253227579889112, 0.025000000000000001)
  expected <- c(Inf, 2.9625880427275666, 1.9685956406374276)
  for (r in c(18L, 48L)) {
    got <- core(matrix(info, 1), matrix(acum, 1), r)[1, ]
    expect_identical(is.finite(got), is.finite(expected))
    f <- is.finite(expected)
    tol <- if (r == 18L) ifelse(expected[f] >= 4.5, 1e-3, 1e-4) else
      ifelse(expected[f] >= 4.5, 3e-4, 1e-5)
    expect_true(all(abs(got[f] - expected[f]) < tol))
  }
  # five looks
  info <- c(60, 120, 180, 240, 300)
  acum <- c(5.3887126290587493e-07, 0.00039415175669118635, 0.003808063310989328, 0.012211790346448084, 0.025000000000000001)
  expected <- c(4.8768849487907628, 3.3570119215746055, 2.6802800645452982, 2.2898167677144858, 2.0310320434951685)
  for (r in c(18L, 48L)) {
    got <- core(matrix(info, 1), matrix(acum, 1), r)[1, ]
    expect_identical(is.finite(got), is.finite(expected))
    f <- is.finite(expected)
    tol <- if (r == 18L) ifelse(expected[f] >= 4.5, 1e-3, 1e-4) else
      ifelse(expected[f] >= 4.5, 3e-4, 1e-5)
    expect_true(all(abs(got[f] - expected[f]) < tol))
  }
  # small increases
  info <- c(200, 204, 208, 300)
  acum <- c(0.0060483891299076371, 0.0065657979467234565, 0.0071059536863532589, 0.025000000000000001)
  expected <- c(2.5093085104376502, 2.564698822286974, 2.5638874915332308, 2.0005945547650201)
  for (r in c(18L, 48L)) {
    got <- core(matrix(info, 1), matrix(acum, 1), r)[1, ]
    expect_identical(is.finite(got), is.finite(expected))
    f <- is.finite(expected)
    tol <- if (r == 18L) ifelse(expected[f] >= 4.5, 1e-3, 1e-4) else
      ifelse(expected[f] >= 4.5, 3e-4, 1e-5)
    expect_true(all(abs(got[f] - expected[f]) < tol))
  }
  # six looks with the same information and small increases
  info <- c(50, 50, 52, 100, 150, 151)
  acum <- c(0.0001035057181471542, 0.0001035057181471542, 0.00014075758215521375, 0.0060483891299076371, 0.025000000000000001, 0.025000000000000001)
  expected <- c(3.7103028732623704, Inf, 3.6898261025514949, 2.5122482526784711, 1.9931101705280778, Inf)
  for (r in c(18L, 48L)) {
    got <- core(matrix(info, 1), matrix(acum, 1), r)[1, ]
    expect_identical(is.finite(got), is.finite(expected))
    f <- is.finite(expected)
    tol <- if (r == 18L) ifelse(expected[f] >= 4.5, 1e-3, 1e-4) else
      ifelse(expected[f] >= 4.5, 3e-4, 1e-5)
    expect_true(all(abs(got[f] - expected[f]) < tol))
  }
  # last look not reached
  info <- c(100, 200, NA)
  acum <- c(0.0001035057181471542, 0.0060483891299076371, 0.025000000000000001)
  expected <- c(3.7103028732623708, 2.5114274812693749, Inf)
  for (r in c(18L, 48L)) {
    got <- core(matrix(info, 1), matrix(acum, 1), r)[1, ]
    expect_identical(is.finite(got), is.finite(expected))
    f <- is.finite(expected)
    tol <- if (r == 18L) ifelse(expected[f] >= 4.5, 1e-3, 1e-4) else
      ifelse(expected[f] >= 4.5, 3e-4, 1e-5)
    expect_true(all(abs(got[f] - expected[f]) < tol))
  }
  # one row per sequence of information, as in graphtest_fast()
  info <- rbind(c(0, 150, 300), c(60, 120, 180))
  acum <- rbind(c(0, 0.0015253227579889112, 0.025000000000000001), c(0.001, 0.0050000000000000001, 0.025000000000000001))
  both <- core(info, acum, 18L)
  expect_identical(both[1, ], core(info[1, , drop = FALSE], acum[1, , drop = FALSE], 18L)[1, ])
  expect_identical(both[2, ], core(info[2, , drop = FALSE], acum[2, , drop = FALSE], 18L)[1, ])
})

test_that("graphtest_fast computes the bounds at the information of each trial", {
  mk <- function(z, ev) {
    data.frame(sim = rep(1:3, each = 2), look = rep(1:2, 3), cutoff = rep(c(1, 2), 3),
               logrank.z = -as.vector(t(z)), n.event = as.vector(t(ev)))
  }
  h1 <- mk(rbind(c(3.1818270840329514, 0), c(3.43077693913922, 2.2541601053736575), c(0.5, 2.2497412234220091)),
             rbind(c(110, 205), c(95, 190), c(120, 240)))
  h2 <- mk(rbind(c(3.3668693560910099, 0), c(0, 1.9550940025037566), c(3.9723893398481884, 0)),
             rbind(c(60, 150), c(70, 140), c(55, 160)))
  g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
  r <- graphtest_fast(list(H1 = h1, H2 = h2), g, info.type = "observed",
                      info.max = c(200, 150))
  d <- r$decisions
  rej <- matrix(d$rejected, 3, 2, byrow = TRUE)
  expect_identical(rej, rbind(c(TRUE, TRUE), c(TRUE, FALSE), c(TRUE, TRUE)))
  expect_identical(matrix(d$look, 3, 2, byrow = TRUE), rbind(c(1L, 1L), c(2L, NA), c(2L, 1L)))
  expect_equal(matrix(d$level, 3, 2, byrow = TRUE),
               rbind(c(0.0125, 0.025), c(0.0125, NA), c(0.025, 0.0125)))
  b <- matrix(d$bound, 3, 2, byrow = TRUE)
  expect_lt(max(abs(b[, 1] - c(3.1718270840329517, 2.2441601053736577, 1.9894408720081489))), 1e-4)
  expect_lt(max(abs(b[c(1, 3), 2] - c(3.3568693560910101, 3.9623893398481886))), 1e-4)
  expect_null(r$bounds)
  expect_identical(r$info.type, "observed")
  expect_identical(r$levels$hypothesis, c("H1", "H1", "H2", "H2"))
  expect_equal(r$levels$level, c(0.0125, 0.025, 0.0125, 0.025))
  expect_equal(r$levels$info.max, c(200, 200, 150, 150))
})
