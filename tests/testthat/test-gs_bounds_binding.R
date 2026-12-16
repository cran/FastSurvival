# Expected bounds: tools/graphtest/test_expected_binding.py (nested adaptive
# quadrature of the independent increments of the score and root finding in
# Python, written from the definitions; output in
# test_expected_binding_output.txt, 2026-12-08). The bounds of
# gsbound_fast() agree with the reference within about 1e-7 (the Miwa
# algorithm with 128 grid points).

t2 <- c(0.5, 1)
t3 <- c(0.3, 0.6, 1)

test_that(".gs_bounds_binding gives the binding bounds of fixed futility bounds", {
  a <- .gs_bounds_binding(t2, 0.025, "OF", NULL, "fixed", fut.bound = 0.5)
  expect_lt(max(abs(a$upper - c(2.962588042727561, 1.9408323990606728))), 1e-6)
  expect_identical(a$lower, c(0.5, a$upper[2]))
  expect_identical(a$stop.look, NA_integer_)
  # the same as gsbound_fast(binding = TRUE) when that finds the bounds
  g <- gsbound_fast(t2, futility = "fixed", fut.bound = 0.5, binding = TRUE)
  expect_identical(a$upper, g$upper)
  expect_identical(a$lower, g$lower)
  # Haybittle-Peto type: the proportions computed without futility bounds
  f <- .gs_bounds_binding(t2, 0.025, "HP", 0.001, "fixed", fut.bound = 0)
  expect_lt(max(abs(f$upper - c(3.0902323061678207, 1.9594417981671304))), 1e-6)
  g <- gsbound_fast(t2, sf.eff = "HP", param.eff = 0.001, futility = "fixed", fut.bound = 0,
                    binding = TRUE)
  expect_identical(f$upper, g$upper)
})

test_that(".gs_bounds_binding gives the binding bounds of beta spending", {
  m <- c(1.2, 2.0, 2.9)
  d <- .gs_bounds_binding(t3, 0.025, "OF", NULL, "beta", sf.fut = "OF", beta = 0.1, mean = m)
  expect_lt(max(abs(d$upper - c(3.9285725426262696, 2.6699719475619577,
                                1.9780573622384756))), 1e-6)
  expect_lt(max(abs(d$lower - c(-1.5854543628173703, 0.15954032062907192,
                                1.9780573622384756))), 1e-6)
  expect_identical(d$stop.look, NA_integer_)
  g <- gsbound_fast(t3, futility = "beta", sf.fut = "OF", beta = 0.1, mean = m, binding = TRUE)
  expect_identical(d$upper, g$upper)
  expect_identical(d$lower, g$lower)
  expect_identical(d$beta.spent, g$beta.spent)
})

test_that(".gs_bounds_binding stops every trial where gsbound_fast() stops with an error", {
  # the futility bound of look 1 is above its efficacy bound
  b <- .gs_bounds_binding(t2, 0.025, "OF", NULL, "fixed", fut.bound = 3.5)
  expect_lt(abs(b$upper[1] - 2.962588042727561), 1e-6)
  expect_identical(b$upper[2], -Inf)
  expect_identical(b$lower, c(b$upper[1], -Inf))
  expect_identical(b$stop.look, 1L)
  expect_error(gsbound_fast(t2, futility = "fixed", fut.bound = 3.5, binding = TRUE),
               "no trial continues")
  # the probability of continuing to look 2 (about 0.00094) is below the
  # alpha to spend there (about 0.0121)
  cc <- .gs_bounds_binding(t2, 0.0125, "OF", NULL, "fixed", fut.bound = 3)
  expect_lt(abs(cc$upper[1] - 3.3446186303340726), 1e-6)
  expect_identical(cc$upper[2], -Inf)
  expect_identical(cc$lower, c(3, -Inf))
  expect_identical(cc$stop.look, 2L)
  expect_error(gsbound_fast(t2, alpha = 0.0125, futility = "fixed", fut.bound = 3,
                            binding = TRUE), "exceeds the probability of continuing")
  # beta spending with a large mean: the futility bound of look 2 reaches
  # the efficacy bound
  e <- .gs_bounds_binding(t3, 0.025, "OF", NULL, "beta", sf.fut = "OF", beta = 0.1,
                          mean = 8 * sqrt(t3))
  expect_lt(max(abs(e$upper[1:2] - c(3.9285725426262696, 2.5588646323358675))), 1e-6)
  expect_lt(max(abs(e$lower[1:2] - c(1.5963260972239595, 2.5588646323358675))), 1e-6)
  expect_identical(e$upper[3], -Inf)
  expect_identical(e$lower[3], -Inf)
  expect_identical(e$stop.look, 2L)
})
