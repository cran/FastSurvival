# Expected values: DesignComplexSurvival 0.4.0,
# inst/validation/python/results/gs_bounds.csv (exact recursive integration
# with adaptive quadrature and root finding). The values with the correlation
# of independent increments were computed again, independently, by
# tools/dcs_port/py/verify_dcs_values.py of FastSurvival and agree within
# 1e-10. The comparisons with rpact and gsDesign2 of DesignComplexSurvival are
# in inst/validation/validate_bounds.R.

tf3 <- c(0.5, 0.75, 1)

test_that("efficacy bounds match the reference values", {
  a <- gsbound_fast(tf3)
  expect_lt(max(abs(a$upper - c(2.962588042727569, 2.3590177072405347,
                                2.0140836682405148))), 1e-5)
  expect_equal(a$lower[1:2], c(-Inf, -Inf))
  expect_equal(a$lower[3], a$upper[3])
  expect_equal(a$nominal.p, pnorm(a$upper, lower.tail = FALSE))
  b <- gsbound_fast(c(1 / 3, 2 / 3, 1), sf.eff = "Pocock")
  expect_lt(max(abs(b$upper - c(2.279428238917005, 2.294911134901885,
                                2.29593957933839))), 1e-5)
})

test_that("beta-spending futility bounds match the reference values", {
  mu <- c(0.8, 1.9, 2.8)
  c_nb <- gsbound_fast(tf3, futility = "beta", sf.fut = "HSD", param.fut = -2, beta = 0.1,
                    mean = mu)
  expect_lt(max(abs(c_nb$upper - c(2.962588042727569, 2.3590177072405347,
                                   2.0140836682405148))), 1e-5)
  expect_lt(max(abs(c_nb$lower - c(-1.128537662917749, 0.19207987721354994,
                                   2.0140836682405148))), 1e-5)
  d_b <- gsbound_fast(tf3, futility = "beta", sf.fut = "HSD", param.fut = -2, beta = 0.1,
                   mean = mu, binding = TRUE)
  expect_lt(max(abs(d_b$upper - c(2.962588042727569, 2.3590177011481708,
                                  2.013928655942471))), 1e-5)
  expect_lt(max(abs(d_b$lower[1:2] - c(-1.128537662917749, 0.19207987721354994))), 1e-5)
  e_f <- gsbound_fast(tf3, futility = "fixed", fut.bound = c(0, 0.5), binding = TRUE)
  expect_lt(max(abs(e_f$upper - c(2.962588042727569, 2.358961190543406,
                                  2.0080612734559042))), 1e-5)
  sd <- c(1.05, 1.03, 1.02)
  rc <- matrix(c(1, 0.80, 0.68, 0.80, 1, 0.85, 0.68, 0.85, 1), 3)
  f_a <- gsbound_fast(tf3, futility = "beta", sf.fut = "OF", beta = 0.15,
                   mean = c(1.2, 2.0, 2.7), sigma.alt = outer(sd, sd) * rc)
  expect_lt(max(abs(f_a$lower - c(-0.6170313923930154, 0.5750385493546711,
                                  2.0140836682405148))), 1e-5)
})

test_that("beta-spending futility bounds are exact with a covariance that is not Markov", {
  # design V2_K5_T2_alternative (helper-pmvn.R)
  x <- pmvn_v2k5
  b <- with_abseps(gsbound_fast(x$info.frac, futility = "beta", sf.fut = "HSD",
                             param.fut = -2, beta = 0.1, mean = x$mean,
                             sigma.alt = x$sigma), 1e-6)
  expect_lt(max(abs(b$upper - x$bounds_upper)), 1e-5)
  expect_lt(max(abs(b$lower - x$bounds_lower)), 1e-4)
})

test_that("a binding futility bound that reaches the efficacy bound gives a clear error", {
  # DesignComplexSurvival 0.4.0, inst/validation/python/results/pmvn.csv
  # (case CAP): at look 2 a futility bound equal to the efficacy bound
  # spends 0.00266 of beta, less than the 0.0167 to spend, so that the
  # futility bound is set to the efficacy bound
  tf4 <- c(0.25, 0.5, 0.75, 1)
  mu <- c(2, 5, 7, 9)
  expect_error(gsbound_fast(tf4, sf.eff = "Pocock", futility = "beta", sf.fut = "HSD",
                         param.fut = -2, beta = 0.1, binding = TRUE, mean = mu),
               "binding futility bound equals the efficacy bound at look 2")
  b <- gsbound_fast(tf4, sf.eff = "Pocock", futility = "beta", sf.fut = "HSD",
                 param.fut = -2, beta = 0.1, binding = FALSE, mean = mu)
  expect_lt(b$lower[1], b$upper[1])
  expect_equal(b$lower[2], b$upper[2])
  expect_lt(abs(b$upper[2] - 2.367524295428508), 1e-5)
})

test_that("gsbound_fast agrees with gsDesign::gsDesign()", {
  skip_if_not_installed("gsDesign")
  x1 <- gsDesign::gsDesign(k = 3, test.type = 1, alpha = 0.025,
                           sfu = gsDesign::sfLDOF, timing = tf3)
  expect_lt(max(abs(gsbound_fast(tf3)$upper - x1$upper$bound)), 1e-4)
  for (tt in c(4, 3)) {
    x <- gsDesign::gsDesign(k = 3, test.type = tt, alpha = 0.025, beta = 0.1,
                            sfu = gsDesign::sfLDOF, sfl = gsDesign::sfHSD, sflpar = -2,
                            timing = tf3)
    b <- gsbound_fast(x$timing, futility = "beta", sf.fut = "HSD", param.fut = -2,
                   beta = 0.1, mean = x$delta * sqrt(x$n.I), binding = (tt == 3))
    expect_lt(max(abs(b$upper - x$upper$bound)), 1e-4)
    expect_lt(max(abs(b$lower - x$lower$bound)), 1e-4)
  }
})

test_that("bounds and probabilities give no warning with mixed infinite limits", {
  # boxes with two finite limits for some looks and one for others made
  # mvtnorm (Miwa) warn "Approximating +/-Inf by +/-1000" before .pmvn()
  # replaced the infinite limits itself
  mu <- c(0.8, 1.9, 2.8)
  expect_warning(b <- gsbound_fast(tf3, futility = "beta", sf.fut = "HSD",
                                param.fut = -2, mean = mu), NA)
  corr <- sqrt(outer(tf3, tf3, pmin) / outer(tf3, tf3, pmax))
  expect_warning(gsprob_fast(b$lower, b$upper, mu, corr), NA)
})

test_that("gsbound_fast handles zero spending and checks its input", {
  u <- gsbound_fast(tf3, sf.eff = "user", param.eff = c(0, 0.5, 1))
  expect_equal(u$upper[1], Inf)
  expect_error(gsbound_fast(c(0.5, 0.9)), "end at 1")
  expect_error(gsbound_fast(tf3, futility = "beta"), "mean")
  expect_error(gsbound_fast(tf3, futility = "fixed", fut.bound = 0), "fut.bound")
  expect_error(gsbound_fast(tf3, corr = diag(2)), "corr")
})

test_that("gsbound_fast returns the class and the method", {
  b <- gsbound_fast(tf3)
  expect_s3_class(b, c("gsbound_fast", "data.frame"), exact = TRUE)
  expect_identical(attr(b, "method"), "normal")
  expect_identical(names(b), c("look", "info.frac", "alpha.spent", "beta.spent",
                               "upper", "lower", "nominal.p"))
})

test_that("gsbound_fast gives the bounds of gs_bounds() of DesignComplexSurvival", {
  skip_if_not_installed("DesignComplexSurvival", "0.4.0")
  # The names of the arguments and of the columns of gs_bounds() have an
  # underscore where those of gsbound_fast() have a dot
  dcs_names <- function(x) stats::setNames(x, gsub(".", "_", names(x), fixed = TRUE))
  mu <- c(0.8, 1.9, 2.8)
  cases <- list(
    list(info.frac = tf3),
    list(info.frac = c(1 / 3, 2 / 3, 1), sf.eff = "Pocock"),
    list(info.frac = tf3, futility = "beta", sf.fut = "HSD", param.fut = -2,
         mean = mu),
    list(info.frac = tf3, futility = "beta", sf.fut = "HSD", param.fut = -2,
         mean = mu, binding = TRUE),
    list(info.frac = tf3, futility = "fixed", fut.bound = c(0, 0.5),
         binding = TRUE),
    list(info.frac = c(0.25, 0.5, 0.75, 1), alpha = 0.0125, sf.eff = "HSD",
         param.eff = -4)
  )
  for (a in cases) {
    fs <- do.call(gsbound_fast, a)
    dcs <- do.call(DesignComplexSurvival::gs_bounds, dcs_names(a))
    class(fs) <- "data.frame"
    attr(fs, "method") <- NULL
    expect_identical(dcs_names(fs), dcs)
  }
})

test_that("bounds of Haybittle-Peto type match the reference values", {
  # Expected values: tools/dcs_port/py/hp_expected.py (recursive integration
  # of the first-crossing probabilities and root finding)
  h <- gsbound_fast(tf3, sf.eff = "HP", param.eff = 0.001)
  expect_lt(max(abs(h$upper - c(3.090232306167813, 3.090232306167813,
                                1.9653890475080475))), 1e-5)
  expect_lt(max(abs(h$alpha.spent - 0.025 * c(0.03999999999999999,
                                               0.06855347017660648, 1))), 1e-7)
  h2 <- gsbound_fast(c(0.4, 1), alpha = 0.0125, sf.eff = "HP", param.eff = 0.0005)
  expect_lt(max(abs(h2$upper - c(3.2905267314918945, 2.249219949298699))), 1e-5)
  expect_identical(gsbound_fast(1, sf.eff = "HP", param.eff = 0.001)$upper,
                   stats::qnorm(0.025, lower.tail = FALSE))
})

test_that("bounds of Haybittle-Peto type check their parameter", {
  expect_error(gsbound_fast(tf3, sf.eff = "HP"), "nominal one-sided p-value")
  expect_error(gsbound_fast(tf3, sf.eff = "HP", param.eff = 0.03), "between 0")
  expect_error(gsbound_fast(c(0.1, 0.2, 1), alpha = 0.01, sf.eff = "HP",
                            param.eff = 0.009), "spend all of 'alpha'")
})

test_that("futility bounds on the hazard ratio scale are converted with the events", {
  # Expected values: tools/dcs_port/py/hr_expected.py (z = -log(hr) sqrt(p0 p1 d)
  # and the recursion of gsref.py)
  ev <- c(100, 150, 200)
  a <- gsbound_fast(tf3, futility = "fixed", fut.bound = c(1, 0.9), fut.scale = "hr",
                    events = ev, alloc = c(1, 2))
  expect_lt(max(abs(a$lower[1:2] - c(0, 0.6082992207700378))), 1e-12)
  expect_lt(max(abs(a$upper - c(2.962588042727565, 2.359017707240968,
                                2.014083668244561))), 1e-5)
  expect_identical(names(a), c("look", "info.frac", "alpha.spent", "beta.spent", "upper",
                               "lower", "nominal.p", "events", "hr.upper", "hr.lower"))
  expect_equal(a$events, ev)
  expect_lt(max(abs(a$hr.upper - c(0.5334127157524258, 0.6645840966924591,
                                   0.7392548568979663))), 1e-5)
  expect_lt(max(abs(a$hr.lower[1:2] - c(1, 0.9))), 1e-12)
  expect_identical(a$hr.lower[3], a$hr.upper[3])
  # the same bounds as with the converted bounds on the Z scale
  z <- gsbound_fast(tf3, futility = "fixed", fut.bound = a$lower[1:2])
  for (v in names(z)) {
    expect_identical(a[[v]], z[[v]])
  }
  # binding futility bounds lower the later efficacy bounds
  b <- gsbound_fast(tf3, futility = "fixed", fut.bound = c(1, 0.9), fut.scale = "hr",
                    binding = TRUE, events = ev, alloc = c(1, 2))
  expect_lt(max(abs(b$upper - c(2.962588042727565, 2.3589611905434054,
                                2.00733655912293))), 1e-5)
  expect_lt(max(abs(b$hr.upper - c(0.5334127157524258, 0.664590602324177,
                                   0.7400034106053164))), 1e-5)
  # a hazard ratio above 1 gives a negative bound (allocation 1:1)
  p2 <- gsbound_fast(c(0.5, 1), sf.eff = "Pocock", futility = "fixed", fut.bound = 1.1,
                     fut.scale = "hr", binding = TRUE, events = c(150, 300))
  expect_lt(abs(p2$lower[1] - (-0.5836532695337858)), 1e-12)
  expect_lt(max(abs(p2$upper - c(2.1569992183446822, 2.2007118202614486))), 1e-5)
  expect_lt(max(abs(p2$hr.upper - c(0.7031138177442476, 0.7756015847434435))), 1e-5)
})

test_that("gsbound_fast adds the hazard ratios only when the events are given", {
  expect_identical(names(gsbound_fast(tf3)),
                   c("look", "info.frac", "alpha.spent", "beta.spent", "upper", "lower",
                     "nominal.p"))
  a <- gsbound_fast(tf3, events = c(100, 150, 200))
  expect_identical(is.na(a$hr.lower), c(TRUE, TRUE, FALSE))
  # tools/dcs_port/py/hr_expected.py, case C
  expect_lt(max(abs(a$hr.upper - c(0.5529334609130425, 0.6802968863890498,
                                   0.7521387651439501))), 1e-5)
  for (v in names(gsbound_fast(tf3))) {
    expect_identical(a[[v]], gsbound_fast(tf3)[[v]])
  }
  # beta-spending futility bounds are also given as hazard ratios
  mu <- c(0.8, 1.9, 2.8)
  bb <- gsbound_fast(tf3, futility = "beta", sf.fut = "HSD", param.fut = -2, mean = mu,
                     events = c(100, 150, 200), alloc = c(1, 2))
  expect_equal(bb$hr.lower, exp(-bb$lower / sqrt((1 / 3) * (2 / 3) * c(100, 150, 200))))
})

test_that("gsbound_fast checks the arguments of the hazard ratio scale", {
  ev <- c(100, 150, 200)
  expect_error(gsbound_fast(tf3, futility = "fixed", fut.bound = c(1, 0.9),
                            fut.scale = "hr"),
               "'events' must be given")
  expect_error(gsbound_fast(tf3, fut.scale = "hr", events = ev),
               "applies to futility = \"fixed\"")
  expect_error(gsbound_fast(tf3, futility = "fixed", fut.bound = c(1, 0), fut.scale = "hr",
                            events = ev),
               "positive on the hazard ratio scale")
  expect_error(gsbound_fast(tf3, futility = "fixed", fut.bound = 1, fut.scale = "hr",
                            events = ev),
               "one value per interim look")
  expect_error(gsbound_fast(tf3, events = c(100, 150)), "one positive value per look")
  expect_error(gsbound_fast(tf3, events = ev, alloc = c(1, 0)), "two positive numbers")
  expect_error(gsbound_fast(tf3, fut.scale = "or"), "should be one of")
})
